# ---------------------------------------------------------------------------
# Input format registry and detection for loadHLA().
#
# HLA typing arrives in a handful of text shapes and a long tail of
# site-specific LIS exports. Rather than hard-coding every reader, this file
# keeps a registry of named formats, each a pair of functions:
#
#   detect(x) -> numeric score in [0, 1]   how well x looks like this format
#   parse(x, colmap) -> calls data.table   normalized to the long schema
#
# Five formats ship with the package, four of them zero-dependency:
#
#   "wide"      <locus>_<copy> columns, the shape hlaGeno() already accepts
#   "long"      one row per call, with locus / allele columns
#   "glstring"  the ASHI / IHIWS GL String standard
#   "serology"  legacy serologic archives with A1/A2/B1/B2 style columns
#   "hml"       the NMDP XML container; needs xml2, which is in Suggests
#
# registerHLAFormat() lets a site add its own export without waiting for a
# package release, which is worth more than a drawer of half-tested vendor
# readers for formats that have no published specification.
#
# Detection is scored, not first-match. loadHLA(format = NULL) either finds a
# clear winner or errors with the ranked candidates; it never picks silently
# between two plausible readings of the same file.
# ---------------------------------------------------------------------------

#' The format registry
#'
#' @description
#' An environment keyed by format name. Populated by [.registerBuiltinFormats()]
#' at load time and extended by [registerHLAFormat()].
#'
#' @keywords internal
#' @noRd
.hlaFormatRegistry <- new.env(parent = emptyenv())

#' Register an input format for loadHLA()
#'
#' @description
#' Adds a named format to the registry used by [loadHLA()], so a laboratory
#' information system export can be read without modifying the package.
#'
#' @details
#' `detect` receives the object as read from disk - a `data.frame` for tabular
#' files, a character vector for line-oriented ones - and must return a single
#' finite number in `[0, 1]`. Return `0` when the input is clearly not this
#' format. Scores near `1` claim near-certainty; [loadHLA()] requires the best
#' score to beat the runner-up by a margin before it will proceed without an
#' explicit `format`.
#'
#' `parse` receives the same object plus the `colmap` passed to [loadHLA()], and
#' must return a `data.frame` or `data.table` in the package's normalized calls
#' schema: one row per sample / locus / copy. The columns are `sample_id`,
#' `locus`, `copy`, `allele`, `allele_raw`, `call_type`, `resolution`,
#' `candidates` and `locus_src`; see [hlaCalls()]. Any missing column is filled
#' in, so a minimal parser need only return `sample_id`, `locus`, `copy` and
#' `allele_raw`.
#'
#' @param name Character. Format name, used as the `format` argument of
#'   [loadHLA()].
#' @param detect Function of one argument returning a score in `[0, 1]`.
#' @param parse Function of the input and `colmap` returning a calls table.
#' @param description Character. One-line description shown by [hlaFormats()].
#' @param overwrite Logical. Allow replacing an existing registration.
#'
#' @return Invisibly, `name`.
#'
#' @examples
#' # A toy format: one allele per row, locus taken from the allele name.
#' # The detector is deliberately narrow, since a detector that fires on
#' # anything vague will collide with the formats that ship with the package.
#' registerHLAFormat(
#'   name = "single_column",
#'   detect = function(x) {
#'     if (is.data.frame(x) && identical(colnames(x), "hla_call")) 0.9 else 0
#'   },
#'   parse = function(x, colmap = NULL) {
#'     data.frame(
#'       sample_id = paste0("sample", seq_len(nrow(x))),
#'       locus = sub("[*].*", "", x$hla_call),
#'       copy = 1L,
#'       allele_raw = x$hla_call
#'     )
#'   },
#'   description = "One allele per row, locus taken from the allele name",
#'   overwrite = TRUE
#' )
#' hlaFormats()
#'
#' loadHLA(data.frame(hla_call = c("A*01:01", "B*07:02")), verbose = FALSE)
#'
#' @seealso [loadHLA()], [hlaFormats()], [detectHLAFormat()]
#' @export
registerHLAFormat <- function(name, detect, parse, description = NA_character_,
                              overwrite = FALSE) {
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("'name' must be a single non-empty string.", call. = FALSE)
  }
  if (!is.function(detect) || !is.function(parse)) {
    stop("'detect' and 'parse' must both be functions.", call. = FALSE)
  }
  if (exists(name, envir = .hlaFormatRegistry, inherits = FALSE) && !overwrite) {
    stop("Format '", name, "' is already registered. Pass overwrite = TRUE to ",
         "replace it.", call. = FALSE)
  }
  assign(name,
         list(name = name, detect = detect, parse = parse,
              description = as.character(description)[1]),
         envir = .hlaFormatRegistry)
  invisible(name)
}

#' List the input formats loadHLA() can read
#'
#' @return A `data.frame` with one row per registered format and columns
#'   `format` and `description`.
#'
#' @examples
#' hlaFormats()
#'
#' @seealso [loadHLA()], [registerHLAFormat()]
#' @export
hlaFormats <- function() {
  nms <- .alphanumericalSort(ls(envir = .hlaFormatRegistry))
  if (length(nms) == 0L) {
    return(data.frame(format = character(0), description = character(0),
                      stringsAsFactors = FALSE))
  }
  data.frame(
    format = nms,
    description = vapply(nms, function(nm) {
      d <- get(nm, envir = .hlaFormatRegistry)$description
      if (length(d) != 1L || is.na(d)) "" else d
    }, character(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  )
}

#' Retrieve a registered format
#' @keywords internal
#' @noRd
.getHlaFormat <- function(name) {
  if (!exists(name, envir = .hlaFormatRegistry, inherits = FALSE)) {
    stop("Unknown format '", name, "'. Registered formats: ",
         paste(.alphanumericalSort(ls(envir = .hlaFormatRegistry)),
               collapse = ", "), ".", call. = FALSE)
  }
  get(name, envir = .hlaFormatRegistry)
}

#' Minimum score margin required to accept an auto-detected format
#' @keywords internal
#' @noRd
.DETECT_MARGIN <- 0.1

#' Score an input against every registered format
#'
#' @description
#' Runs each registered format's detector and reports the ranked scores. Useful
#' on its own when [loadHLA()] declines to choose and you want to see why.
#'
#' @param input A `data.frame` or character vector, as read from a file.
#' @param verbose Logical. Message the winning format and its score.
#'
#' @return A list with `format` (the winning name, or `NA_character_` when no
#'   format is a clear winner) and `scores`, a named numeric vector sorted
#'   decreasing.
#'
#' @examples
#' df <- data.frame(A_1 = "A*01:01", A_2 = "A*02:01")
#' detectHLAFormat(df, verbose = FALSE)
#'
#' detectHLAFormat("HLA-A*01:01+HLA-A*02:01", verbose = FALSE)
#'
#' @seealso [loadHLA()], [registerHLAFormat()]
#' @export
detectHLAFormat <- function(input, verbose = TRUE) {
  nms <- ls(envir = .hlaFormatRegistry)
  if (length(nms) == 0L) {
    stop("No input formats are registered.", call. = FALSE)
  }
  scores <- vapply(nms, function(nm) {
    s <- tryCatch(get(nm, envir = .hlaFormatRegistry)$detect(input),
                  error = function(e) 0)
    if (length(s) != 1L || !is.numeric(s) || !is.finite(s)) 0 else
      max(0, min(1, as.numeric(s)))
  }, numeric(1))
  scores <- sort(scores, decreasing = TRUE)

  winner <- NA_character_
  if (scores[1] > 0) {
    runner_up <- if (length(scores) > 1L) scores[2] else 0
    if (scores[1] - runner_up >= .DETECT_MARGIN) {
      winner <- names(scores)[1]
    }
  }
  if (verbose && !is.na(winner)) {
    message("Detected format '", winner, "' (score ",
            format(round(scores[1], 2), nsmall = 2), ").")
  }
  list(format = winner, scores = scores)
}

#' Error text listing ranked detection candidates
#' @keywords internal
#' @noRd
.detectFailure <- function(scores, source = NULL) {
  keep <- scores[scores > 0]
  where <- if (is.null(source)) "" else paste0(" for '", source, "'")
  if (length(keep) == 0L) {
    return(paste0("Could not determine the HLA input format", where,
                  ". No registered format recognized it. Pass format = one of: ",
                  paste(.alphanumericalSort(ls(envir = .hlaFormatRegistry)),
                        collapse = ", "),
                  ", or add a reader with registerHLAFormat()."))
  }
  ranked <- paste0("  ", names(keep), "  ",
                   format(round(unname(keep), 2), nsmall = 2),
                   collapse = "\n")
  paste0("Format detection", where, " was ambiguous between ",
         length(keep), " candidates:\n", ranked,
         "\nPass format = explicitly to choose one.")
}

# --- built-in detectors ----------------------------------------------------

#' Column names that may hold a GL String
#' @keywords internal
#' @noRd
.GL_COLS <- c("gl", "gl_string", "glstring", "gl_strings", "genotype_list",
              "glstring_list")

#' Extract the character vector of GL Strings from an input, or NULL
#' @keywords internal
#' @noRd
.glCandidateVector <- function(x) {
  if (is.character(x)) {
    return(x)
  }
  if (!is.data.frame(x)) {
    return(NULL)
  }
  cols <- colnames(x)
  named <- cols[tolower(cols) %in% .GL_COLS]
  if (length(named) > 0L) {
    return(as.character(x[[named[1]]]))
  }
  # a single non-identifier column whose values look like GL Strings
  cand <- cols[!tolower(cols) %in% .SAMPLE_ID_COLS]
  if (length(cand) != 1L) {
    return(NULL)
  }
  v <- as.character(x[[cand]])
  if (.glLikeFraction(v) > 0) v else NULL
}

#' Fraction of values that look like GL Strings
#'
#' @description
#' A GL String always names an allele (`*`) and, for a diploid genotype, joins
#' copies or loci with `+` or `^`. Requiring both keeps a plain column of single
#' allele names from scoring as a GL String.
#'
#' @keywords internal
#' @noRd
.glLikeFraction <- function(v) {
  v <- v[!is.na(v) & nzchar(trimws(v))]
  if (length(v) == 0L) {
    return(0)
  }
  mean(grepl("*", v, fixed = TRUE) & grepl("[+^]", v))
}

#' Detector for the "glstring" format
#' @keywords internal
#' @noRd
.detectGLString <- function(x) {
  v <- .glCandidateVector(x)
  if (is.null(v)) {
    return(0)
  }
  frac <- .glLikeFraction(v)
  if (frac == 0) {
    return(0)
  }
  0.6 + 0.4 * frac
}

#' Detector for the "wide" format
#' @keywords internal
#' @noRd
.detectWide <- function(x) {
  if (!is.data.frame(x)) {
    return(0)
  }
  acols <- .alleleCols(x, value = TRUE)
  if (length(acols) == 0L) {
    return(0)
  }
  vals <- unlist(lapply(acols, function(cn) as.character(x[[cn]])),
                 use.names = FALSE)
  vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
  frac_star <- if (length(vals) > 0L) mean(grepl("*", vals, fixed = TRUE)) else 0
  share <- length(acols) / max(1L, ncol(x))
  0.6 * share + 0.4 * frac_star
}

#' Column names recognized as the long format's locus and allele
#' @keywords internal
#' @noRd
.LONG_LOCUS_COLS  <- c("locus", "loci", "gene")
.LONG_ALLELE_COLS <- c("allele", "allele_raw", "typing", "call", "value")
.LONG_COPY_COLS   <- c("copy", "slot", "chromosome", "allele_number", "copy_number")

#' Detector for the "long" format
#' @keywords internal
#' @noRd
.detectLong <- function(x) {
  if (!is.data.frame(x)) {
    return(0)
  }
  cols <- tolower(colnames(x))
  if (!any(cols %in% .LONG_LOCUS_COLS) || !any(cols %in% .LONG_ALLELE_COLS)) {
    return(0)
  }
  0.75 +
    0.15 * any(cols %in% .SAMPLE_ID_COLS) +
    0.10 * any(cols %in% .LONG_COPY_COLS)
}

#' Serologic prefixes and the locus each stands for
#'
#' @description
#' The inverse of [.getSerologyPrefix()], extended with the broad antigen
#' families that appear as columns in legacy archives. `Bw` is a public epitope
#' of HLA-B rather than a locus of its own, but it is recorded in a column
#' alongside the B antigens, so it maps to `B`.
#'
#' @keywords internal
#' @noRd
.SEROLOGY_PREFIX_LOCUS <- c(
  Cw = "C", Bw = "B", DRB1 = "DRB1",
  DR = "DRB1", DQ = "DQB1", DP = "DPB1",
  A = "A", B = "B", C = "C"
)

#' Regex matching an unseparated serologic column, e.g. "A1", "Cw2", "DR1"
#'
#' @description
#' Deliberately does not allow a separator, so `A_1` is read as the "wide"
#' format and only the run-together legacy spelling lands here.
#'
#' @keywords internal
#' @noRd
.serologyColRegex <- function() {
  paste0("^(", paste(names(.SEROLOGY_PREFIX_LOCUS), collapse = "|"),
         ")([0-9]+)$")
}

#' Serologic columns of a data frame
#' @keywords internal
#' @noRd
.serologyCols <- function(df) {
  cols <- colnames(df)
  cols[grepl(.serologyColRegex(), cols)]
}

#' Does a value look like a serologic antigen?
#'
#' @description
#' Serologic antigens are a short optional prefix and a number: `"1"`, `"A1"`,
#' `"Bw4"`, `"DR51"`. Anything containing `"*"` is an allele and disqualifies
#' the column.
#'
#' @keywords internal
#' @noRd
.isSerologyValue <- function(v) {
  v <- trimws(v)
  grepl("^[A-Za-z]{0,4}[0-9]{1,3}$", v) | tolower(v) %in% .ABSENT_TOKENS
}

#' Detector for the "serology" format
#' @keywords internal
#' @noRd
.detectSerology <- function(x) {
  if (!is.data.frame(x)) {
    return(0)
  }
  scols <- .serologyCols(x)
  if (length(scols) == 0L) {
    return(0)
  }
  vals <- unlist(lapply(scols, function(cn) as.character(x[[cn]])),
                 use.names = FALSE)
  vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
  if (length(vals) == 0L) {
    return(0)
  }
  if (any(grepl("*", vals, fixed = TRUE))) {
    return(0)
  }
  share <- length(scols) / max(1L, ncol(x))
  0.6 * share + 0.4 * mean(.isSerologyValue(vals))
}

# --- built-in parsers ------------------------------------------------------

#' Parser for the "wide" format
#' @keywords internal
#' @noRd
.parseWide <- function(x, colmap = NULL) {
  sample_col <- if (!is.null(colmap)) colmap[["sample_id"]] else NULL
  .wideToCalls(x, sample_col = sample_col)
}

#' Parser for the "glstring" format
#' @keywords internal
#' @noRd
.parseGLStringInput <- function(x, colmap = NULL) {
  v <- .glCandidateVector(x)
  if (is.null(v)) {
    stop("No GL String column found in the input.", call. = FALSE)
  }
  ids <- NULL
  if (is.data.frame(x)) {
    cols <- colnames(x)
    sample_col <- if (!is.null(colmap)) colmap[["sample_id"]] else {
      hit <- cols[tolower(cols) %in% .SAMPLE_ID_COLS]
      if (length(hit) > 0L) hit[1] else NULL
    }
    if (!is.null(sample_col) && sample_col %in% cols) {
      ids <- as.character(x[[sample_col]])
    }
  }
  parseGLString(v, sample_id = ids)
}

#' Resolve a target column from a colmap, aliases, or neither
#' @keywords internal
#' @noRd
.pickColumn <- function(cols, target, aliases, colmap = NULL) {
  if (!is.null(colmap) && target %in% names(colmap)) {
    nm <- colmap[[target]]
    if (!nm %in% cols) {
      stop("colmap maps '", target, "' to '", nm,
           "', which is not a column of the input.", call. = FALSE)
    }
    return(nm)
  }
  hit <- cols[tolower(cols) %in% aliases]
  if (length(hit) > 0L) hit[1] else NA_character_
}

#' Parser for the "long" format
#' @keywords internal
#' @noRd
.parseLong <- function(x, colmap = NULL) {
  cols <- colnames(x)
  locus_col  <- .pickColumn(cols, "locus", .LONG_LOCUS_COLS, colmap)
  allele_col <- .pickColumn(cols, "allele", .LONG_ALLELE_COLS, colmap)
  sample_col <- .pickColumn(cols, "sample_id", .SAMPLE_ID_COLS, colmap)
  copy_col   <- .pickColumn(cols, "copy", .LONG_COPY_COLS, colmap)

  if (is.na(locus_col) || is.na(allele_col)) {
    stop("A long-format table needs a locus column and an allele column. ",
         "Found columns: ", paste(cols, collapse = ", "),
         ". Use colmap = list(locus = , allele = ) to name them.",
         call. = FALSE)
  }

  locus <- .normalizeLocus(as.character(x[[locus_col]]))
  raw <- as.character(x[[allele_col]])
  sample_id <- if (!is.na(sample_col)) {
    as.character(x[[sample_col]])
  } else {
    rep("sample1", length(raw))
  }

  out <- .callsFromVectors(sample_id = sample_id, locus = locus, raw = raw,
                           locus_src = allele_col)
  if (!is.na(copy_col)) {
    out$copy <- as.integer(x[[copy_col]])
  }
  .renumberCopies(out)
}

#' Parser for the "serology" format
#'
#' @description
#' Normalizes the column grammar and records each value as a serologic call.
#' Antigens are not expanded into candidate alleles here; that is the job of
#' `fromSerology()`, which needs the WMDA reference tables.
#'
#' @keywords internal
#' @noRd
.parseSerology <- function(x, colmap = NULL) {
  scols <- .serologyCols(x)
  if (length(scols) == 0L) {
    stop("No serologic columns found in the input.", call. = FALSE)
  }
  cols <- colnames(x)
  sample_col <- .pickColumn(cols, "sample_id", .SAMPLE_ID_COLS, colmap)
  sample_id <- if (!is.na(sample_col)) {
    as.character(x[[sample_col]])
  } else {
    paste0("sample", seq_len(nrow(x)))
  }

  m <- regmatches(scols, regexec(.serologyColRegex(), scols))
  pieces <- lapply(seq_along(scols), function(k) {
    cn <- scols[k]
    prefix <- m[[k]][2]
    copy <- as.integer(m[[k]][3])
    locus <- unname(.SEROLOGY_PREFIX_LOCUS[prefix])
    raw <- as.character(x[[cn]])
    # a bare number carries its locus only in the column name
    raw <- ifelse(is.na(raw) | !nzchar(trimws(raw)), raw,
                  ifelse(grepl("^[0-9]+$", trimws(raw)),
                         paste0(prefix, trimws(raw)), trimws(raw)))
    dt <- .callsFromVectors(sample_id = sample_id, locus = rep(locus, length(raw)),
                            raw = raw, locus_src = cn)
    dt$copy <- copy
    dt
  })
  .renumberCopies(data.table::rbindlist(pieces, use.names = TRUE))
}

# --- shared parser helpers -------------------------------------------------

#' Normalize locus labels
#'
#' @description
#' Strips an `HLA-` or `HLA_` prefix and a trailing `*`, and upper-cases, so
#' `"HLA-DRB1"`, `"DRB1*"` and `"drb1"` all become `"DRB1"`.
#'
#' @keywords internal
#' @noRd
.normalizeLocus <- function(x) {
  out <- toupper(trimws(as.character(x)))
  out <- sub("^HLA[-_]", "", out)
  sub("[*]$", "", out)
}

#' Build a calls table from parallel sample / locus / raw-value vectors
#' @keywords internal
#' @noRd
.callsFromVectors <- function(sample_id, locus, raw, locus_src = NA_character_) {
  n <- length(raw)
  if (n == 0L) {
    return(.emptyCalls())
  }
  cls <- lapply(raw, .classifyCall)
  data.table::data.table(
    sample_id  = as.character(sample_id),
    locus      = as.character(locus),
    copy       = rep(NA_integer_, n),
    allele     = vapply(cls, function(z) z$allele, character(1)),
    allele_raw = as.character(raw),
    call_type  = vapply(cls, function(z) z$call_type, character(1)),
    resolution = vapply(cls, function(z) as.integer(z$resolution), integer(1)),
    candidates = lapply(cls, function(z) z$candidates[[1]]),
    locus_src  = rep(as.character(locus_src), length.out = n)
  )
}

#' Fill in or renumber the copy column within each sample and locus
#'
#' @description
#' A long table need not carry a copy column, and a serologic table numbers its
#' copies per column rather than per locus (`DR1`/`DR2` both map to `DRB1`).
#' Ordering by any copy numbers that were supplied keeps a given input order
#' stable while guaranteeing `1..n` within each locus.
#'
#' @keywords internal
#' @noRd
.renumberCopies <- function(dt) {
  if (nrow(dt) == 0L) {
    return(.emptyCalls())
  }
  dt <- data.table::as.data.table(dt)
  dt[, ".given" := ifelse(is.na(dt$copy), .Machine$integer.max, dt$copy)]
  dt[, ".row" := seq_len(nrow(dt))]
  data.table::setorderv(dt, c("sample_id", "locus", ".given", ".row"))
  dt[, "copy" := seq_len(.N), by = c("sample_id", "locus")]
  dt[, c(".given", ".row") := NULL]
  data.table::setcolorder(dt, .CALLS_COLS)
  dt[]
}

#' Register the formats that ship with the package
#' @keywords internal
#' @noRd
.registerBuiltinFormats <- function() {
  registerHLAFormat(
    "wide", .detectWide, .parseWide, overwrite = TRUE,
    description = "One row per sample, <locus>_<copy> columns of allele names"
  )
  registerHLAFormat(
    "long", .detectLong, .parseLong, overwrite = TRUE,
    description = "One row per call, with locus and allele columns"
  )
  registerHLAFormat(
    "glstring", .detectGLString, .parseGLStringInput, overwrite = TRUE,
    description = "GL String, the ASHI/IHIWS genotype list standard"
  )
  registerHLAFormat(
    "serology", .detectSerology, .parseSerology, overwrite = TRUE,
    description = "Legacy serologic archive with A1/A2/B1/B2 style columns"
  )
  registerHLAFormat(
    "hml", .detectHML, .parseHML, overwrite = TRUE,
    description = "HML, the NMDP XML container (needs the xml2 package)"
  )
  invisible(NULL)
}

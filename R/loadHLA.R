# ---------------------------------------------------------------------------
# The load half of the two-step load / combine pipeline.
#
#   loadHLA()    one or many inputs -> a list of normalized calls tables
#   combineHLA() that list          -> one hla_genotype object
#
# The split is deliberate. The point between "the vendor's file has been
# parsed" and "the cohort has been assembled" is where real debugging happens:
# which file contributed which samples, what format each was read as, and
# whether the loci line up. Collapsing the two steps hides exactly that.
# ---------------------------------------------------------------------------

#' Read HLA typing data into the normalized calls schema
#'
#' @description
#' Reads HLA typing from files, a directory, a data frame, a character vector of
#' GL Strings, or a named list of any of these, and returns one normalized calls
#' table per input. Pass the result to [combineHLA()] to build an
#' `hla_genotype` object.
#'
#' @details
#' With `format = NULL` each input is scored against every registered format
#' (see [hlaFormats()]). A format is used only when it beats the runner-up by a
#' clear margin; otherwise the call errors and lists the ranked candidates, so
#' an ambiguous file is never read as a silent guess. [detectHLAFormat()] runs
#' the same scoring on its own if you want to inspect it.
#'
#' Formats are read per input, so a directory holding a wide CSV and a file of
#' GL Strings loads in one call.
#'
#' `colmap` renames the input's columns to the ones a parser expects, which is
#' how a site-specific export is read without a dedicated reader - for example
#' `colmap = list(sample_id = "MRN", locus = "Gene", allele = "Typing")` for a
#' long table. Supported targets depend on the format: the `"long"` parser takes
#' `sample_id`, `locus`, `allele` and `copy`; `"wide"` and `"glstring"` take
#' `sample_id`.
#'
#' @param input One of: a path to a file, a path to a directory of files, a
#'   character vector of file paths, a character vector of GL Strings, a
#'   `data.frame`, or a named list whose elements are any of these.
#' @param format Character. Name of a registered format, or `NULL` to detect.
#'   A single value is applied to every input.
#' @param colmap Named list mapping parser targets to input column names. See
#'   Details.
#' @param verbose Logical. Message the format chosen for each input.
#'
#' @return An object of class `hla_calls_list`: a named list of `data.table`s in
#'   the normalized calls schema, each carrying `hla_format` and `hla_source`
#'   attributes recording how it was read.
#'
#' @examples
#' # a wide data frame
#' wide <- data.frame(
#'   sample_id = c("P1", "P2"),
#'   A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*03:01", "A*02:01"),
#'   B_1 = c("B*07:02", "B*08:01"), B_2 = c("B*44:02", "B*15:01")
#' )
#' calls <- loadHLA(wide, verbose = FALSE)
#' calls
#'
#' # GL Strings
#' gl <- c(
#'   P1 = "HLA-A*01:01+HLA-A*03:01^HLA-B*07:02+HLA-B*44:02",
#'   P2 = "HLA-A*02:01+HLA-A*02:01^HLA-B*08:01+HLA-B*15:01"
#' )
#' loadHLA(gl, verbose = FALSE)
#'
#' # several inputs at once, then assemble
#' combineHLA(loadHLA(list(cohortA = wide), verbose = FALSE))
#'
#' @seealso [combineHLA()], [hlaFormats()], [detectHLAFormat()],
#'   [registerHLAFormat()]
#' @export
loadHLA <- function(input, format = NULL, colmap = NULL, verbose = TRUE) {
  if (!is.null(format)) {
    if (!is.character(format) || length(format) != 1L) {
      stop("'format' must be a single format name or NULL.", call. = FALSE)
    }
    .getHlaFormat(format)
  }
  if (!is.null(colmap) && !is.list(colmap)) {
    stop("'colmap' must be a named list, e.g. list(locus = \"Gene\").",
         call. = FALSE)
  }

  inputs <- .expandLoadInput(input)
  if (length(inputs) == 0L) {
    stop("'input' resolved to nothing to read.", call. = FALSE)
  }

  out <- vector("list", length(inputs))
  for (k in seq_along(inputs)) {
    out[[k]] <- .loadOneHLA(inputs[[k]]$data, source = inputs[[k]]$source,
                            format = format, colmap = colmap,
                            verbose = verbose)
  }
  names(out) <- vapply(inputs, function(z) z$name, character(1))
  structure(out, class = c("hla_calls_list", "list"))
}

#' File extensions loadHLA() will read from a directory
#' @keywords internal
#' @noRd
.HLA_FILE_EXT <- c("csv", "tsv", "txt", "xls", "xlsx", "gl", "hml", "xml")

#' Normalize the many shapes of `input` into a list of named jobs
#'
#' @return A list of `list(name =, source =, data =)`, where `data` is the
#'   object handed to a detector and parser.
#' @keywords internal
#' @noRd
.expandLoadInput <- function(input) {
  if (is.data.frame(input)) {
    return(list(list(name = "input", source = NA_character_, data = input)))
  }

  if (is.list(input)) {
    if (length(input) == 0L) {
      return(list())
    }
    nms <- names(input)
    if (is.null(nms)) {
      nms <- paste0("input", seq_along(input))
    }
    nms[!nzchar(nms)] <- paste0("input", which(!nzchar(nms)))
    jobs <- lapply(seq_along(input), function(k) {
      inner <- .expandLoadInput(input[[k]])
      if (length(inner) == 1L) {
        inner[[1]]$name <- nms[k]
        return(inner)
      }
      lapply(seq_along(inner), function(j) {
        inner[[j]]$name <- paste0(nms[k], ".", inner[[j]]$name)
        inner[[j]]
      })
    })
    return(unlist(jobs, recursive = FALSE))
  }

  if (!is.character(input)) {
    stop("'input' must be a data frame, a character vector of paths or GL ",
         "Strings, or a list of these; got ", class(input)[1], ".",
         call. = FALSE)
  }
  if (length(input) == 0L) {
    return(list())
  }

  # a single directory expands to the readable files inside it
  if (length(input) == 1L && dir.exists(input)) {
    files <- list.files(input, full.names = TRUE)
    keep <- tolower(tools::file_ext(files)) %in% .HLA_FILE_EXT
    files <- files[keep]
    if (length(files) == 0L) {
      stop("Directory '", input, "' contains no files with a readable ",
           "extension (", paste(.HLA_FILE_EXT, collapse = ", "), ").",
           call. = FALSE)
    }
    return(.expandLoadInput(files))
  }

  # all paths that exist: read each as a file
  if (all(file.exists(input)) && !any(dir.exists(input))) {
    return(lapply(input, function(f) {
      list(name = tools::file_path_sans_ext(basename(f)),
           source = f,
           data = .readHlaFile(f))
    }))
  }

  # otherwise the vector is data, not paths
  list(list(name = "input", source = NA_character_, data = input))
}

#' Read one typing file
#'
#' @description
#' Tabular extensions go through [.loadData()]. Text files are read as lines
#' first and kept as a character vector when they look like GL Strings, since a
#' file of GL Strings has no delimiter structure for a table reader to find.
#'
#' @keywords internal
#' @noRd
.readHlaFile <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv", "xls", "xlsx")) {
    return(as.data.frame(.loadData(path), stringsAsFactors = FALSE))
  }
  if (ext == "gl") {
    return(.readGlLines(path))
  }
  if (ext %in% c("hml", "xml")) {
    # Handed to the detectors and to .parseHML() as raw lines. Nothing is
    # trimmed or dropped, because an XML parser needs the document as written.
    return(readLines(path, warn = FALSE))
  }
  if (ext %in% c("txt", "tsv")) {
    lines <- .readGlLines(path)
    if (length(lines) > 0L && .glLikeFraction(lines) > 0.5 &&
        !any(grepl("\t", lines, fixed = TRUE))) {
      return(lines)
    }
    return(utils::read.delim(path, stringsAsFactors = FALSE,
                             check.names = FALSE))
  }
  stop("Cannot read '", basename(path), "': unsupported extension '", ext,
       "'. Readable extensions are ",
       paste(.HLA_FILE_EXT, collapse = ", "), ".", call. = FALSE)
}

#' Read non-blank lines, keeping any leading sample id before a whitespace run
#'
#' @description
#' Accepts both a bare GL String per line and the two-column `"<id> <gl>"`
#' spelling, naming the result in the latter case so [parseGLString()] picks the
#' identifiers up.
#'
#' @keywords internal
#' @noRd
.readGlLines <- function(path) {
  lines <- trimws(readLines(path, warn = FALSE))
  lines <- lines[nzchar(lines) & !startsWith(lines, "#")]
  if (length(lines) == 0L) {
    return(character(0))
  }
  two_col <- grepl("^[^[:space:]]+[[:space:]]+[^[:space:]]+$", lines)
  if (all(two_col)) {
    ids <- sub("^([^[:space:]]+)[[:space:]]+.*$", "\\1", lines)
    gl <- sub("^[^[:space:]]+[[:space:]]+", "", lines)
    return(stats::setNames(gl, ids))
  }
  lines
}

#' Detect, parse and normalize one input
#' @keywords internal
#' @noRd
.loadOneHLA <- function(data, source, format, colmap, verbose) {
  fmt <- format
  if (is.null(fmt)) {
    det <- detectHLAFormat(data, verbose = FALSE)
    if (is.na(det$format)) {
      stop(.detectFailure(det$scores, source = source), call. = FALSE)
    }
    fmt <- det$format
    if (verbose) {
      where <- if (is.na(source)) "input" else basename(source)
      message("loadHLA: read '", where, "' as format '", fmt, "' (score ",
              format(round(det$scores[1], 2), nsmall = 2), ").")
    }
  }

  spec <- .getHlaFormat(fmt)
  calls <- spec$parse(data, colmap)
  calls <- .normalizeCallsTable(calls, format = fmt, source = source)
  attr(calls, "hla_format") <- fmt
  attr(calls, "hla_source") <- source
  calls
}

#' Bring a parser's output up to the full calls schema
#'
#' @description
#' A registered parser may return only the columns it knows about. Everything
#' else is derived here, so a third-party reader stays short and cannot produce
#' a table the accessors choke on.
#'
#' @keywords internal
#' @noRd
.normalizeCallsTable <- function(calls, format, source) {
  if (!is.data.frame(calls)) {
    stop("The '", format, "' parser must return a data frame of calls; got ",
         class(calls)[1], ".", call. = FALSE)
  }
  dt <- data.table::as.data.table(calls)
  if (nrow(dt) == 0L) {
    return(.emptyCalls())
  }
  missing_req <- setdiff(c("sample_id", "locus"), colnames(dt))
  if (length(missing_req) > 0L) {
    stop("The '", format, "' parser returned a table without the required ",
         "column(s): ", paste(missing_req, collapse = ", "), ".",
         call. = FALSE)
  }
  if (!"allele_raw" %in% colnames(dt)) {
    if (!"allele" %in% colnames(dt)) {
      stop("The '", format, "' parser returned no 'allele' or 'allele_raw' ",
           "column.", call. = FALSE)
    }
    dt[, "allele_raw" := as.character(dt$allele)]
  }

  dt[, "sample_id" := as.character(dt$sample_id)]
  dt[, "locus" := .normalizeLocus(dt$locus)]
  dt[, "allele_raw" := as.character(dt$allele_raw)]

  # anything the parser left out is classified from allele_raw
  need <- setdiff(c("allele", "call_type", "resolution", "candidates"),
                  colnames(dt))
  if (length(need) > 0L) {
    cls <- lapply(dt$allele_raw, .classifyCall)
    if ("allele" %in% need) {
      dt[, "allele" := vapply(cls, function(z) z$allele, character(1))]
    }
    if ("call_type" %in% need) {
      dt[, "call_type" := vapply(cls, function(z) z$call_type, character(1))]
    }
    if ("resolution" %in% need) {
      dt[, "resolution" := vapply(cls, function(z) as.integer(z$resolution),
                                  integer(1))]
    }
    if ("candidates" %in% need) {
      dt[, "candidates" := lapply(cls, function(z) z$candidates[[1]])]
    }
  }
  if (!"locus_src" %in% colnames(dt)) {
    dt[, "locus_src" := if (is.na(source)) format else basename(source)]
  }
  if (!"copy" %in% colnames(dt)) {
    dt[, "copy" := NA_integer_]
  }
  dt[, "copy" := as.integer(dt$copy)]

  dt <- .renumberCopies(dt)
  dt[, .CALLS_COLS, with = FALSE]
}

#' Print a list of loaded calls tables
#'
#' @param x An `hla_calls_list` as returned by [loadHLA()].
#' @param ... Unused.
#'
#' @return Invisibly returns `x`.
#'
#' @examples
#' calls <- loadHLA(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"),
#'                  verbose = FALSE)
#' print(calls)
#'
#' @export
print.hla_calls_list <- function(x, ...) {
  cat("HLA calls, as loaded\n")
  cat("--------------------\n")
  cat("Inputs:", length(x), "\n\n")
  for (nm in names(x)) {
    tab <- x[[nm]]
    cat(sprintf("  %-20s format=%-9s samples=%-5d calls=%-6d loci=%s\n",
                nm,
                attr(tab, "hla_format") %||% "?",
                length(unique(tab$sample_id)),
                nrow(tab),
                paste(utils::head(.alphanumericalSort(unique(tab$locus)), 8),
                      collapse = ",")))
  }
  cat("\nPass to combineHLA() to build an hla_genotype object.\n")
  invisible(x)
}

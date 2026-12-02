# ---------------------------------------------------------------------------
# GL String support.
#
# GL String is the ASHI / IHIWS standard text representation of a genotype. It
# is also what NMDP HML files carry inside their <genotype-list> elements, so
# the parser here is a prerequisite for HML import.
#
# Five delimiters, in order from loosest to tightest binding:
#
#   ^   gene          separates the genotypes of different loci
#   |   genotype list alternative whole genotypes (genotype-level ambiguity)
#   +   gene copy     separates the copies within one locus
#   ~   phase         alleles in cis on the same haplotype
#   /   allele list   alternative alleles for one copy
#
# So "HLA-A*01:01+HLA-A*02:01^HLA-B*07:02+HLA-B*08:01" is a two-locus genotype,
# and "HLA-A*01:01/HLA-A*01:02+HLA-A*02:01" has an ambiguous first copy.
#
# The normalized calls table is one row per (sample, locus, copy), which cannot
# represent "|" or "~" losslessly. parseGLString() therefore records the first
# genotype of a "|" list and reports how many alternatives existed, and keeps
# phase groups as an attribute rather than silently discarding or flattening
# them. Callers that need the exact string should retain it verbatim.
# ---------------------------------------------------------------------------

#' GL String delimiters, loosest binding first
#' @keywords internal
#' @noRd
.GL_DELIM <- c(gene = "^", genotype = "|", copy = "+", phase = "~", allele = "/")

#' Parse a GL String into normalized HLA calls
#'
#' @description
#' Converts one or more GL Strings into the long-form calls table used
#' throughout the package.
#'
#' @details
#' Genotype-level ambiguity (`|`) cannot be represented in a table with one row
#' per locus copy. The first alternative is used and the number of alternatives
#' is returned as the `n_genotypes` attribute, so a caller can detect that
#' information was set aside. Phase (`~`) is likewise not a column; phase group
#' membership is returned as the `phase` attribute, indexed to the rows of the
#' result.
#'
#' @param gl Character vector of GL Strings, one per sample. Names, if present,
#'   are used as sample identifiers.
#' @param sample_id Optional character vector of sample identifiers, overriding
#'   any names on `gl`. Defaults to `sample1..n`.
#'
#' @return A `data.table` of calls with the package's standard columns, carrying
#'   `n_genotypes` and `phase` attributes.
#'
#' @examples
#' gl <- "HLA-A*01:01+HLA-A*02:01^HLA-B*07:02+HLA-B*08:01"
#' parseGLString(gl)
#'
#' # an ambiguous copy becomes a candidate list
#' parseGLString("HLA-A*01:01/HLA-A*01:02+HLA-A*02:01")
#'
#' @seealso [asGLString()]
#' @export
parseGLString <- function(gl, sample_id = NULL) {
  if (!is.character(gl)) {
    stop("'gl' must be a character vector of GL Strings.", call. = FALSE)
  }
  if (length(gl) == 0L) {
    out <- .emptyCalls()
    attr(out, "n_genotypes") <- integer(0)
    attr(out, "phase") <- character(0)
    return(out)
  }

  ids <- sample_id %||% names(gl) %||% paste0("sample", seq_along(gl))
  if (length(ids) != length(gl)) {
    stop("'sample_id' must have the same length as 'gl'.", call. = FALSE)
  }
  if (anyDuplicated(ids) > 0L) {
    stop("Sample identifiers must be unique.", call. = FALSE)
  }

  n_geno <- stats::setNames(integer(length(gl)), ids)
  pieces <- vector("list", length(gl))

  for (k in seq_along(gl)) {
    one <- trimws(gl[k])
    if (is.na(one) || !nzchar(one)) {
      n_geno[k] <- 0L
      next
    }
    # genotype-level ambiguity binds looser than the gene separator in the
    # grammar, but in practice "|" appears within a locus block; split per block
    # so a "|" in one locus does not discard the others.
    blocks <- .glSplit(one, .GL_DELIM[["gene"]])
    alts <- 1L
    rows <- list()
    for (blk in blocks) {
      genotypes <- .glSplit(blk, .GL_DELIM[["genotype"]])
      alts <- max(alts, length(genotypes))
      rows <- c(rows, list(.glParseGenotype(genotypes[1], ids[k])))
    }
    n_geno[k] <- alts
    pieces[[k]] <- data.table::rbindlist(rows, use.names = TRUE)
  }

  out <- data.table::rbindlist(
    pieces[!vapply(pieces, is.null, logical(1))],
    use.names = TRUE
  )
  if (nrow(out) == 0L) {
    out <- .emptyCalls()
    attr(out, "n_genotypes") <- n_geno
    attr(out, "phase") <- character(0)
    return(out)
  }
  # order the rows FIRST, then lift the phase column out, or the returned
  # attribute no longer lines up with the rows it describes
  data.table::setorderv(out, c("sample_id", "locus", "copy"))
  phase <- out$.phase
  out[, ".phase" := NULL]
  data.table::setcolorder(out, .CALLS_COLS)
  attr(out, "n_genotypes") <- n_geno
  attr(out, "phase") <- phase
  out[]
}

#' Parse one unambiguous genotype block into calls rows
#' @keywords internal
#' @noRd
.glParseGenotype <- function(genotype, sample_id) {
  copies <- .glSplit(genotype, .GL_DELIM[["copy"]])
  rows <- list()
  copy_no <- 0L
  for (ci in seq_along(copies)) {
    # a copy may itself be a phased haplotype: A*01:01~B*07:02
    members <- .glSplit(copies[ci], .GL_DELIM[["phase"]])
    phase_tag <- if (length(members) > 1L) paste0("h", ci) else NA_character_
    for (m in members) {
      copy_no <- copy_no + 1L
      rows <- c(rows, list(.glParseCopy(m, sample_id, copy_no, phase_tag)))
    }
  }
  dt <- data.table::rbindlist(rows, use.names = TRUE)
  # number copies within each locus rather than across the whole block
  dt[, "copy" := seq_len(.N), by = "locus"]
  dt
}

#' Parse a single GL String copy (possibly an allele list) into one row
#' @keywords internal
#' @noRd
.glParseCopy <- function(copy_str, sample_id, copy_no, phase_tag) {
  alleles <- .glSplit(copy_str, .GL_DELIM[["allele"]])
  alleles <- .stripHlaPrefix(alleles)
  raw <- paste(alleles, collapse = "/")

  cls <- .classifyCall(raw)
  locus <- .glLocus(alleles[1])

  data.table::data.table(
    sample_id  = sample_id,
    locus      = locus,
    copy       = as.integer(copy_no),
    allele     = cls$allele,
    allele_raw = raw,
    call_type  = cls$call_type,
    resolution = as.integer(cls$resolution),
    candidates = list(cls$candidates[[1]]),
    locus_src  = "glstring",
    .phase     = phase_tag
  )
}

#' Split on a single-character GL delimiter
#' @keywords internal
#' @noRd
.glSplit <- function(x, delim) {
  parts <- trimws(strsplit(x, delim, fixed = TRUE)[[1]])
  parts[nzchar(parts)]
}

#' Drop the "HLA-" prefix GL Strings carry on every allele
#' @keywords internal
#' @noRd
.stripHlaPrefix <- function(x) {
  sub("^HLA[-_]", "", trimws(x))
}

#' Locus of a GL String allele token
#' @keywords internal
#' @noRd
.glLocus <- function(x) {
  p <- .parseAllele(x)
  if (!is.null(p)) {
    return(p$locus)
  }
  # serologic or otherwise unparseable: take the leading locus-like token
  sub("[*].*$", "", .stripHlaPrefix(x))
}

#' Render HLA calls as GL Strings
#'
#' @description
#' The inverse of [parseGLString()]: produces one GL String per sample, with
#' loci joined by `^`, copies within a locus by `+`, and ambiguous calls by `/`.
#'
#' @details
#' A GL String names alleles, so only calls that have an allele representation
#' are written. Untyped and absent slots are omitted silently, since neither
#' has any representation in the grammar. Serologic calls are omitted with a
#' warning: writing `HLA-A1` would be syntactically valid and would re-parse as
#' a locus named `A1`, so the string would round trip into nonsense. Convert
#' serologic calls to alleles first if they are needed.
#'
#' A sample with nothing left to write yields `NA_character_` rather than an
#' empty string, so a caller can tell an unwritable genotype from one that
#' happens to be empty.
#'
#' @param x An `hla_genotype` object, or a calls `data.table`.
#' @param sample Optional sample id(s) to restrict to.
#' @param prefix If `TRUE` (default) each allele is written with the `HLA-`
#'   prefix, as GL Strings conventionally are.
#'
#' @return A named character vector of GL Strings, one per sample;
#'   `NA_character_` for a sample with no writable call.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02", B_2 = "B*08:01"
#' ))
#' asGLString(geno)
#'
#' # round trip
#' parseGLString(asGLString(geno))
#'
#' @seealso [parseGLString()]
#' @export
asGLString <- function(x, sample = NULL, prefix = TRUE) {
  dt <- if (inherits(x, "hla_genotype")) hlaCalls(x) else data.table::as.data.table(x)
  if (!all(c("sample_id", "locus", "copy", "allele_raw") %in% colnames(dt))) {
    stop("'x' must be an hla_genotype object or a normalized calls table.",
         call. = FALSE)
  }
  if (!is.null(sample)) {
    keep <- dt$sample_id %in% sample
    dt <- dt[keep]
  }
  if (nrow(dt) == 0L) {
    return(character(0))
  }

  # A GL String names alleles. Untyped and absent slots have no representation
  # at all, and a serologic antigen has none either: emitting "HLA-A1" would
  # look syntactically valid and re-parse as a locus named "A1". Dropping those
  # calls with a warning is the only honest option; convert them to alleles
  # with fromSerology() first if they are needed.
  if ("call_type" %in% colnames(dt) && any(dt$call_type == "serology")) {
    affected <- unique(dt$sample_id[dt$call_type == "serology"])
    warning("Dropped ", sum(dt$call_type == "serology"), " serologic call(s) ",
            "for sample(s) ", paste(utils::head(affected, 5), collapse = ", "),
            if (length(affected) > 5) ", ..." else "",
            ": serologic antigens have no GL String representation.",
            call. = FALSE)
  }

  samples <- unique(dt$sample_id)
  vapply(samples, function(s) {
    rows <- dt[dt$sample_id == s]
    loci <- unique(rows$locus)
    blocks <- vapply(loci, function(l) {
      lr <- rows[rows$locus == l]
      lr <- lr[order(lr$copy)]
      keep <- !(lr$call_type %in% c("untyped", "absent", "serology"))
      lr <- lr[keep]
      if (nrow(lr) == 0L) {
        return(NA_character_)
      }
      copies <- vapply(lr$allele_raw, function(v) {
        parts <- .stripHlaPrefix(.glSplit(v, .GL_DELIM[["allele"]]))
        if (prefix) {
          parts <- paste0("HLA-", parts)
        }
        paste(parts, collapse = .GL_DELIM[["allele"]])
      }, character(1), USE.NAMES = FALSE)
      paste(copies, collapse = .GL_DELIM[["copy"]])
    }, character(1), USE.NAMES = FALSE)
    blocks <- blocks[!is.na(blocks)]
    if (length(blocks) == 0L) {
      return(NA_character_)
    }
    paste(blocks, collapse = .GL_DELIM[["gene"]])
  }, character(1), USE.NAMES = TRUE)
}

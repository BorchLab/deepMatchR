# ---------------------------------------------------------------------------
# The bridge into Bioconductor containers.
#
# One SummarizedExperiment, not a MultiAssayExperiment: residue dosage, eplet
# presence and binding scores all live on the same samples, which is one SE
# with several assays. MAE exists for assays over different, partially
# overlapping sample sets, and buying that generality here would cost a large
# dependency for nothing.
#
# Features are locus slots (A_1, A_2, B_1, ...) and columns are samples, which
# is the orientation every Bioconductor verb expects.
# ---------------------------------------------------------------------------

#' Assays that can be built from the calls table
#' @keywords internal
#' @noRd
.SE_ASSAYS <- c("allele", "allele_raw", "call_type", "resolution", "ambiguous")

#' Coerce a Genotype Object to a SummarizedExperiment
#'
#' @description
#' Turns an `hla_genotype` into a `SummarizedExperiment` with one row per
#' locus slot and one column per sample, so the object can be handed to the
#' rest of Bioconductor. `as(x, "SummarizedExperiment")` does the same thing.
#'
#' @param x An `hla_genotype` object.
#' @param assays Which assays to build, from `"allele"`, `"allele_raw"`,
#'   `"call_type"`, `"resolution"` and `"ambiguous"`. The first becomes the
#'   container's primary assay.
#' @param ... Unused.
#'
#' @return A `SummarizedExperiment`.
#'
#' @details
#' `rowData` carries the `locus` and `copy` of each slot, so a row subset by
#' locus is a `rowData` query. `colData` is whatever [hlaMeta()] holds.
#' `metadata` keeps the fields that are properties of the typing rather than of
#' any one call: `loci`, `imgt_version`, `typing` and `provenance`.
#'
#' Only `resolution` and `ambiguous` are numeric or logical; the allele and
#' call-type assays are character matrices. That is deliberate -- an allele
#' name is not a measurement, and encoding it as one is how allele identity
#' gets silently treated as an ordered quantity. The numeric assay downstream
#' modelling wants is residue dosage, which [hlaDosage()] builds; its features
#' are residues rather than locus slots, so it is a different row space and
#' goes into its own container.
#'
#' Rows are ordered by locus, in the object's own locus order, then by copy, so
#' two objects over the same panel coerce to the same row order.
#'
#' @seealso [hlaCalls()] for the long form this is built from, [hlaDosage()]
#'   for the numeric residue-level matrix.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = c("A*01:01", "A*02:01"),
#'   A_2 = c("A*02:01", "A*03:01"),
#'   B_1 = c("B*07:02", "B*08:01")
#' ))
#' se <- asSummarizedExperiment(geno)
#' dim(se)
#' SummarizedExperiment::assayNames(se)
#'
#' @export
asSummarizedExperiment <- function(x, assays = .SE_ASSAYS, ...) {
  if (!inherits(x, "hla_genotype")) {
    stop("'x' must be an hla_genotype object.", call. = FALSE)
  }
  assays <- match.arg(assays, .SE_ASSAYS, several.ok = TRUE)

  dt <- data.table::as.data.table(hlaCalls(x))
  if (nrow(dt) == 0L) {
    stop("Nothing to coerce: the object holds no calls.", call. = FALSE)
  }

  samples <- hlaSamples(x)
  feat <- unique(data.frame(locus = dt$locus, copy = dt$copy,
                            stringsAsFactors = FALSE))
  ord <- order(match(feat$locus, hlaLoci(x)), feat$copy)
  feat <- feat[ord, , drop = FALSE]
  rownames(feat) <- paste0(feat$locus, "_", feat$copy)

  row_key <- paste0(dt$locus, "_", dt$copy)
  cell <- cbind(match(row_key, rownames(feat)), match(dt$sample_id, samples))

  build <- function(values, empty) {
    m <- matrix(empty, nrow = nrow(feat), ncol = length(samples),
                dimnames = list(rownames(feat), samples))
    m[cell] <- values
    m
  }

  assay_list <- list()
  for (a in assays) {
    assay_list[[a]] <- switch(
      a,
      allele     = build(dt$allele, NA_character_),
      allele_raw = build(dt$allele_raw, NA_character_),
      call_type  = build(dt$call_type, NA_character_),
      resolution = build(as.integer(dt$resolution), NA_integer_),
      ambiguous  = build(dt$call_type %in% c("ambiguity_list", "nmdp_code") |
                           lengths(dt$candidates) > 1L, NA)
    )
  }

  meta <- hlaMeta(x)
  if (is.null(meta) || nrow(meta) != length(samples)) {
    meta <- data.frame(row.names = samples)
  } else {
    meta <- as.data.frame(meta)
    rownames(meta) <- samples
  }

  SummarizedExperiment::SummarizedExperiment(
    assays = assay_list,
    rowData = feat,
    colData = meta,
    metadata = list(
      loci = hlaLoci(x),
      imgt_version = imgtVersion(x),
      typing = x$typing,
      provenance = x$provenance
    )
  )
}

#' Rebuild a genotype object from a SummarizedExperiment
#'
#' @description
#' The inverse of [asSummarizedExperiment()], for a container that carries the
#' `locus` and `copy` columns in its `rowData`. Anything else cannot be read
#' as HLA calls and is refused rather than guessed at.
#'
#' @param se A `SummarizedExperiment`.
#'
#' @return An `hla_genotype` object.
#'
#' @details
#' The `allele_raw` assay is preferred when present, because it is the input as
#' it arrived and everything else in the schema is derived from it. With only
#' the `allele` assay the serologic, absent and untyped distinctions that
#' `allele_raw` carries are gone, and those calls come back as `untyped`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
#' back <- fromSummarizedExperiment(asSummarizedExperiment(geno))
#' hlaAlleles(back)
#'
#' @export
fromSummarizedExperiment <- function(se) {
  if (!methods::is(se, "SummarizedExperiment")) {
    stop("'se' must be a SummarizedExperiment.", call. = FALSE)
  }
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  if (!all(c("locus", "copy") %in% colnames(rd))) {
    stop("rowData(se) must carry 'locus' and 'copy' columns to be read as ",
         "HLA calls; found: ", paste(colnames(rd), collapse = ", "), ".",
         call. = FALSE)
  }
  an <- SummarizedExperiment::assayNames(se)
  use <- if ("allele_raw" %in% an) "allele_raw" else if ("allele" %in% an) {
    "allele"
  } else {
    stop("se has no 'allele_raw' or 'allele' assay; assays present: ",
         paste(an, collapse = ", "), ".", call. = FALSE)
  }
  m <- SummarizedExperiment::assay(se, use)

  long <- data.frame(
    sample_id = rep(colnames(m), each = nrow(m)),
    locus = rep(as.character(rd$locus), times = ncol(m)),
    copy = rep(as.integer(rd$copy), times = ncol(m)),
    allele_raw = as.vector(m),
    stringsAsFactors = FALSE
  )
  calls <- .normalizeCallsTable(long, format = use,
                                source = "SummarizedExperiment")

  meta <- as.data.frame(SummarizedExperiment::colData(se))
  if (ncol(meta) == 0L) {
    meta <- NULL
  }
  md <- S4Vectors::metadata(se)

  .newHlaGenotype(
    calls = calls,
    loci = md$loci %||% .orderLoci(unique(calls$locus)),
    metadata = meta,
    typing = md$typing,
    imgt_version = md$imgt_version,
    provenance = md$provenance
  )
}

#' Coercion methods
#'
#' @description
#' `as(x, "SummarizedExperiment")` and `as(se, "hla_genotype")`, wrapping
#' [asSummarizedExperiment()] and [fromSummarizedExperiment()].
#'
#' @name hla_genotype-coercion
#' @importFrom methods setAs
#' @keywords internal
NULL

methods::setOldClass("hla_genotype")

methods::setAs("hla_genotype", "SummarizedExperiment",
               function(from) asSummarizedExperiment(from))

methods::setAs("SummarizedExperiment", "hla_genotype",
               function(from) fromSummarizedExperiment(from))

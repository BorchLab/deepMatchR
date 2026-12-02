# ---------------------------------------------------------------------------
# Accessors for hla_genotype objects.
#
# These exist so that user code, documentation and vignettes stop reaching into
# the object with `$`. Every accessor reads the normalized `calls` table when the
# object carries one and otherwise derives it from the legacy wide `data` frame,
# so the whole API works on objects built by the current hlaGeno() without any
# change to the constructor.
# ---------------------------------------------------------------------------

#' Normalized HLA calls
#'
#' @description
#' Returns the long-form table of HLA calls: one row per sample, locus and copy.
#' See the `call_type` column to distinguish resolved alleles from serologic
#' calls, ambiguity lists, NMDP codes, absent genes and untyped slots.
#'
#' @param x An `hla_genotype` object.
#' @param ... Unused.
#'
#' @return A `data.table` with columns `sample_id`, `locus`, `copy`, `allele`,
#'   `allele_raw`, `call_type`, `resolution`, `candidates` and `locus_src`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
#' hlaCalls(geno)
#'
#' @export
hlaCalls <- function(x, ...) {
  UseMethod("hlaCalls")
}

#' @rdname hlaCalls
#' @export
hlaCalls.hla_genotype <- function(x, ...) {
  if (!is.null(x$calls) && nrow(x$calls) > 0L) {
    return(data.table::as.data.table(x$calls))
  }
  .wideToCalls(x$data)
}

#' Per-sample metadata
#'
#' @description
#' Covariates carried alongside the typing. When the object predates the
#' metadata field, any non-allele columns of the underlying wide data frame are
#' returned instead, so a spreadsheet with `age` and `outcome` columns yields
#' those for free.
#'
#' @param x An `hla_genotype` object.
#' @param value A data frame with one row per sample.
#' @param ... Unused.
#'
#' @return A `data.frame` with one row per sample.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01", age = 50))
#' hlaMeta(geno)
#'
#' @export
hlaMeta <- function(x, ...) {
  UseMethod("hlaMeta")
}

#' @rdname hlaMeta
#' @export
hlaMeta.hla_genotype <- function(x, ...) {
  if (!is.null(x$metadata)) {
    return(as.data.frame(x$metadata, stringsAsFactors = FALSE))
  }
  df <- x$data
  keep <- setdiff(colnames(df), .alleleCols(df, value = TRUE))
  if (length(keep) == 0L) {
    return(data.frame(row.names = seq_len(nrow(df))))
  }
  as.data.frame(df[, keep, drop = FALSE], stringsAsFactors = FALSE)
}

#' @rdname hlaMeta
#' @export
`hlaMeta<-` <- function(x, value) {
  stopifnot(inherits(x, "hla_genotype"), is.data.frame(value))
  n <- length(hlaSamples(x))
  if (nrow(value) != n) {
    stop("'value' must have one row per sample (expected ", n,
         ", got ", nrow(value), ").", call. = FALSE)
  }
  x$metadata <- value
  x
}

#' Loci present in a genotype object
#'
#' @description
#' Replaces direct use of `$locus_present`. Unlike the inference that field was
#' built with, non-allele columns such as `sample_id` or `age` never produce a
#' spurious locus.
#'
#' @param x An `hla_genotype` object.
#' @param ... Unused.
#'
#' @return Character vector of loci.
#'
#' @examples
#' geno <- hlaGeno(data.frame(sample_id = "s1", A_1 = "A*01:01", age = 50))
#' hlaLoci(geno)
#'
#' @export
hlaLoci <- function(x, ...) {
  UseMethod("hlaLoci")
}

#' @rdname hlaLoci
#' @export
hlaLoci.hla_genotype <- function(x, ...) {
  if (!is.null(x$loci)) {
    return(x$loci)
  }
  .lociFromWide(x$data)
}

#' Sample identifiers
#'
#' @param x An `hla_genotype` object.
#' @param ... Unused.
#'
#' @return Character vector of sample ids.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = c("A*01:01", "A*02:01")))
#' hlaSamples(geno)
#'
#' @export
hlaSamples <- function(x, ...) {
  UseMethod("hlaSamples")
}

#' @rdname hlaSamples
#' @export
hlaSamples.hla_genotype <- function(x, ...) {
  unique(hlaCalls(x)$sample_id)
}

#' Allele calls as a matrix
#'
#' @param x An `hla_genotype` object.
#' @param locus Optional locus or loci to restrict to.
#' @param sample Optional sample id(s) to restrict to.
#' @param raw If `TRUE` return `allele_raw` (preserving ambiguity strings and
#'   serologic calls); otherwise return the canonical `allele`, which is `NA`
#'   for anything not resolved to a single allele.
#' @param ... Unused.
#'
#' @return A character matrix, samples by `<locus>_<copy>`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01", B_1 = "B*07:02"))
#' hlaAlleles(geno)
#' hlaAlleles(geno, locus = "A")
#'
#' @export
hlaAlleles <- function(x, ...) {
  UseMethod("hlaAlleles")
}

#' @rdname hlaAlleles
#' @export
hlaAlleles.hla_genotype <- function(x, locus = NULL, sample = NULL,
                                    raw = TRUE, ...) {
  dt <- hlaCalls(x)
  # NB: compute the masks outside `[`. data.table evaluates an `i` expression
  # with the columns in scope, so `dt$locus %in% locus` inside the brackets
  # resolves `locus` to the COLUMN rather than this argument, making the filter
  # unconditionally TRUE.
  if (!is.null(locus)) {
    keep <- dt$locus %in% locus
    dt <- dt[keep]
  }
  if (!is.null(sample)) {
    keep <- dt$sample_id %in% sample
    dt <- dt[keep]
  }
  if (nrow(dt) == 0L) {
    return(matrix(character(0), nrow = 0L, ncol = 0L))
  }
  vals <- if (raw) dt$allele_raw else dt$allele
  samples <- unique(dt$sample_id)
  key <- paste0(dt$locus, "_", dt$copy)
  cols <- unique(key)
  out <- matrix(NA_character_, nrow = length(samples), ncol = length(cols),
                dimnames = list(samples, cols))
  out[cbind(match(dt$sample_id, samples), match(key, cols))] <- vals
  out
}

#' IMGT/HLA release recorded on the object
#'
#' @param x An `hla_genotype` object.
#' @param value An IMGT release string, e.g. `"3.57.0"`.
#' @param ... Unused.
#'
#' @return Character scalar, `NA_character_` when not recorded.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01"))
#' imgtVersion(geno) <- "3.57.0"
#' imgtVersion(geno)
#'
#' @export
imgtVersion <- function(x, ...) {
  UseMethod("imgtVersion")
}

#' @rdname imgtVersion
#' @export
imgtVersion.hla_genotype <- function(x, ...) {
  x$imgt_version %||% NA_character_
}

#' @rdname imgtVersion
#' @export
`imgtVersion<-` <- function(x, value) {
  stopifnot(inherits(x, "hla_genotype"))
  x$imgt_version <- as.character(value)
  x
}

#' Typing resolution per sample and locus
#'
#' @description
#' The number of fields resolved for each call. `NA` where the call is not a
#' single allele (serology, an NMDP code, an absent gene or an untyped slot).
#'
#' @param x An `hla_genotype` object.
#' @param ... Unused.
#'
#' @return An integer matrix, samples by `<locus>_<copy>`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01:01:01", A_2 = "A*02:01"))
#' typingResolution(geno)
#'
#' @export
typingResolution <- function(x, ...) {
  UseMethod("typingResolution")
}

#' @rdname typingResolution
#' @export
typingResolution.hla_genotype <- function(x, ...) {
  dt <- hlaCalls(x)
  if (nrow(dt) == 0L) {
    return(matrix(integer(0), nrow = 0L, ncol = 0L))
  }
  samples <- unique(dt$sample_id)
  key <- paste0(dt$locus, "_", dt$copy)
  cols <- unique(key)
  out <- matrix(NA_integer_, nrow = length(samples), ncol = length(cols),
                dimnames = list(samples, cols))
  out[cbind(match(dt$sample_id, samples), match(key, cols))] <- dt$resolution
  out
}

#' Observed copy number per locus
#'
#' @description
#' Counts calls that resolved to an actual allele. This is the accessor that
#' makes DRB3/4/5 tractable: a locus with no rows was never on the panel, a
#' locus whose call is `absent` was typed and found not present, and both are
#' distinguishable from a locus that was attempted but returned nothing.
#'
#' @param x An `hla_genotype` object.
#' @param loci Optional loci to restrict to.
#' @param ... Unused.
#'
#' @return An integer matrix, samples by loci.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   DRB3_1 = "DRBX*NNNN"
#' ))
#' copyNumber(geno)
#'
#' @export
copyNumber <- function(x, ...) {
  UseMethod("copyNumber")
}

#' @rdname copyNumber
#' @export
copyNumber.hla_genotype <- function(x, loci = NULL, ...) {
  dt <- hlaCalls(x)
  if (!is.null(loci)) {
    keep <- dt$locus %in% loci
    dt <- dt[keep]
  }
  if (nrow(dt) == 0L) {
    return(matrix(integer(0), nrow = 0L, ncol = 0L))
  }
  samples <- unique(dt$sample_id)
  lo <- unique(dt$locus)
  counted <- dt$call_type %in% c("allele", "p_group", "g_group", "ambiguity_list")
  tab <- table(factor(dt$sample_id[counted], levels = samples),
               factor(dt$locus[counted], levels = lo))
  matrix(as.integer(tab), nrow = length(samples), ncol = length(lo),
         dimnames = list(samples, lo))
}

#' Homozygosity per locus
#'
#' @description
#' `TRUE` where every resolved call at a locus is the same allele and more than
#' one copy was resolved. A locus with a single resolved call and an untyped
#' second slot is `NA`, not `TRUE`: the wide format cannot tell a homozygote from
#' an unreported second allele, and this accessor refuses to guess.
#'
#' @param x An `hla_genotype` object.
#' @param loci Optional loci to restrict to.
#' @param ... Unused.
#'
#' @return A logical matrix, samples by loci.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*01:01", B_1 = "B*07:02"))
#' isHomozygous(geno)
#'
#' @export
isHomozygous <- function(x, ...) {
  UseMethod("isHomozygous")
}

#' @rdname isHomozygous
#' @export
isHomozygous.hla_genotype <- function(x, loci = NULL, ...) {
  dt <- hlaCalls(x)
  if (!is.null(loci)) {
    keep <- dt$locus %in% loci
    dt <- dt[keep]
  }
  if (nrow(dt) == 0L) {
    return(matrix(logical(0), nrow = 0L, ncol = 0L))
  }
  samples <- unique(dt$sample_id)
  lo <- unique(dt$locus)
  out <- matrix(NA, nrow = length(samples), ncol = length(lo),
                dimnames = list(samples, lo))
  for (s in samples) {
    for (l in lo) {
      sub <- dt[dt$sample_id == s & dt$locus == l]
      res <- sub$allele[!is.na(sub$allele)]
      if (length(res) < 2L) {
        # ambiguous between homozygote and missing second call
        out[s, l] <- NA
      } else {
        out[s, l] <- length(unique(res)) == 1L
      }
    }
  }
  out
}

#' Ambiguous calls
#'
#' @description
#' `TRUE` where a slot holds something other than one resolved allele: an
#' ambiguity list, an unexpanded NMDP code, or any call carrying more than one
#' candidate allele. The last covers a serologic call that [fromSerology()] has
#' expanded, which is ambiguous at allele level however it was recorded.
#'
#' @param x An `hla_genotype` object.
#' @param ... Unused.
#'
#' @return A logical matrix, samples by `<locus>_<copy>`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01/A*01:02", A_2 = "A*02:01"))
#' isAmbiguous(geno)
#'
#' @export
isAmbiguous <- function(x, ...) {
  UseMethod("isAmbiguous")
}

#' @rdname isAmbiguous
#' @export
isAmbiguous.hla_genotype <- function(x, ...) {
  dt <- hlaCalls(x)
  if (nrow(dt) == 0L) {
    return(matrix(logical(0), nrow = 0L, ncol = 0L))
  }
  samples <- unique(dt$sample_id)
  key <- paste0(dt$locus, "_", dt$copy)
  cols <- unique(key)
  out <- matrix(NA, nrow = length(samples), ncol = length(cols),
                dimnames = list(samples, cols))
  flag <- dt$call_type %in% c("ambiguity_list", "nmdp_code")
  if (is.list(dt$candidates)) {
    flag <- flag | lengths(dt$candidates) > 1L
  }
  out[cbind(match(dt$sample_id, samples), match(key, cols))] <- flag
  out
}

# --- subsetting, dimensions, coercion -------------------------------------

#' Subset a genotype object by sample and locus
#'
#' @param x An `hla_genotype` object.
#' @param i Samples: character ids, integer positions or logical.
#' @param j Loci: character names, integer positions or logical.
#' @param ... Unused.
#' @param drop Ignored; present for signature compatibility.
#'
#' @return An `hla_genotype` object.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = c("A*01:01", "A*02:01"),
#'   B_1 = c("B*07:02", "B*08:01")
#' ))
#' geno[1, ]
#' geno[, "A"]
#'
#' @export
`[.hla_genotype` <- function(x, i, j, ..., drop = FALSE) {
  samples <- hlaSamples(x)
  loci <- hlaLoci(x)

  sel_s <- if (missing(i)) samples else .resolveIndex(i, samples, "sample")
  sel_l <- if (missing(j)) loci else .resolveIndex(j, loci, "locus")

  dt <- hlaCalls(x)
  dt <- dt[dt$sample_id %in% sel_s & dt$locus %in% sel_l]

  # the calls table is passed straight through, so the subset keeps its real
  # sample identifiers instead of regenerating sample1..n from a wide view
  meta <- hlaMeta(x)
  meta_sub <- NULL
  if (nrow(meta) == length(samples) && ncol(meta) > 0L) {
    meta_sub <- meta[match(sel_s, samples), , drop = FALSE]
    rownames(meta_sub) <- sel_s
  }
  gl_sub <- if (!is.null(x$gl)) x$gl[names(x$gl) %in% sel_s] else NULL

  .newHlaGenotype(calls = dt, loci = sel_l, metadata = meta_sub,
                  typing = x$typing, imgt_version = x$imgt_version,
                  gl = gl_sub, provenance = x$provenance)
}

#' Resolve a character / numeric / logical index against a set of names
#' @keywords internal
#' @noRd
.resolveIndex <- function(idx, universe, what) {
  if (is.logical(idx)) {
    if (length(idx) != length(universe)) {
      stop("Logical ", what, " index must have length ", length(universe),
           ".", call. = FALSE)
    }
    return(universe[idx])
  }
  if (is.numeric(idx)) {
    if (any(idx < 1L | idx > length(universe))) {
      stop("Numeric ", what, " index out of bounds.", call. = FALSE)
    }
    return(universe[idx])
  }
  missing_names <- setdiff(idx, universe)
  if (length(missing_names) > 0L) {
    stop("Unknown ", what, "(s): ", paste(missing_names, collapse = ", "),
         ".", call. = FALSE)
  }
  idx
}

#' Dimensions of a genotype object
#'
#' @param x An `hla_genotype` object.
#' @return Integer vector `c(n_samples, n_loci)`.
#'
#' @examples
#' dim(hlaGeno(data.frame(A_1 = "A*01:01", B_1 = "B*07:02")))
#'
#' @export
dim.hla_genotype <- function(x) {
  c(length(hlaSamples(x)), length(hlaLoci(x)))
}

#' Dimension names of a genotype object
#'
#' @param x An `hla_genotype` object.
#' @return A list of sample ids and loci.
#'
#' @examples
#' dimnames(hlaGeno(data.frame(A_1 = "A*01:01", B_1 = "B*07:02")))
#'
#' @export
dimnames.hla_genotype <- function(x) {
  list(hlaSamples(x), hlaLoci(x))
}

#' Coerce a genotype object to a data frame
#'
#' @param x An `hla_genotype` object.
#' @param row.names Unused; present for signature compatibility.
#' @param optional Unused; present for signature compatibility.
#' @param format `"wide"` for one row per sample with `<locus>_<copy>` columns,
#'   or `"long"` for the normalized calls table.
#' @param ... Unused.
#'
#' @return A `data.frame`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
#' as.data.frame(geno)
#' as.data.frame(geno, format = "long")
#'
#' @export
as.data.frame.hla_genotype <- function(x, row.names = NULL, optional = FALSE,
                                       format = c("wide", "long"), ...) {
  format <- match.arg(format)
  if (format == "long") {
    dt <- hlaCalls(x)
    # the list column does not belong in a plain data.frame
    dt <- dt[, setdiff(colnames(dt), "candidates"), with = FALSE]
    return(as.data.frame(dt, stringsAsFactors = FALSE))
  }
  .callsToWide(hlaCalls(x), loci = hlaLoci(x), sample_id_col = TRUE)
}

#' Summarize a genotype object
#'
#' @param object An `hla_genotype` object.
#' @param ... Unused.
#'
#' @return A `data.frame`, one row per locus, giving the number of samples with
#'   at least one resolved call, total resolved calls, and counts of ambiguous,
#'   absent and untyped slots.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02/B*07:03", DRB3_1 = "DRBX*NNNN"
#' ))
#' summary(geno)
#'
#' @export
summary.hla_genotype <- function(object, ...) {
  dt <- hlaCalls(object)
  if (nrow(dt) == 0L) {
    return(data.frame())
  }
  loci <- hlaLoci(object)
  rows <- lapply(loci, function(l) {
    sub <- dt[dt$locus == l]
    resolved <- !is.na(sub$allele)
    data.frame(
      locus      = l,
      # samples with any call here, resolved or not: a serologic or untyped
      # locus was still attempted, and reporting 0 samples for it reads as
      # though the locus were absent from the panel
      samples    = length(unique(sub$sample_id)),
      resolved   = sum(resolved),
      ambiguous  = sum(sub$call_type %in% c("ambiguity_list", "nmdp_code")),
      serologic  = sum(sub$call_type == "serology"),
      absent     = sum(sub$call_type == "absent"),
      untyped    = sum(sub$call_type == "untyped"),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

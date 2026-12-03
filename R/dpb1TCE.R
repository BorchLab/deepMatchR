# ---------------------------------------------------------------------------
# HLA-DPB1 T-cell-epitope (TCE) permissiveness.
#
# DPB1 is almost always mismatched in unrelated-donor HCT, which makes "is
# this mismatch tolerable?" the question that actually gets asked. The TCE
# algorithm answers it by sorting DPB1 alleles into immunogenicity groups and
# comparing the groups rather than the alleles: a mismatch within a group is
# permissive, a mismatch across groups is not, and which side carries the more
# immunogenic group gives the direction.
#
# The group assignments are read from IPD-IMGT/HLA's own reference file
# (tce/dpb_tce.csv) and bundled as `deepMatchR_dpb1_tce`. They are not
# derivable from the allele name, and not derivable from the sequence by any
# rule in the public literature, so nothing here infers a group -- an allele
# absent from the table comes back NA and says so.
#
# What is implemented is version 2.0 of the algorithm: reduce each side to its
# most immunogenic group, then compare. Versions 2.1 and 3.0 keep the same
# group assignments but refine directionality using immunopeptidome divergence
# and the group 3 core / non-core split, and that refinement is not publicly
# specified in a form this package could reproduce faithfully. The core
# annotation is therefore returned as data, for users who want to apply it,
# rather than silently folded into a classification that would not match the
# published tool.
# ---------------------------------------------------------------------------

.dpb1TceEnv <- new.env(parent = emptyenv())

#' The bundled DPB1 TCE table
#'
#' @return A data.frame of `allele` (two-field protein), `tce_group` and
#'   `core`, with the IPD release in the `imgt_version` attribute.
#' @keywords internal
#' @noRd
.loadDpb1Tce <- function() {
  if (!is.null(.dpb1TceEnv$tbl)) {
    return(.dpb1TceEnv$tbl)
  }
  tbl <- NULL
  tryCatch({
    ns <- asNamespace("deepMatchR")
    tbl <- get0("deepMatchR_dpb1_tce", envir = ns, ifnotfound = NULL)
  }, error = function(e) NULL)
  if (is.null(tbl)) {
    tryCatch({
      env <- new.env(parent = emptyenv())
      utils::data("deepMatchR_dpb1_tce", package = "deepMatchR", envir = env)
      tbl <- get("deepMatchR_dpb1_tce", envir = env)
    }, error = function(e) NULL)
  }
  if (is.null(tbl)) {
    stop("The bundled DPB1 TCE table was not found. Package data may not be ",
         "properly installed.", call. = FALSE)
  }
  ver <- attr(tbl, "imgt_version")
  out <- as.data.frame(tbl, stringsAsFactors = FALSE)
  attr(out, "imgt_version") <- ver
  .dpb1TceEnv$tbl <- out
  out
}

#' Expression suffix of an allele name
#'
#' @description
#' The letters trailing the last numeric field: `N` for a null allele, and
#' `Q`, `L`, `S`, `A`, `C` for the various qualified expression levels. `P`
#' and `G` are group designations rather than suffixes and are returned as
#' `""`, because they say nothing about expression.
#'
#' @param x Character vector of allele names.
#' @return Character vector of suffixes, `""` where there is none.
#' @keywords internal
#' @noRd
.alleleSuffix <- function(x) {
  last <- sub("^.*:", "", sub("^[^*]*\\*", "", x))
  sfx <- toupper(sub("^[0-9]*", "", last))
  sfx[!sfx %in% c("N", "Q", "L", "S", "A", "C")] <- ""
  sfx[is.na(x)] <- NA_character_
  sfx
}

#' TCE group for a vector of DPB1 allele names
#'
#' @param alleles Character vector of allele names.
#' @return A data.frame of `allele`, `tce_group` and `core`, one row per input
#'   in input order.
#' @keywords internal
#' @noRd
.dpb1Groups <- function(alleles) {
  tbl <- .loadDpb1Tce()
  n <- length(alleles)
  out <- data.frame(
    allele = alleles,
    tce_group = rep(NA_integer_, n),
    core = rep(NA_character_, n),
    stringsAsFactors = FALSE
  )
  if (n == 0L) {
    return(out)
  }
  # The suffix has to be read off the full name, before truncation. A null
  # allele such as DPB1*04:01:01:24N truncates to DPB1*04:01, which is a
  # perfectly good group 3 protein -- so truncating first would hand a null
  # allele the group of the expressed protein it is named after.
  null_allele <- !is.na(alleles) & .alleleSuffix(alleles) == "N"
  key <- .truncateAllele(alleles, 2L)
  key[!is.na(key) & !grepl("^DPB1\\*", key)] <- NA_character_
  hit <- match(key, tbl$allele)
  hit[null_allele] <- NA_integer_
  out$tce_group <- tbl$tce_group[hit]
  out$core <- tbl$core[hit]
  attr(out, "imgt_version") <- attr(tbl, "imgt_version")
  attr(out, "null_allele") <- null_allele
  out
}

#' HLA-DPB1 T-cell-epitope groups and permissiveness
#'
#' @description
#' DPB1 is mismatched in most unrelated-donor transplants, so the clinically
#' useful question is not whether it matches but whether the mismatch is
#' permissive. The T-cell-epitope (TCE) algorithm sorts DPB1 alleles into
#' immunogenicity groups -- 1 the most immunogenic, 3 the least -- and
#' classifies a mismatch by comparing groups rather than alleles.
#'
#' @details
#' ## How a pair is classified
#'
#' Each side is reduced to its most immunogenic group, the lower of its two
#' alleles' group numbers. Then:
#'
#' * equal groups -- **permissive**;
#' * the donor in a lower-numbered (more immunogenic) group than the recipient
#'   -- **non-permissive HvG**, because the recipient can respond to material
#'   the graft carries;
#' * the recipient in a lower-numbered group than the donor -- **non-permissive
#'   GvH**, the mirror image.
#'
#' A pair carrying the same DPB1 alleles on both sides is reported as
#' `"matched"` rather than permissive: there is no mismatch to be permissive
#' about, and collapsing the two loses that distinction.
#'
#' ## Which version this is
#'
#' Version 2.0 of the algorithm. Versions 2.1 and 3.0 use the same group
#' assignments but refine directionality using immunopeptidome divergence and
#' the group 3 core / non-core split; that refinement is not publicly
#' specified in reproducible form, so it is not implemented. The `core`
#' annotation is returned alongside the group so it can be applied by hand,
#' and the IPD-IMGT/HLA release the table came from is on the result's
#' `imgt_version` attribute. For a classification that tracks version 3.0,
#' use the IPD-IMGT/HLA tool directly.
#'
#' ## What is not assigned
#'
#' Null alleles (an `N` suffix) express no protein and have no group. Because
#' the suffix sits on the full allele name, it is read before any truncation:
#' `DPB1*04:01:01:24N` is not given the group of `DPB1*04:01`. Alleles newer
#' than the bundled table, and non-DPB1 names, are `NA` as well.
#'
#' @param x A character vector of DPB1 allele names, an `hla_genotype` object,
#'   or an `hla_pairs` object.
#' @param at_resolution Truncate allele names to this many fields before
#'   comparing them, or `NULL` to compare as typed. Group lookup is always at
#'   two fields, since that is the grain the assignment is defined on.
#' @param verbose Emit messages about alleles with no assignment.
#' @param ... Passed between methods.
#'
#' @return For the character method, a data.frame of `allele`, `tce_group` and
#'   `core`. For a genotype, one row per sample with `sample_id`, `allele_1`,
#'   `allele_2`, `group_1`, `group_2`, `core_1`, `core_2` and `tce_group` (the
#'   more immunogenic of the two). For a pairs object, one row per pair with
#'   `pair_id`, `recipient_id`, `donor_id`, `rec_group`, `don_group`,
#'   `mismatch` and `classification`. All carry the IPD release on the
#'   `imgt_version` attribute.
#'
#' @references
#' Zino E, Frumento G, Marktel S, et al. (2004). A T-cell epitope encoded by a
#' subset of HLA-DPB1 alleles determines nonpermissive mismatches for
#' hematologic stem cell transplantation. *Blood* 103:1417-1424.
#'
#' Fleischhauer K, Shaw BE, Gooley T, et al. (2012). Effect of T-cell-epitope
#' matching at HLA-DPB1 in recipients of unrelated-donor haemopoietic-cell
#' transplantation: a retrospective study. *Lancet Oncology* 13:366-374.
#'
#' Crivello P, Zito L, Sizzano F, et al. (2015). The impact of amino acid
#' variability on alloreactivity defines a functional distance predictive of
#' permissive HLA-DPB1 mismatches in hematopoietic stem cell transplantation.
#' *Biology of Blood and Marrow Transplantation* 21:233-241.
#'
#' @source Group assignments from IPD-IMGT/HLA, `tce/dpb_tce.csv`
#'   (\url{https://github.com/ANHIG/IMGTHLA/tree/Latest/tce}).
#'
#' @seealso [matchGrade()] for the allele and antigen match grades,
#'   [deepMatchR_dpb1_tce] for the bundled table.
#'
#' @examples
#' # Groups for individual alleles.
#' dpb1TCE(c("DPB1*09:01", "DPB1*03:01", "DPB1*04:01"))
#'
#' # A null allele has no protein and so no group, even though its two-field
#' # truncation names an expressed one.
#' dpb1TCE("DPB1*04:01:01:24N", verbose = FALSE)
#'
#' # Per sample, reduced to the more immunogenic of the two alleles.
#' geno <- hlaGeno(data.frame(
#'   DPB1_1 = c("DPB1*04:01", "DPB1*03:01"),
#'   DPB1_2 = c("DPB1*04:02", "DPB1*04:01")
#' ))
#' dpb1TCE(geno)
#'
#' # And as a permissiveness call on a pair.
#' dpb1TCE(pairHLA(geno, recipient = "sample1", donor = "sample2",
#'                 verbose = FALSE))
#'
#' @export
dpb1TCE <- function(x, ...) {
  UseMethod("dpb1TCE")
}

#' @rdname dpb1TCE
#' @export
dpb1TCE.character <- function(x, verbose = TRUE, ...) {
  out <- .dpb1Groups(x)
  if (verbose) {
    .reportUnassigned(out)
  }
  attr(out, "null_allele") <- NULL
  rownames(out) <- NULL
  out
}

#' @rdname dpb1TCE
#' @export
dpb1TCE.hla_genotype <- function(x, at_resolution = NULL, verbose = TRUE,
                                 ...) {
  samples <- hlaSamples(x)
  if (!"DPB1" %in% hlaLoci(x)) {
    stop("This object has no DPB1 locus; TCE groups are defined for DPB1 ",
         "only. Loci present: ", paste(hlaLoci(x), collapse = ", "), ".",
         call. = FALSE)
  }
  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  calls <- calls[calls$locus == "DPB1", , drop = FALSE]
  usable <- calls$call_type %in% .DOSAGE_CALL_TYPES & !is.na(calls$allele)
  typed <- calls[usable, , drop = FALSE]
  typed$allele <- .truncateAllele(typed$allele, at_resolution)
  typed <- typed[order(typed$sample_id, typed$copy), , drop = FALSE]

  first <- second <- rep(NA_character_, length(samples))
  names(first) <- names(second) <- samples
  if (nrow(typed) > 0L) {
    by_sample <- split(typed$allele, typed$sample_id)
    for (s in names(by_sample)) {
      a <- by_sample[[s]]
      first[[s]] <- a[1L]
      if (length(a) >= 2L) second[[s]] <- a[2L]
    }
  }

  g1 <- .dpb1Groups(unname(first))
  g2 <- .dpb1Groups(unname(second))
  out <- data.frame(
    sample_id = samples,
    allele_1 = unname(first),
    allele_2 = unname(second),
    group_1 = g1$tce_group,
    group_2 = g2$tce_group,
    core_1 = g1$core,
    core_2 = g2$core,
    # The individual's group is the more immunogenic of the two, which is the
    # lower number. An allele with no assignment drops out of the minimum
    # rather than erasing it.
    tce_group = suppressWarnings(
      pmin(g1$tce_group, g2$tce_group, na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
  out$tce_group[is.na(g1$tce_group) & is.na(g2$tce_group)] <- NA_integer_
  if (verbose) {
    .reportUnassigned(rbind(g1, g2))
  }
  rownames(out) <- NULL
  attr(out, "imgt_version") <- attr(g1, "imgt_version")
  out
}

#' @rdname dpb1TCE
#' @export
dpb1TCE.hla_pairs <- function(x, at_resolution = NULL, verbose = TRUE, ...) {
  per_sample <- dpb1TCE(x$genotypes, at_resolution = at_resolution,
                        verbose = verbose)
  edges <- as.data.frame(x$pairs, stringsAsFactors = FALSE)
  r <- match(edges$recipient_id, per_sample$sample_id)
  d <- match(edges$donor_id, per_sample$sample_id)

  rec_g <- per_sample$tce_group[r]
  don_g <- per_sample$tce_group[d]

  # "Matched" is kept apart from "permissive": a pair with the same alleles on
  # both sides has no mismatch to classify, and reporting it as permissive
  # would put it in the same bucket as a genuine within-group mismatch.
  alleleSet <- function(i) {
    a <- c(per_sample$allele_1[i], per_sample$allele_2[i])
    sort(a[!is.na(a)])
  }
  mismatch <- vapply(seq_len(nrow(edges)), function(k) {
    a <- alleleSet(r[k])
    b <- alleleSet(d[k])
    !(length(a) > 0L && length(b) > 0L && identical(a, b))
  }, logical(1))

  classification <- rep(NA_character_, nrow(edges))
  known <- !is.na(rec_g) & !is.na(don_g)
  classification[known & !mismatch] <- "matched"
  cmp <- known & mismatch
  classification[cmp & rec_g == don_g] <- "permissive"
  classification[cmp & don_g < rec_g] <- "non-permissive HvG"
  classification[cmp & rec_g < don_g] <- "non-permissive GvH"

  out <- data.frame(
    pair_id = edges$pair_id,
    recipient_id = edges$recipient_id,
    donor_id = edges$donor_id,
    rec_group = rec_g,
    don_group = don_g,
    mismatch = mismatch,
    classification = classification,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  attr(out, "imgt_version") <- attr(per_sample, "imgt_version")
  out
}

#' Message about alleles the TCE table does not assign
#' @keywords internal
#' @noRd
.reportUnassigned <- function(g) {
  nulls <- attr(g, "null_allele")
  if (is.null(nulls)) {
    nulls <- rep(FALSE, nrow(g))
  }
  bad <- is.na(g$tce_group) & !is.na(g$allele) & !nulls
  if (any(bad)) {
    al <- unique(g$allele[bad])
    message(length(al), " allele(s) have no TCE assignment in the bundled ",
            "table (IPD-IMGT/HLA ", attr(g, "imgt_version"), ") and are NA: ",
            paste(utils::head(al, 5L), collapse = ", "),
            if (length(al) > 5L) ", ..." else "")
  }
  if (any(nulls)) {
    message(sum(nulls), " null allele(s) express no protein and have no TCE ",
            "group.")
  }
  invisible(NULL)
}

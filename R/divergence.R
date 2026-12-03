# ---------------------------------------------------------------------------
# HLA evolutionary divergence.
#
# HED is the Grantham distance between the two alleles a person carries at a
# locus, averaged over the antigen-binding domain. It is a per-individual
# measure of how different that person's two molecules are, and it reads as a
# proxy for the breadth of the peptide repertoire they can present: a
# heterozygote carrying two distant alleles presents a wider set of peptides
# than one carrying two near-identical ones, and a homozygote is the floor at
# zero.
#
# Two decisions are worth stating because they are where this could quietly go
# wrong.
#
# The Grantham matrix is the published table (Grantham 1974, Table 2), not a
# recomputation from his formula. Recomputing from the amino-acid composition,
# polarity and volume values in his Table 1 reproduces the table to within one
# unit for most pairs but not all, so a recomputed matrix would not be the
# matrix the HED literature -- or hlabud, or any other implementation -- is
# using. The table is stored as its strict lower triangle and expanded on
# first use; `.granthamMatrix()` refuses to build a matrix whose rows are the
# wrong length, so a bad edit fails loudly rather than silently shifting.
#
# A locus with one resolved allele and one unreported slot returns NA, not 0.
# Assuming homozygosity here is not a neutral default the way it is in a
# dosage matrix: it reports the minimum of the whole scale, so an incompletely
# typed sample would look like the most conserved one in the cohort. The
# `status` column says which samples those are.
# ---------------------------------------------------------------------------

#' Amino acids in the order the stored Grantham triangle uses
#' @keywords internal
#' @noRd
.GRANTHAM_AA <- c("A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
                  "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")

#' Grantham's distance matrix as its strict lower triangle
#'
#' @description
#' Row `i` of this vector holds the distances from `.GRANTHAM_AA[i + 1]` to
#' each of the amino acids before it, so row lengths run 1, 2, 3, ... The
#' values are Grantham (1974) Table 2 as published: symmetric, zero on the
#' diagonal, minimum 5 (Leu/Ile), maximum 215 (Cys/Trp).
#'
#' @references
#' Grantham R (1974). Amino acid difference formula to help explain protein
#' evolution. *Science* 185:862-864. \doi{10.1126/science.185.4154.862}
#'
#' @keywords internal
#' @noRd
.GRANTHAM_LOWER <- c(
  "112",                                                            # R
  "111 86",                                                         # N
  "126 96 23",                                                      # D
  "195 180 139 154",                                                # C
  "91 43 46 61 154",                                                # Q
  "107 54 42 45 170 29",                                            # E
  "60 125 80 94 159 87 98",                                         # G
  "86 29 68 81 174 24 40 98",                                       # H
  "94 97 149 168 198 109 134 135 94",                               # I
  "96 102 153 172 198 113 138 138 99 5",                            # L
  "106 26 94 101 202 53 56 127 32 102 107",                         # K
  "84 91 142 160 196 101 126 127 87 10 15 95",                      # M
  "113 97 158 177 205 116 140 153 100 21 22 102 28",                # F
  "27 103 91 108 169 76 93 42 77 95 98 103 87 114",                 # P
  "99 110 46 65 112 68 80 56 89 142 145 121 135 155 74",            # S
  "58 71 65 85 149 42 65 59 47 89 92 78 81 103 38 58",              # T
  "148 101 174 181 215 130 152 184 115 61 61 110 67 40 147 177 128",# W
  "112 77 143 160 194 99 122 147 83 33 36 85 36 22 110 144 92 37",  # Y
  "64 96 133 152 192 96 121 109 84 29 32 97 21 50 68 124 69 88 55"  # V
)

.granthamEnv <- new.env(parent = emptyenv())

#' The Grantham matrix, expanded and cached
#'
#' @return A 20 by 20 integer matrix with one-letter amino acid dimnames.
#' @keywords internal
#' @noRd
.granthamMatrix <- function() {
  if (!is.null(.granthamEnv$mat)) {
    return(.granthamEnv$mat)
  }
  n <- length(.GRANTHAM_AA)
  if (length(.GRANTHAM_LOWER) != n - 1L) {
    stop("The stored Grantham triangle has ", length(.GRANTHAM_LOWER),
         " rows but ", n - 1L, " are needed. Please report this.",
         call. = FALSE)
  }
  mat <- matrix(0L, nrow = n, ncol = n,
                dimnames = list(.GRANTHAM_AA, .GRANTHAM_AA))
  for (i in seq_len(n)[-1L]) {
    v <- as.integer(strsplit(.GRANTHAM_LOWER[i - 1L], " ", fixed = TRUE)[[1L]])
    if (length(v) != i - 1L || anyNA(v)) {
      stop("Row ", i - 1L, " of the stored Grantham triangle has ",
           length(v), " value(s) but ", i - 1L,
           " are needed. Please report this.", call. = FALSE)
    }
    mat[i, seq_len(i - 1L)] <- v
    mat[seq_len(i - 1L), i] <- v
  }
  .granthamEnv$mat <- mat
  mat
}

#' Divergence between two residue vectors
#'
#' @param r1,r2 Equal-length character vectors of one-letter residues, with
#'   `NA` for uncovered positions and `"-"` for deletions.
#' @param metric `"grantham"` or `"hamming"`.
#' @param mat The Grantham matrix.
#' @return A list with `divergence` and `n_compared`.
#' @keywords internal
#' @noRd
.residueDivergence <- function(r1, r2, metric, mat) {
  aa <- rownames(mat)
  # A position counts only when both alleles put a real amino acid there.
  # "-" is a deletion relative to the reference, not a residue, and Grantham
  # has no distance for it; NA means the entry does not cover the position.
  ok <- !is.na(r1) & !is.na(r2) & r1 %in% aa & r2 %in% aa
  n <- sum(ok)
  if (n == 0L) {
    return(list(divergence = NA_real_, n_compared = 0L))
  }
  if (identical(metric, "hamming")) {
    return(list(divergence = mean(r1[ok] != r2[ok]), n_compared = n))
  }
  d <- mat[cbind(match(r1[ok], aa), match(r2[ok], aa))]
  list(divergence = sum(as.numeric(d)) / n, n_compared = n)
}

#' Class of a locus
#' @keywords internal
#' @noRd
.locusClass <- function(locus) {
  ifelse(locus %in% c("A", "B", "C", "E", "F", "G"), "I", "II")
}

#' HLA evolutionary divergence
#'
#' @description
#' The Grantham distance between the two alleles a person carries at a locus,
#' averaged over the positions compared -- HLA evolutionary divergence (HED).
#' A homozygote scores 0; the further apart the two molecules are in the
#' peptide-binding domain, the higher the score. HED has become a biomarker in
#' its own right, in transplant outcome and in checkpoint-inhibitor response,
#' and it is reported per locus and as a class-wide mean.
#'
#' @details
#' ## What is averaged
#'
#' Positions come from the same derived IMGT numbering [alleleResidues()]
#' uses, so `domain = "abd"` restricts to the antigen-binding domain -- the
#' region HED is defined over. A position counts only when both alleles put a
#' real amino acid there: positions one entry does not cover (`NA`, common for
#' the many IMGT entries that are exon 2 translations alone) and deletions
#' relative to the reference (`"-"`) are dropped, and `n_compared` reports how
#' many positions actually went into the average. Comparing two samples whose
#' `n_compared` differ widely is comparing two different averages, which is
#' why the column is returned rather than hidden.
#'
#' ## Why an incompletely typed locus is NA
#'
#' A locus with one resolved allele and one unreported slot returns `NA` with
#' `status = "incomplete"`, not 0. Treating the missing slot as a copy of the
#' reported one would put that sample at the bottom of the scale -- the most
#' conserved individual in the cohort -- purely because of a gap in its
#' typing. The four `status` values are `"heterozygous"`, `"homozygous"`,
#' `"incomplete"` (fewer than two resolved alleles) and `"absent"` (a DRB3/4/5
#' gene typed and genuinely not present, which has no protein to compare).
#'
#' @param x An `hla_genotype` object, an `hla_pairs` object, or a character
#'   vector of exactly two allele names.
#' @param loci Loci to score, or `NULL` for every locus on the object that can
#'   be numbered.
#' @param positions Integer positions to average over, or `NULL` to use
#'   `domain`.
#' @param domain `"abd"` (default) for the antigen-binding domain, `"all"` for
#'   every position in the reference allele.
#' @param metric `"grantham"` (default) for the mean Grantham distance, or
#'   `"hamming"` for the proportion of compared positions that differ.
#' @param at_resolution Truncate allele names to this many fields before
#'   looking up sequences, or `NULL` to use them as typed.
#' @param aggregate `"none"` (default) for one row per sample and locus,
#'   `"class"` for the mean over class I and class II loci separately, or
#'   `"mean"` for one mean per sample over all scored loci.
#' @param locus For the character method, the locus to interpret the two
#'   alleles in; inferred from the names when `NULL`.
#' @param verbose Emit progress messages.
#' @param ... Passed between methods.
#'
#' @return For the character method, a single number. Otherwise a data.frame:
#'   with `aggregate = "none"`, columns `sample_id`, `locus`, `allele_1`,
#'   `allele_2`, `status`, `n_compared` and `divergence`; with
#'   `aggregate = "class"`, columns `sample_id`, `class`, `n_loci` and
#'   `divergence`; with `aggregate = "mean"`, columns `sample_id`, `n_loci`
#'   and `divergence`.
#'
#' @references
#' Grantham R (1974). Amino acid difference formula to help explain protein
#' evolution. *Science* 185:862-864.
#'
#' Pierini F, Lenz TL (2018). Divergent allele advantage at human MHC genes:
#' signatures of past and ongoing selection. *Molecular Biology and Evolution*
#' 35:2145-2158.
#'
#' @seealso [alleleResidues()] for the residues this averages over,
#'   [positionVariability()] for variability across a cohort rather than
#'   within an individual.
#'
#' @examples
#' \donttest{
#' # Requires the IMGT/HLA protein set (downloaded and cached by immReferent).
#' # Two alleles directly.
#' hlaDivergence(c("B*07:02", "B*44:02"))
#'
#' # A homozygote is the floor.
#' hlaDivergence(c("B*07:02", "B*07:02"))
#'
#' # Per locus across a cohort.
#' geno <- hlaGeno(data.frame(
#'   A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*02:01", "A*02:01"),
#'   B_1 = c("B*07:02", "B*08:01"), B_2 = c("B*44:02", "B*08:01")
#' ))
#' hlaDivergence(geno, verbose = FALSE)
#' hlaDivergence(geno, aggregate = "class", verbose = FALSE)
#' }
#'
#' @export
hlaDivergence <- function(x, ...) {
  UseMethod("hlaDivergence")
}

#' @rdname hlaDivergence
#' @export
hlaDivergence.character <- function(x,
                                    positions = NULL,
                                    domain = c("abd", "all"),
                                    metric = c("grantham", "hamming"),
                                    locus = NULL,
                                    verbose = TRUE,
                                    ...) {
  domain <- match.arg(domain)
  metric <- match.arg(metric)
  if (length(x) != 2L) {
    stop("The character method takes exactly two allele names; got ",
         length(x), ". For a cohort, pass an hla_genotype object.",
         call. = FALSE)
  }
  res <- alleleResidues(x, positions = positions, domain = domain,
                        locus = locus, verbose = verbose)
  out <- .residueDivergence(res[1L, ], res[2L, ], metric, .granthamMatrix())
  out$divergence
}

#' @rdname hlaDivergence
#' @export
hlaDivergence.hla_genotype <- function(x,
                                       loci = NULL,
                                       positions = NULL,
                                       domain = c("abd", "all"),
                                       metric = c("grantham", "hamming"),
                                       at_resolution = NULL,
                                       aggregate = c("none", "class", "mean"),
                                       verbose = TRUE,
                                       ...) {
  domain <- match.arg(domain)
  metric <- match.arg(metric)
  aggregate <- match.arg(aggregate)

  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  samples <- hlaSamples(x)
  if (length(samples) == 0L || nrow(calls) == 0L) {
    return(.aggregateDivergence(.emptyDivergence(), aggregate))
  }

  loci <- .dosageLoci(x, loci, verbose)
  if (length(loci) == 0L) {
    return(.aggregateDivergence(.emptyDivergence(), aggregate))
  }

  blocks <- lapply(loci, function(L) {
    .divergenceOneLocus(calls[calls$locus == L, , drop = FALSE], L, samples,
                        positions = positions, domain = domain,
                        metric = metric, at_resolution = at_resolution,
                        verbose = verbose)
  })
  out <- do.call(rbind, blocks)
  out <- out[order(match(out$locus, loci), match(out$sample_id, samples)), ,
             drop = FALSE]
  rownames(out) <- NULL

  if (verbose) {
    scored <- sum(!is.na(out$divergence))
    message("Scored ", scored, " of ", nrow(out), " sample-locus pair(s); ",
            sum(out$status == "incomplete"),
            " incompletely typed and left NA.")
  }
  .aggregateDivergence(out, aggregate)
}

#' @rdname hlaDivergence
#' @export
hlaDivergence.hla_pairs <- function(x, ...) {
  hlaDivergence(x$genotypes, ...)
}

#' Divergence for one locus across the cohort
#'
#' @inheritParams hlaDivergence
#' @param calls_L The calls table restricted to this locus.
#' @param locus Locus name.
#' @param samples The object's full sample vector, in order.
#' @return A data.frame, one row per sample.
#' @keywords internal
#' @noRd
.divergenceOneLocus <- function(calls_L, locus, samples, positions, domain,
                                metric, at_resolution, verbose) {
  usable <- calls_L$call_type %in% .DOSAGE_CALL_TYPES & !is.na(calls_L$allele)
  typed <- calls_L[usable, , drop = FALSE]
  typed$allele <- .truncateAllele(typed$allele, at_resolution)
  typed <- typed[order(typed$sample_id, typed$copy), , drop = FALSE]

  first <- rep(NA_character_, length(samples))
  second <- rep(NA_character_, length(samples))
  names(first) <- names(second) <- samples
  if (nrow(typed) > 0L) {
    by_sample <- split(typed$allele, typed$sample_id)
    for (s in names(by_sample)) {
      a <- by_sample[[s]]
      first[[s]] <- a[1L]
      if (length(a) >= 2L) second[[s]] <- a[2L]
    }
  }
  absent <- samples %in% calls_L$sample_id[calls_L$call_type == "absent"]

  status <- ifelse(!is.na(first) & !is.na(second),
                   ifelse(first == second, "homozygous", "heterozygous"),
                   ifelse(absent & is.na(first), "absent", "incomplete"))

  div <- rep(NA_real_, length(samples))
  n_cmp <- rep(0L, length(samples))

  het <- which(status == "heterozygous")
  if (length(het) > 0L) {
    pairs_needed <- unique(c(first[het], second[het]))
    res <- alleleResidues(pairs_needed, positions = positions,
                          domain = domain, locus = locus, verbose = verbose)
    for (i in het) {
      d <- .residueDivergence(res[match(first[i], rownames(res)), ],
                              res[match(second[i], rownames(res)), ],
                              metric, .granthamMatrix())
      div[i] <- d$divergence
      n_cmp[i] <- d$n_compared
    }
  }
  hom <- which(status == "homozygous")
  if (length(hom) > 0L) {
    # A homozygote is 0 by definition, but n_compared should still report how
    # much of the domain the entry covers, so the column means the same thing
    # for every row.
    res <- alleleResidues(unique(first[hom]), positions = positions,
                          domain = domain, locus = locus, verbose = FALSE)
    cov <- vapply(rownames(res), function(a) {
      sum(res[a, ] %in% rownames(.granthamMatrix()))
    }, integer(1))
    div[hom] <- 0
    n_cmp[hom] <- unname(cov[match(first[hom], names(cov))])
  }

  data.frame(
    sample_id = samples,
    locus = locus,
    allele_1 = unname(first),
    allele_2 = unname(second),
    status = status,
    n_compared = n_cmp,
    divergence = div,
    stringsAsFactors = FALSE
  )
}

#' An empty per-locus divergence table with the right columns
#' @keywords internal
#' @noRd
.emptyDivergence <- function() {
  data.frame(
    sample_id = character(0), locus = character(0),
    allele_1 = character(0), allele_2 = character(0),
    status = character(0), n_compared = integer(0),
    divergence = numeric(0), stringsAsFactors = FALSE
  )
}

#' Collapse a per-locus divergence table
#'
#' @param out A per-locus table from [.divergenceOneLocus()].
#' @param aggregate `"none"`, `"class"` or `"mean"`.
#' @return A data.frame.
#' @keywords internal
#' @noRd
.aggregateDivergence <- function(out, aggregate) {
  if (identical(aggregate, "none")) {
    return(out)
  }
  scored <- out[!is.na(out$divergence), , drop = FALSE]
  if (identical(aggregate, "class")) {
    if (nrow(scored) == 0L) {
      return(data.frame(sample_id = character(0), class = character(0),
                        n_loci = integer(0), divergence = numeric(0),
                        stringsAsFactors = FALSE))
    }
    scored$class <- .locusClass(scored$locus)
    key <- paste(scored$sample_id, scored$class, sep = "\r")
    agg <- tapply(scored$divergence, key, mean)
    parts <- do.call(rbind, strsplit(names(agg), "\r", fixed = TRUE))
    res <- data.frame(
      sample_id = parts[, 1L], class = parts[, 2L],
      n_loci = as.integer(tapply(scored$divergence, key, length)),
      divergence = as.numeric(agg), stringsAsFactors = FALSE
    )
    return(res[order(res$sample_id, res$class), , drop = FALSE])
  }
  if (nrow(scored) == 0L) {
    return(data.frame(sample_id = character(0), n_loci = integer(0),
                      divergence = numeric(0), stringsAsFactors = FALSE))
  }
  agg <- tapply(scored$divergence, scored$sample_id, mean)
  res <- data.frame(
    sample_id = names(agg),
    n_loci = as.integer(tapply(scored$divergence, scored$sample_id, length)),
    divergence = as.numeric(agg), stringsAsFactors = FALSE
  )
  rownames(res) <- NULL
  res[order(res$sample_id), , drop = FALSE]
}

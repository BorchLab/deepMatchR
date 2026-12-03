# ---------------------------------------------------------------------------
# Residue dosage and position variability.
#
# Both verbs sit on alleleResidues(), which puts every allele of a locus into
# IMGT mature-protein coordinates. Everything here is bookkeeping on top of
# that: counting copies per residue for dosage, and summarising the residue
# distribution per position for variability.
#
# The one design decision worth stating up front: dosage counts TYPED copies.
# A locus where one copy resolved to an allele and the other is untyped has a
# denominator of 1, not 2, and the returned "n_typed" attribute says so. The
# alternative -- quietly assuming homozygosity, which is what the wide format
# invites -- turns an unreported second allele into a confident second copy of
# the first. That assumption is available, but you have to ask for it.
# ---------------------------------------------------------------------------

#' Call types whose allele has a sequence to read residues from
#'
#' An `ambiguity_list` or `nmdp_code` call names several alleles and the object
#' does not say which, so it has no single residue at a position and is treated
#' as untyped here.
#'
#' @keywords internal
#' @noRd
.DOSAGE_CALL_TYPES <- c("allele", "g_group", "p_group")

#' Residue Dosage Matrix for a Genotype Object
#'
#' @description
#' Encodes HLA typings as the number of copies carrying each amino acid at each
#' IMGT position -- the numeric representation that per-position association
#' testing, fine mapping, PCA of allele space and clustering all want, and the
#' one an allele name cannot provide.
#'
#' Features are named `<locus>_<position>_<residue>`, e.g. `DRB1_86_G`, in
#' mature-protein numbering. See [alleleResidues()] for how that numbering is
#' derived.
#'
#' @param x An `hla_genotype` or `hla_pairs` object.
#' @param loci Loci to encode. `NULL` uses every locus on the object that can
#'   be numbered; loci that cannot are dropped with a message.
#' @param positions Integer vector of mature-protein positions, applied to
#'   every locus. `NULL` uses `domain`.
#' @param domain Which positions to use when `positions` is `NULL`. `"abd"`
#'   (the default) is the antigen-binding domain; `"all"` is every position
#'   the locus reference allele has. See [alleleResidues()].
#' @param encoding `"dosage"` gives the number of typed copies carrying the
#'   residue; `"onehot"` gives 1 if any typed copy carries it.
#' @param copies `"typed"` counts only the copies that resolved to an allele,
#'   so a locus with one resolved call has a denominator of 1. `"two"` assumes
#'   a single resolved call is a homozygote and doubles it, which is how most
#'   labs report homozygotes but is an assumption the object cannot verify.
#' @param at_resolution Optional field depth (1-4) to truncate alleles to
#'   before looking up sequences. Useful for making cohorts typed at different
#'   depths comparable; `NULL` (the default) uses each call as typed.
#' @param drop_invariant Drop features that take the same value in every
#'   sample. On by default, since an invariant column carries no information
#'   and the full antigen-binding domain produces thousands of them.
#' @param verbose Logical; report dropped loci, unplaced alleles and the
#'   feature count.
#' @param ... Unused.
#'
#' @return A numeric matrix, samples by features. Two attributes carry what the
#'   matrix cannot:
#'
#'   * `features` -- a data.frame with the `locus`, `position` and `residue`
#'     behind each column, so a position-level test can group columns without
#'     parsing their names.
#'   * `n_typed` -- an integer matrix, samples by loci, of how many copies were
#'     counted. The dosage denominator.
#'
#'   `NA` marks a value the typing does not determine: a locus with no resolved
#'   call, or a position the allele's IMGT entry does not cover. A locus typed
#'   as genuinely absent (`DRB3`/`DRB4`/`DRB5`) is 0 rather than `NA`, because
#'   the gene really carries no residues.
#'
#' @details
#' A dosage of 0 and an `NA` mean different things and are kept apart. 0 is
#' "this sample's typed copies do not carry this residue"; `NA` is "the typing
#' does not say". A position is `NA` for a sample whenever any of its typed
#' copies has no residue there, which happens for the many IMGT entries that
#' are translations of exon 2 alone.
#'
#' For a residue-level `SummarizedExperiment`, transpose: features belong in
#' rows in Bioconductor's orientation, and `attr(d, "features")` is the
#' `rowData`. [asSummarizedExperiment()] builds the locus-slot container
#' instead, which is a different row space.
#'
#' @seealso [alleleResidues()] for the residues themselves,
#'   [positionVariability()] for which positions are worth encoding.
#'
#' @examples
#' \donttest{
#' # Requires the IMGT/HLA protein set (downloaded and cached by immReferent).
#' geno <- hlaGeno(data.frame(
#'   DRB1_1 = c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"),
#'   DRB1_2 = c("DRB1*01:01", "DRB1*15:01", "DRB1*15:01")
#' ))
#' d <- hlaDosage(geno, positions = c(11, 13, 71, 86))
#' d
#'
#' # The features behind the columns, and the dosage denominator.
#' head(attr(d, "features"))
#' attr(d, "n_typed")
#' }
#'
#' @export
hlaDosage <- function(x, ...) {
  UseMethod("hlaDosage")
}

#' @rdname hlaDosage
#' @export
hlaDosage.hla_genotype <- function(x,
                                   loci = NULL,
                                   positions = NULL,
                                   domain = c("abd", "all"),
                                   encoding = c("dosage", "onehot"),
                                   copies = c("typed", "two"),
                                   at_resolution = NULL,
                                   drop_invariant = TRUE,
                                   verbose = TRUE,
                                   ...) {
  domain <- match.arg(domain)
  encoding <- match.arg(encoding)
  copies <- match.arg(copies)

  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  samples <- hlaSamples(x)
  if (length(samples) == 0L || nrow(calls) == 0L) {
    return(.emptyDosage())
  }

  loci <- .dosageLoci(x, loci, verbose)
  if (length(loci) == 0L) {
    return(.emptyDosage(samples))
  }

  blocks <- lapply(loci, function(L) {
    .dosageOneLocus(calls[calls$locus == L, , drop = FALSE], L, samples,
                    positions = positions, domain = domain, copies = copies,
                    at_resolution = at_resolution, verbose = verbose)
  })
  names(blocks) <- loci

  mat <- do.call(cbind, lapply(blocks, `[[`, "mat"))
  features <- do.call(rbind, lapply(blocks, `[[`, "features"))
  n_typed <- do.call(cbind, lapply(blocks, `[[`, "n_typed"))
  colnames(n_typed) <- loci
  rownames(n_typed) <- samples

  if (identical(encoding, "onehot")) {
    mat[] <- ifelse(is.na(mat), NA_real_, as.numeric(mat > 0))
  }

  if (isTRUE(drop_invariant) && ncol(mat) > 0L) {
    keep <- apply(mat, 2L, function(v) {
      u <- unique(v)
      length(u) > 1L
    })
    mat <- mat[, keep, drop = FALSE]
    features <- features[keep, , drop = FALSE]
  }

  if (verbose) {
    message("Encoded ", ncol(mat), " feature(s) over ",
            length(unique(features$position)), " position(s) and ",
            length(loci), " locus/loci.")
  }

  rownames(features) <- NULL
  attr(mat, "features") <- features
  attr(mat, "n_typed") <- n_typed
  mat
}

#' @rdname hlaDosage
#' @export
hlaDosage.hla_pairs <- function(x, ...) {
  hlaDosage(x$genotypes, ...)
}

#' An empty dosage result with the right shape and attributes
#' @keywords internal
#' @noRd
.emptyDosage <- function(samples = character(0)) {
  mat <- matrix(numeric(0), nrow = length(samples), ncol = 0L,
                dimnames = list(samples, NULL))
  attr(mat, "features") <- data.frame(
    locus = character(0), position = integer(0), residue = character(0),
    stringsAsFactors = FALSE
  )
  attr(mat, "n_typed") <- matrix(integer(0), nrow = length(samples), ncol = 0L,
                                 dimnames = list(samples, NULL))
  mat
}

#' Loci to encode, filtered to the ones that can be numbered
#' @keywords internal
#' @noRd
.dosageLoci <- function(x, loci, verbose) {
  present <- hlaLoci(x)
  if (is.null(loci)) {
    loci <- present
  } else {
    loci <- as.character(loci)
    unknown <- setdiff(loci, present)
    if (length(unknown) > 0L) {
      stop("Locus/loci not on this object: ", paste(unknown, collapse = ", "),
           ". Available: ", paste(present, collapse = ", "), ".", call. = FALSE)
    }
  }
  ok <- loci %in% .numberableLoci()
  if (verbose && any(!ok)) {
    message("No IMGT reference allele is defined for ",
            paste(loci[!ok], collapse = ", "),
            ", so these loci are not encoded.")
  }
  loci[ok]
}

#' Dosage block for one locus
#'
#' @param calls_L The calls table restricted to this locus.
#' @param locus Locus name.
#' @param samples The object's full sample vector, in order.
#' @inheritParams hlaDosage
#' @return A list with `mat` (samples by features), `features` and `n_typed`.
#' @keywords internal
#' @noRd
.dosageOneLocus <- function(calls_L, locus, samples, positions, domain,
                            copies, at_resolution, verbose) {
  ref <- .imgtReference(locus)
  pos <- .resolvePositions(positions, domain, ref)
  n_samp <- length(samples)
  n_pos <- length(pos)

  usable <- calls_L$call_type %in% .DOSAGE_CALL_TYPES & !is.na(calls_L$allele)
  typed <- calls_L[usable, , drop = FALSE]
  typed$allele <- .truncateAllele(typed$allele, at_resolution)

  # The homozygous assumption, when asked for: a locus with exactly one
  # resolved call gets that call twice.
  if (identical(copies, "two") && nrow(typed) > 0L) {
    counts <- table(typed$sample_id)
    singles <- names(counts)[counts == 1L]
    if (length(singles) > 0L) {
      typed <- rbind(typed, typed[typed$sample_id %in% singles, , drop = FALSE])
    }
  }

  n_typed <- as.integer(table(factor(typed$sample_id, levels = samples)))

  # A locus typed and found genuinely absent is zero residues, not unknown.
  absent <- samples %in% calls_L$sample_id[calls_L$call_type == "absent"]

  uniq <- unique(typed$allele)
  res <- if (length(uniq) > 0L) {
    alleleResidues(uniq, positions = pos, locus = locus, verbose = verbose)
  } else {
    matrix(character(0), nrow = 0L, ncol = n_pos,
           dimnames = list(NULL, as.character(pos)))
  }

  # Feature universe: every residue seen at every requested position.
  feat_pos <- integer(0)
  feat_res <- character(0)
  for (j in seq_len(n_pos)) {
    r <- sort(unique(res[, j][!is.na(res[, j])]))
    if (length(r) > 0L) {
      feat_pos <- c(feat_pos, rep(pos[j], length(r)))
      feat_res <- c(feat_res, r)
    }
  }
  features <- data.frame(
    locus = rep(locus, length(feat_pos)),
    position = feat_pos,
    residue = feat_res,
    stringsAsFactors = FALSE
  )
  mat <- matrix(0, nrow = n_samp, ncol = nrow(features),
                dimnames = list(samples, .dosageFeatureNames(features)))

  if (nrow(typed) > 0L && nrow(features) > 0L) {
    copy_samp <- match(typed$sample_id, samples)
    copy_res <- res[match(typed$allele, rownames(res)), , drop = FALSE]

    long_samp <- rep(copy_samp, times = n_pos)
    long_pos <- rep(seq_len(n_pos), each = nrow(copy_res))
    long_res <- as.vector(copy_res)
    ok <- !is.na(long_res)

    fkey <- paste(match(features$position, pos), features$residue, sep = "|")
    counted <- table(
      factor(long_samp[ok], levels = seq_len(n_samp)),
      factor(paste(long_pos[ok], long_res[ok], sep = "|"), levels = fkey)
    )
    mat[] <- as.numeric(counted)

    # A position one of a sample's copies does not cover is unknown for that
    # sample, at every residue -- not zero everywhere.
    if (any(!ok)) {
      gap <- matrix(FALSE, nrow = n_samp, ncol = n_pos)
      gap[cbind(long_samp[!ok], long_pos[!ok])] <- TRUE
      mat[gap[, match(features$position, pos), drop = FALSE]] <- NA_real_
    }
  }

  # Samples with nothing resolved at this locus.
  blank <- n_typed == 0L
  if (any(blank & !absent) && nrow(features) > 0L) {
    mat[blank & !absent, ] <- NA_real_
  }

  list(mat = mat, features = features, n_typed = matrix(n_typed, ncol = 1L))
}

#' Column names for dosage features
#'
#' A deletion relative to the reference allele is a real observation, but `-`
#' makes an awkward column name, so it is written `del`.
#'
#' @keywords internal
#' @noRd
.dosageFeatureNames <- function(features) {
  res <- ifelse(features$residue == "-", "del", features$residue)
  paste(features$locus, features$position, res, sep = "_")
}

# ---------------------------------------------------------------------------
# Position variability
# ---------------------------------------------------------------------------

#' Amino Acid Variability per IMGT Position
#'
#' @description
#' Summarises how variable each IMGT position is across a set of alleles:
#' Shannon entropy, the Wu-Kabat variability coefficient, and the number of
#' distinct residues observed. Use it to find the positions worth testing or
#' encoding, and to restrict [hlaDosage()] to them.
#'
#' @param x A character vector of allele names, an `hla_genotype`, or an
#'   `hla_pairs` object.
#' @param loci Loci to summarise. `NULL` uses every locus present that can be
#'   numbered.
#' @param positions Integer vector of mature-protein positions. `NULL` uses
#'   `domain`.
#' @param domain Which positions to use when `positions` is `NULL`; see
#'   [alleleResidues()].
#' @param weight How to weight alleles. `"copies"` counts every typed copy in
#'   the cohort, so variability reflects the population actually sampled;
#'   `"alleles"` counts each distinct allele once, so it describes the locus
#'   rather than the cohort. A character vector of alleles is always
#'   `"alleles"`.
#' @param at_resolution Optional field depth (1-4) to truncate alleles to
#'   before looking up sequences.
#' @param verbose Logical; report dropped loci and unplaced alleles.
#' @param ... Unused.
#'
#' @return A data.frame, one row per locus and position:
#'
#'   \describe{
#'     \item{`locus`, `position`}{The position, in mature-protein numbering.}
#'     \item{`n`}{Sequences counted at this position.}
#'     \item{`n_residues`}{Distinct residues observed.}
#'     \item{`entropy`}{Shannon entropy in bits.}
#'     \item{`entropy_norm`}{Entropy as a fraction of `log2(n_residues)`, so
#'       0 is a single residue and 1 is a flat distribution over those
#'       observed. `NA` when only one residue occurs.}
#'     \item{`wu_kabat`}{The Wu-Kabat variability coefficient, `n * k / f`,
#'       where `k` is the number of distinct residues and `f` the count of the
#'       most common. 1 at an invariant position.}
#'     \item{`consensus`, `consensus_freq`}{The most common residue and its
#'       frequency.}
#'   }
#'
#'   Rows are ordered by locus, then position. Positions no allele covers are
#'   dropped.
#'
#' @details
#' Entropy and Wu-Kabat answer different questions and are both reported
#' because they disagree usefully. Entropy is driven by how evenly the
#' residues are spread, so a position with two common residues scores high.
#' Wu-Kabat is driven by how many distinct residues appear relative to the
#' most common one, so a position with one dominant residue and many rare ones
#' scores high. A position that both rank highly is variable by any reading.
#'
#' With `weight = "copies"` the counts are cohort allele counts, so entropy is
#' the entropy of the sampled population; with `weight = "alleles"` every
#' distinct allele counts once, which describes the locus and is comparable
#' across cohorts.
#'
#' @seealso [hlaDosage()], [alleleResidues()].
#'
#' @examples
#' \donttest{
#' # Requires the IMGT/HLA protein set (downloaded and cached by immReferent).
#' v <- positionVariability(
#'   c("DRB1*01:01", "DRB1*03:01", "DRB1*04:01", "DRB1*07:01",
#'     "DRB1*11:01", "DRB1*13:01", "DRB1*15:01"),
#'   positions = c(9, 11, 13, 26, 28, 30, 57, 71, 74, 86)
#' )
#' v[order(-v$entropy), ]
#' }
#'
#' @export
positionVariability <- function(x, ...) {
  UseMethod("positionVariability")
}

#' @rdname positionVariability
#' @export
positionVariability.character <- function(x,
                                          loci = NULL,
                                          positions = NULL,
                                          domain = c("abd", "all"),
                                          at_resolution = NULL,
                                          verbose = TRUE,
                                          ...) {
  domain <- match.arg(domain)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0L) {
    return(.emptyVariability())
  }
  x <- .truncateAllele(x, at_resolution)
  by_locus <- split(x, .alleleLocus(x))
  if (!is.null(loci)) {
    by_locus <- by_locus[intersect(names(by_locus), as.character(loci))]
  }
  .variabilityFromGroups(by_locus, positions, domain, verbose)
}

#' @rdname positionVariability
#' @export
positionVariability.hla_genotype <- function(x,
                                             loci = NULL,
                                             positions = NULL,
                                             domain = c("abd", "all"),
                                             weight = c("copies", "alleles"),
                                             at_resolution = NULL,
                                             verbose = TRUE,
                                             ...) {
  domain <- match.arg(domain)
  weight <- match.arg(weight)

  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  keep <- calls$call_type %in% .DOSAGE_CALL_TYPES & !is.na(calls$allele)
  calls <- calls[keep, , drop = FALSE]
  if (nrow(calls) == 0L) {
    return(.emptyVariability())
  }
  if (!is.null(loci)) {
    calls <- calls[calls$locus %in% as.character(loci), , drop = FALSE]
  }
  alleles <- .truncateAllele(calls$allele, at_resolution)
  by_locus <- split(alleles, calls$locus)
  if (identical(weight, "alleles")) {
    by_locus <- lapply(by_locus, unique)
  }
  .variabilityFromGroups(by_locus, positions, domain, verbose)
}

#' @rdname positionVariability
#' @export
positionVariability.hla_pairs <- function(x, ...) {
  positionVariability(x$genotypes, ...)
}

#' Variability for a list of per-locus allele vectors
#'
#' @param by_locus Named list of allele vectors, names being loci. Repeated
#'   alleles are the weights.
#' @inheritParams positionVariability
#' @return A data.frame as [positionVariability()] documents.
#' @keywords internal
#' @noRd
.variabilityFromGroups <- function(by_locus, positions, domain, verbose) {
  by_locus <- by_locus[lengths(by_locus) > 0L]
  ok <- names(by_locus) %in% .numberableLoci()
  if (verbose && any(!ok)) {
    message("No IMGT reference allele is defined for ",
            paste(names(by_locus)[!ok], collapse = ", "),
            ", so these loci are not summarised.")
  }
  by_locus <- by_locus[ok]
  if (length(by_locus) == 0L) {
    return(.emptyVariability())
  }

  rows <- lapply(names(by_locus), function(L) {
    al <- by_locus[[L]]
    ref <- .imgtReference(L)
    pos <- .resolvePositions(positions, domain, ref)
    res <- alleleResidues(unique(al), positions = pos, locus = L,
                          verbose = verbose)
    # Re-expand to the weighted set, so a cohort's allele counts are the counts.
    res <- res[match(al, rownames(res)), , drop = FALSE]
    .variabilityOneLocus(res, L, pos)
  })
  out <- do.call(rbind, rows)
  out <- out[order(match(out$locus, names(by_locus)), out$position), ,
             drop = FALSE]
  rownames(out) <- NULL
  out
}

#' Variability statistics for one locus's residue matrix
#' @keywords internal
#' @noRd
.variabilityOneLocus <- function(res, locus, pos) {
  stats <- lapply(seq_along(pos), function(j) {
    v <- res[, j]
    v <- v[!is.na(v)]
    n <- length(v)
    if (n == 0L) {
      return(NULL)
    }
    tab <- sort(table(v), decreasing = TRUE)
    p <- as.numeric(tab) / n
    k <- length(tab)
    data.frame(
      locus = locus,
      position = pos[j],
      n = n,
      n_residues = k,
      entropy = -sum(p * log2(p)),
      entropy_norm = if (k > 1L) -sum(p * log2(p)) / log2(k) else NA_real_,
      wu_kabat = n * k / as.numeric(tab[1L]),
      consensus = names(tab)[1L],
      consensus_freq = as.numeric(tab[1L]) / n,
      stringsAsFactors = FALSE
    )
  })
  stats <- stats[!vapply(stats, is.null, logical(1))]
  if (length(stats) == 0L) {
    return(.emptyVariability())
  }
  do.call(rbind, stats)
}

#' An empty variability table with the documented columns
#' @keywords internal
#' @noRd
.emptyVariability <- function() {
  data.frame(
    locus = character(0), position = integer(0), n = integer(0),
    n_residues = integer(0), entropy = numeric(0), entropy_norm = numeric(0),
    wu_kabat = numeric(0), consensus = character(0),
    consensus_freq = numeric(0), stringsAsFactors = FALSE
  )
}

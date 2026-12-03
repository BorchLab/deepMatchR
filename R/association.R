# ---------------------------------------------------------------------------
# Association testing over HLA features.
#
# This is deliberately thin. The dosage matrix is already the hard part: once
# residues are in IMGT numbering and counted per sample, an association scan
# is a loop over columns calling stats::glm, and there is no reason to carry a
# modelling framework to do it. What the function owes the user is not the
# regression -- it is the bookkeeping around it, which is where this kind of
# analysis actually goes wrong:
#
#   * the feature matrix and the outcome must be aligned by sample id, not by
#     position, because the two come from different places;
#   * a feature almost nobody carries produces a huge estimate and a
#     meaningless p-value, so there has to be a count floor and it has to be
#     visible;
#   * residue dosages at one position are collinear by construction (they sum
#     to the typed copy number), so the per-position omnibus test has to drop
#     a reference residue rather than fit them all;
#   * the number of tests is the number of features, which the user did not
#     choose, so the adjusted p-value cannot be an afterthought.
#
# Everything here reports the n it used. A scan where different rows were fit
# on different subsets -- which is what incomplete typing produces -- is not
# interpretable without that column.
# ---------------------------------------------------------------------------

#' Allele dosage as a sample-by-allele matrix
#'
#' @description
#' The allele-level counterpart of [hlaDosage()]: copies of each allele per
#' sample. Built from the calls table rather than from sequences, so it needs
#' no IMGT access and works for loci that have no reference allele.
#'
#' @inheritParams hlaAssociation
#' @return A numeric matrix with a `features` attribute (`locus`, `allele`).
#' @keywords internal
#' @noRd
.alleleDosageMatrix <- function(x, loci = NULL, at_resolution = NULL,
                                drop_invariant = TRUE) {
  samples <- hlaSamples(x)
  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  loci <- .popgenLoci(x, loci)
  calls <- calls[calls$locus %in% loci, , drop = FALSE]
  usable <- calls$call_type %in% .DOSAGE_CALL_TYPES & !is.na(calls$allele)
  typed <- calls[usable, , drop = FALSE]
  typed$allele <- .truncateAllele(typed$allele, at_resolution)

  feats <- unique(typed[, c("locus", "allele")])
  feats <- feats[order(match(feats$locus, loci), feats$allele), , drop = FALSE]
  key <- paste(feats$locus, feats$allele, sep = "\r")
  mat <- matrix(0, nrow = length(samples), ncol = nrow(feats),
                dimnames = list(samples, paste(feats$locus, feats$allele,
                                               sep = "_")))
  if (nrow(typed) > 0L) {
    counted <- table(
      factor(typed$sample_id, levels = samples),
      factor(paste(typed$locus, typed$allele, sep = "\r"), levels = key)
    )
    mat[] <- as.numeric(counted)
  }
  # A sample with nothing resolved at a locus is unknown there, not zero for
  # every allele of it.
  for (L in loci) {
    cols <- which(feats$locus == L)
    if (length(cols) == 0L) next
    typed_L <- unique(typed$sample_id[typed$locus == L])
    blank <- !(samples %in% typed_L)
    absent <- samples %in% calls$sample_id[calls$locus == L &
                                             calls$call_type == "absent"]
    if (any(blank & !absent)) {
      mat[blank & !absent, cols] <- NA_real_
    }
  }
  if (isTRUE(drop_invariant) && ncol(mat) > 0L) {
    keep <- apply(mat, 2L, function(v) length(unique(v)) > 1L)
    mat <- mat[, keep, drop = FALSE]
    feats <- feats[keep, , drop = FALSE]
  }
  rownames(feats) <- NULL
  attr(mat, "features") <- feats
  mat
}

#' Align an outcome to the feature matrix's samples
#'
#' @param outcome The user's `outcome` argument.
#' @param x The genotype object, for metadata lookup.
#' @param samples Sample ids in the matrix's row order.
#' @return A vector, `Surv` object or factor in matrix row order.
#' @keywords internal
#' @noRd
.alignOutcome <- function(outcome, x, samples) {
  if (is.character(outcome) && length(outcome) == 1L &&
      !is.null(hlaMeta(x)) && outcome %in% colnames(hlaMeta(x))) {
    meta <- hlaMeta(x)
    rn <- rownames(meta)
    if (!is.null(rn) && all(samples %in% rn)) {
      return(meta[[outcome]][match(samples, rn)])
    }
    if (nrow(meta) != length(samples)) {
      stop("The metadata column '", outcome, "' has ", nrow(meta),
           " row(s) but there are ", length(samples),
           " sample(s), and the metadata has no sample ids to match on.",
           call. = FALSE)
    }
    return(meta[[outcome]])
  }
  if (is.character(outcome) && length(outcome) == 1L &&
      length(samples) != 1L) {
    have <- if (is.null(hlaMeta(x))) character(0) else colnames(hlaMeta(x))
    stop("'outcome' is a single name, '", outcome,
         "', but it is not a column of hlaMeta(x). Columns available: ",
         if (length(have) > 0L) paste(have, collapse = ", ") else "none",
         ".", call. = FALSE)
  }
  n <- if (inherits(outcome, "Surv")) nrow(outcome) else length(outcome)
  if (n != length(samples)) {
    nm <- if (inherits(outcome, "Surv")) rownames(outcome) else names(outcome)
    if (!is.null(nm) && all(samples %in% nm)) {
      idx <- match(samples, nm)
      return(if (inherits(outcome, "Surv")) outcome[idx, ] else outcome[idx])
    }
    stop("'outcome' has ", n, " value(s) but there are ", length(samples),
         " sample(s). Give one value per sample in the object's order, a ",
         "vector named by sample id, or the name of a column of hlaMeta(x).",
         call. = FALSE)
  }
  nm <- if (inherits(outcome, "Surv")) rownames(outcome) else names(outcome)
  if (!is.null(nm) && !identical(nm, samples) && all(samples %in% nm)) {
    idx <- match(samples, nm)
    return(if (inherits(outcome, "Surv")) outcome[idx, ] else outcome[idx])
  }
  outcome
}

#' Decide which model family an outcome needs
#' @keywords internal
#' @noRd
.outcomeFamily <- function(y) {
  if (inherits(y, "Surv")) {
    return("cox")
  }
  if (is.logical(y)) {
    return("binomial")
  }
  if (is.factor(y) || is.character(y)) {
    if (length(unique(stats::na.omit(y))) > 2L) {
      stop("'outcome' has more than two levels. Only continuous and binary ",
           "outcomes are supported; collapse the levels or fit the model ",
           "yourself.", call. = FALSE)
    }
    return("binomial")
  }
  if (is.numeric(y)) {
    vals <- unique(stats::na.omit(y))
    if (length(vals) == 2L && all(vals %in% c(0, 1))) {
      return("binomial")
    }
    return("gaussian")
  }
  stop("'outcome' must be numeric, logical, a two-level factor, or a ",
       "survival::Surv object.", call. = FALSE)
}

#' Covariates as a model data.frame aligned to samples
#' @keywords internal
#' @noRd
.alignCovariates <- function(covariates, x, samples) {
  if (is.null(covariates)) {
    return(NULL)
  }
  if (is.character(covariates)) {
    meta <- hlaMeta(x)
    if (is.null(meta) || !all(covariates %in% colnames(meta))) {
      missing <- setdiff(covariates, colnames(meta))
      stop("Covariate(s) not found in hlaMeta(x): ",
           paste(missing, collapse = ", "), ".", call. = FALSE)
    }
    rn <- rownames(meta)
    idx <- if (!is.null(rn) && all(samples %in% rn)) match(samples, rn) else
      seq_len(nrow(meta))
    if (length(idx) != length(samples)) {
      stop("The metadata has ", nrow(meta), " row(s) but there are ",
           length(samples), " sample(s).", call. = FALSE)
    }
    return(as.data.frame(meta[idx, covariates, drop = FALSE]))
  }
  cov <- as.data.frame(covariates, stringsAsFactors = FALSE)
  rn <- rownames(cov)
  if (!is.null(rn) && all(samples %in% rn)) {
    return(cov[match(samples, rn), , drop = FALSE])
  }
  if (nrow(cov) != length(samples)) {
    stop("'covariates' has ", nrow(cov), " row(s) but there are ",
         length(samples), " sample(s).", call. = FALSE)
  }
  cov
}

#' Association testing of HLA features against an outcome
#'
#' @description
#' Scans HLA features against an outcome one at a time and returns a tidy
#' table: allele-level association, residue-level fine mapping, or a
#' multi-degree-of-freedom omnibus test per position. Continuous, binary and
#' time-to-event outcomes are all supported, with covariates.
#'
#' @details
#' ## The three levels
#'
#' * `level = "allele"` tests copies of each allele. This is the scan to run
#'   first, and it needs no sequence data.
#' * `level = "residue"` tests copies of each amino acid at each position,
#'   from [hlaDosage()]. This is fine mapping: when several alleles share the
#'   residue that drives an association, the residue term is the one that
#'   replicates.
#' * `level = "position"` tests each position as a whole, by likelihood ratio
#'   against a model with no residue terms. Residue dosages at one position
#'   are collinear -- they sum to the typed copy number -- so one residue is
#'   held out as the reference and the test carries `df` equal to the number of
#'   remaining residues. Use it when the question is "does this position
#'   matter?" rather than "which residue at it?".
#'
#' ## The count floor
#'
#' A feature only a handful of samples carry gives a large estimate with a
#' standard error to match, and scanning thousands of those is how a scan
#' manufactures a hit. `min_count` requires at least that many samples on both
#' sides of a feature -- carriers and non-carriers -- and skipped features are
#' reported in the message rather than silently dropped. The default of 5 is a
#' floor, not a recommendation.
#'
#' ## What `n` means
#'
#' Incomplete typing means different features are fit on different subsets: a
#' sample whose locus did not resolve is `NA` for that locus's features and
#' drops out of those models only. `n` is the number of samples that went into
#' each row, and comparing rows with very different `n` is comparing different
#' analyses.
#'
#' ## Time-to-event outcomes
#'
#' Pass a `survival::Surv` object as `outcome` and the models become Cox
#' proportional hazards fits, with `estimate` on the log-hazard scale.
#' `survival` is a suggested package, so this path requires it to be
#' installed.
#'
#' @param x An `hla_genotype` or `hla_pairs` object.
#' @param outcome A vector with one value per sample in the object's order, a
#'   vector named by sample id, the name of a column of `hlaMeta(x)`, or a
#'   `survival::Surv` object. Numeric outcomes are fit by linear regression,
#'   logical / two-level / 0-1 outcomes by logistic regression.
#' @param level `"allele"` (default), `"residue"` or `"position"`.
#' @param loci Loci to scan, or `NULL` for all of them.
#' @param positions Positions to scan, for the residue and position levels.
#' @param domain `"abd"` (default) or `"all"`, for the residue and position
#'   levels.
#' @param covariates A data.frame of covariates aligned to the samples, or a
#'   character vector naming columns of `hlaMeta(x)`. `NULL` for none.
#' @param at_resolution Truncate allele names to this many fields first.
#' @param test `"wald"` (default) for the coefficient's own z or t statistic,
#'   or `"lrt"` for a likelihood ratio test against the covariate-only model.
#'   `level = "position"` is always a likelihood ratio test.
#' @param min_count Minimum number of samples on each side of a feature.
#' @param correction Multiple-testing adjustment, any method
#'   [stats::p.adjust()] accepts, or `"none"`.
#' @param verbose Emit progress and skip counts.
#' @param ... Passed between methods.
#'
#' @return A data.frame ordered by p-value. For `level = "allele"`: `locus`,
#'   `allele`, `n`, `n_carriers`, `estimate`, `std_error`, `statistic`,
#'   `p_value`, `p_adj`. For `level = "residue"`: `locus`, `position`,
#'   `residue` and the same statistics. For `level = "position"`: `locus`,
#'   `position`, `n`, `n_residues`, `statistic`, `df`, `p_value`, `p_adj`.
#'   The model family used is on the `family` attribute, and the number of
#'   features skipped by the count floor on `n_skipped`.
#'
#' @seealso [hlaDosage()] for the residue matrix this scans,
#'   [alleleFrequency()] for the counts behind the allele level.
#'
#' @examples
#' set.seed(1)
#' geno <- simulateCohort(n = 80, loci = c("A", "B"), verbose = FALSE)
#' outcome <- rbinom(80, 1, 0.4)
#'
#' # Allele level needs no sequence data.
#' head(hlaAssociation(geno, outcome, min_count = 3, verbose = FALSE))
#'
#' \donttest{
#' # Residue level does: it requires the IMGT/HLA protein set.
#' head(hlaAssociation(geno, outcome, level = "residue", positions = c(9, 45),
#'                     min_count = 3, verbose = FALSE))
#' }
#'
#' @export
hlaAssociation <- function(x, ...) {
  UseMethod("hlaAssociation")
}

#' @rdname hlaAssociation
#' @export
hlaAssociation.hla_genotype <- function(x, outcome,
                                        level = c("allele", "residue",
                                                  "position"),
                                        loci = NULL, positions = NULL,
                                        domain = c("abd", "all"),
                                        covariates = NULL,
                                        at_resolution = NULL,
                                        test = c("wald", "lrt"),
                                        min_count = 5L,
                                        correction = "BH",
                                        verbose = TRUE, ...) {
  level <- match.arg(level)
  domain <- match.arg(domain)
  test <- match.arg(test)
  samples <- hlaSamples(x)
  if (length(samples) == 0L) {
    return(.emptyAssociation(level))
  }

  y <- .alignOutcome(outcome, x, samples)
  family <- .outcomeFamily(y)
  if (identical(family, "cox") && !requireNamespace("survival",
                                                    quietly = TRUE)) {
    stop("A Surv outcome needs the survival package. Install it with ",
         "install.packages('survival').", call. = FALSE)
  }
  cov <- .alignCovariates(covariates, x, samples)

  if (identical(level, "allele")) {
    mat <- .alleleDosageMatrix(x, loci = loci, at_resolution = at_resolution)
    feats <- attr(mat, "features")
  } else {
    mat <- hlaDosage(x, loci = loci, positions = positions, domain = domain,
                     at_resolution = at_resolution, verbose = verbose)
    feats <- attr(mat, "features")
  }
  if (ncol(mat) == 0L) {
    out <- .emptyAssociation(level)
    attr(out, "family") <- family
    attr(out, "n_skipped") <- 0L
    return(out)
  }

  if (identical(level, "position")) {
    res <- .omnibusScan(mat, feats, y, cov, family, min_count, verbose)
  } else {
    res <- .featureScan(mat, feats, y, cov, family, test, level, min_count,
                        verbose)
  }
  skipped <- attr(res, "n_skipped")
  res$p_adj <- if (identical(correction, "none")) {
    res$p_value
  } else {
    stats::p.adjust(res$p_value, method = correction)
  }
  res <- res[order(res$p_value, na.last = TRUE), , drop = FALSE]
  rownames(res) <- NULL
  if (verbose) {
    message("Tested ", nrow(res), " ", level, "-level feature(s)",
            if (skipped > 0L) paste0("; skipped ", skipped,
                                     " below the count floor") else "",
            " (family: ", family, ").")
  }
  attr(res, "family") <- family
  attr(res, "n_skipped") <- skipped
  res
}

#' @rdname hlaAssociation
#' @export
hlaAssociation.hla_pairs <- function(x, ...) {
  hlaAssociation(x$genotypes, ...)
}

#' @keywords internal
#' @noRd
.emptyAssociation <- function(level) {
  stats_cols <- data.frame(
    n = integer(0), n_carriers = integer(0), estimate = numeric(0),
    std_error = numeric(0), statistic = numeric(0), p_value = numeric(0),
    p_adj = numeric(0), stringsAsFactors = FALSE
  )
  if (identical(level, "allele")) {
    return(cbind(data.frame(locus = character(0), allele = character(0),
                            stringsAsFactors = FALSE), stats_cols))
  }
  if (identical(level, "residue")) {
    return(cbind(data.frame(locus = character(0), position = integer(0),
                            residue = character(0),
                            stringsAsFactors = FALSE), stats_cols))
  }
  data.frame(locus = character(0), position = integer(0), n = integer(0),
             n_residues = integer(0), statistic = numeric(0), df = integer(0),
             p_value = numeric(0), p_adj = numeric(0),
             stringsAsFactors = FALSE)
}

#' Fit one model and pull out the term of interest
#'
#' @param d The feature's dosage vector.
#' @param y The outcome.
#' @param cov Covariate data.frame or `NULL`.
#' @param family `"gaussian"`, `"binomial"` or `"cox"`.
#' @param test `"wald"` or `"lrt"`.
#' @return A list of `n`, `estimate`, `std_error`, `statistic`, `p_value`.
#' @keywords internal
#' @noRd
.fitOneFeature <- function(d, y, cov, family, test) {
  blank <- list(n = 0L, estimate = NA_real_, std_error = NA_real_,
                statistic = NA_real_, p_value = NA_real_)
  dat <- if (is.null(cov)) data.frame(.d = d) else
    cbind(data.frame(.d = d), cov)
  keep <- stats::complete.cases(dat) &
    if (inherits(y, "Surv")) stats::complete.cases(as.matrix(y)) else !is.na(y)
  if (sum(keep) < 3L) {
    return(blank)
  }
  dat <- dat[keep, , drop = FALSE]
  yk <- if (inherits(y, "Surv")) y[keep, ] else y[keep]
  rhs <- paste(c(".d", setdiff(colnames(dat), ".d")), collapse = " + ")
  blank$n <- sum(keep)

  fit <- suppressWarnings(tryCatch({
    if (identical(family, "cox")) {
      dat$.y <- yk
      # Warnings are suppressed, not treated as failures: a feature only a few
      # samples carry separates the outcome and warns about it, and blanking
      # that row would hide the feature rather than report its wide interval.
      survival::coxph(stats::as.formula(paste(".y ~", rhs)), data = dat)
    } else {
      dat$.y <- if (identical(family, "binomial")) .asBinaryOutcome(yk) else
        as.numeric(yk)
      stats::glm(stats::as.formula(paste(".y ~", rhs)), data = dat,
                 family = if (identical(family, "binomial")) stats::binomial()
                 else stats::gaussian())
    }
  }, error = function(e) NULL))
  if (is.null(fit)) {
    return(blank)
  }

  co <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(co) || !".d" %in% rownames(co)) {
    return(blank)
  }
  cols <- .coefColumns(co, family)
  blank$estimate <- unname(co[".d", cols$estimate])
  blank$std_error <- unname(co[".d", cols$std_error])

  if (identical(test, "lrt") && !identical(family, "cox")) {
    null_rhs <- if (is.null(cov)) "1" else
      paste(setdiff(colnames(dat), c(".d", ".y")), collapse = " + ")
    null_fit <- suppressWarnings(tryCatch(
      stats::glm(stats::as.formula(paste(".y ~", null_rhs)), data = dat,
                 family = if (identical(family, "binomial")) stats::binomial()
                 else stats::gaussian()),
      error = function(e) NULL))
    if (!is.null(null_fit)) {
      null_dev <- stats::deviance(null_fit)
      dev <- null_dev - stats::deviance(fit)
      if (identical(family, "gaussian")) {
        # On a Gaussian fit the deviance difference is not a chi-square
        # statistic, so the likelihood ratio has to be formed from the
        # log-likelihoods rather than from the deviance drop.
        dev <- 2 * (as.numeric(stats::logLik(fit)) -
                      as.numeric(stats::logLik(null_fit)))
      }
      dev <- .cleanLRT(dev, scale = null_dev)
      blank$statistic <- dev
      blank$p_value <- if (is.na(dev)) NA_real_ else
        stats::pchisq(dev, df = 1L, lower.tail = FALSE)
      return(blank)
    }
  }
  blank$statistic <- unname(co[".d", cols$statistic])
  blank$p_value <- unname(co[".d", ncol(co)])
  blank
}

#' Clean up a likelihood ratio statistic
#'
#' @description
#' A likelihood ratio statistic cannot be negative: the null model is nested
#' in the full one, so the full fit's likelihood is at least the null's. A
#' value a hair below zero is floating-point noise on a feature with no
#' effect, and which side of zero it lands on depends on the BLAS -- the same
#' negative-control feature here gives `+1.4e-14` on one platform and a
#' slightly negative value on another. Those are clamped to zero, which is
#' the statistic they are.
#'
#' A value further below zero is not noise. It means the fit did not reach the
#' better likelihood -- a non-converged IRLS, usually on a separated binomial
#' -- and there is no statistic to report, so it becomes `NA` rather than
#' being quietly zeroed into a p-value of 1.
#'
#' @param stat The raw `2 * (logLik_full - logLik_null)`.
#' @param scale A magnitude to judge "near zero" against, such as the null
#'   model's deviance; the tolerance is relative to it because the deviance
#'   scale depends on the data.
#' @return A non-negative statistic, or `NA_real_`.
#' @keywords internal
#' @noRd
.cleanLRT <- function(stat, scale = 1) {
  if (length(stat) != 1L || !is.finite(stat)) {
    return(NA_real_)
  }
  tol <- 1e-8 * max(1, abs(scale), na.rm = TRUE)
  if (stat < -tol) {
    return(NA_real_)
  }
  max(stat, 0)
}


#' Which columns of a coefficient table hold what
#'
#' @description
#' `glm` reports estimate, standard error and statistic in columns 1 to 3.
#' `coxph` puts `exp(coef)` second, so the same positions would read the
#' hazard ratio as a standard error and the standard error as a z statistic --
#' values that look plausible and are wrong. Columns are therefore taken by
#' name for a Cox fit, with the positional layout as the fallback.
#'
#' @param co A coefficient matrix from `summary()`.
#' @param family `"gaussian"`, `"binomial"` or `"cox"`.
#' @return A list of column indices or names.
#' @keywords internal
#' @noRd
.coefColumns <- function(co, family) {
  nms <- colnames(co)
  pick <- function(want, fallback) {
    if (!is.null(nms) && want %in% nms) want else fallback
  }
  if (identical(family, "cox")) {
    return(list(estimate = pick("coef", 1L),
                std_error = pick("se(coef)", 3L),
                statistic = pick("z", 4L)))
  }
  list(estimate = 1L, std_error = 2L, statistic = 3L)
}

#' Coerce a binary outcome to 0/1
#' @keywords internal
#' @noRd
.asBinaryOutcome <- function(y) {
  if (is.logical(y)) {
    return(as.integer(y))
  }
  if (is.numeric(y)) {
    return(as.numeric(y))
  }
  f <- factor(y)
  as.integer(f) - 1L
}

#' Per-feature scan
#' @keywords internal
#' @noRd
.featureScan <- function(mat, feats, y, cov, family, test, level, min_count,
                         verbose) {
  carriers <- apply(mat, 2L, function(v) sum(v > 0, na.rm = TRUE))
  non_carriers <- apply(mat, 2L, function(v) sum(v == 0, na.rm = TRUE))
  testable <- pmin(carriers, non_carriers) >= min_count
  skipped <- sum(!testable)
  idx <- which(testable)

  rows <- lapply(idx, function(j) {
    f <- .fitOneFeature(mat[, j], y, cov, family, test)
    data.frame(n = f$n, n_carriers = carriers[[j]], estimate = f$estimate,
               std_error = f$std_error, statistic = f$statistic,
               p_value = f$p_value, stringsAsFactors = FALSE)
  })
  stats_df <- if (length(rows) > 0L) do.call(rbind, rows) else
    data.frame(n = integer(0), n_carriers = integer(0),
               estimate = numeric(0), std_error = numeric(0),
               statistic = numeric(0), p_value = numeric(0))

  key <- if (identical(level, "allele")) {
    data.frame(locus = feats$locus[idx], allele = feats$allele[idx],
               stringsAsFactors = FALSE)
  } else {
    data.frame(locus = feats$locus[idx], position = feats$position[idx],
               residue = feats$residue[idx], stringsAsFactors = FALSE)
  }
  out <- cbind(key, stats_df)
  attr(out, "n_skipped") <- skipped
  out
}

#' Per-position omnibus scan
#'
#' @description
#' One likelihood ratio test per position, with the most common residue held
#' out as the reference. Dropping a residue is not a convention here but a
#' requirement: the dosages at a position sum to the sample's typed copy
#' number, so a model containing all of them is singular.
#'
#' @keywords internal
#' @noRd
.omnibusScan <- function(mat, feats, y, cov, family, min_count, verbose) {
  key <- paste(feats$locus, feats$position, sep = "\r")
  groups <- split(seq_along(key), key)
  skipped <- 0L
  rows <- list()

  for (g in names(groups)) {
    cols <- groups[[g]]
    carriers <- vapply(cols, function(j) sum(mat[, j] > 0, na.rm = TRUE),
                       integer(1))
    cols <- cols[carriers >= min_count]
    if (length(cols) < 2L) {
      skipped <- skipped + 1L
      next
    }
    # Hold out the most common residue, so the remaining terms are the
    # contrasts against it.
    ref <- which.max(vapply(cols, function(j) sum(mat[, j], na.rm = TRUE),
                            numeric(1)))
    use <- cols[-ref]
    sub <- mat[, use, drop = FALSE]
    colnames(sub) <- paste0(".r", seq_along(use))
    dat <- if (is.null(cov)) as.data.frame(sub) else
      cbind(as.data.frame(sub), cov)
    keep <- stats::complete.cases(dat) &
      if (inherits(y, "Surv")) stats::complete.cases(as.matrix(y)) else
        !is.na(y)
    if (sum(keep) < length(use) + 3L) {
      skipped <- skipped + 1L
      next
    }
    dat <- dat[keep, , drop = FALSE]
    yk <- if (inherits(y, "Surv")) y[keep, ] else y[keep]
    res_terms <- paste0(".r", seq_along(use))
    cov_terms <- setdiff(colnames(dat), res_terms)

    fit <- suppressWarnings(tryCatch({
      if (identical(family, "cox")) {
        dat$.y <- yk
        full <- survival::coxph(stats::as.formula(
          paste(".y ~", paste(c(res_terms, cov_terms), collapse = " + "))),
          data = dat)
        # coxph has no intercept-only model to fit, so with no covariates the
        # null log-likelihood is the one it already reports alongside the
        # fitted value rather than a second fit.
        ll_null <- if (length(cov_terms) > 0L) {
          survival::coxph(stats::as.formula(
            paste(".y ~", paste(cov_terms, collapse = " + "))),
            data = dat)$loglik[2L]
        } else {
          full$loglik[1L]
        }
        list(stat = .cleanLRT(2 * (full$loglik[2L] - ll_null),
                              scale = 2 * abs(ll_null)))
      } else {
        dat$.y <- if (identical(family, "binomial")) .asBinaryOutcome(yk) else
          as.numeric(yk)
        fam <- if (identical(family, "binomial")) stats::binomial() else
          stats::gaussian()
        full <- stats::glm(stats::as.formula(
          paste(".y ~", paste(c(res_terms, cov_terms), collapse = " + "))),
          data = dat, family = fam)
        null <- stats::glm(stats::as.formula(
          paste(".y ~", if (length(cov_terms) > 0L)
            paste(cov_terms, collapse = " + ") else "1")), data = dat,
          family = fam)
        ll_null <- as.numeric(stats::logLik(null))
        list(stat = .cleanLRT(2 * (as.numeric(stats::logLik(full)) -
                                     ll_null),
                              scale = stats::deviance(null)))
      }
    }, error = function(e) NULL))

    if (is.null(fit)) {
      skipped <- skipped + 1L
      next
    }
    parts <- strsplit(g, "\r", fixed = TRUE)[[1L]]
    rows[[length(rows) + 1L]] <- data.frame(
      locus = parts[1L], position = as.integer(parts[2L]),
      n = sum(keep), n_residues = length(cols),
      statistic = fit$stat, df = length(use),
      p_value = if (is.na(fit$stat)) NA_real_ else
        stats::pchisq(fit$stat, df = length(use), lower.tail = FALSE),
      stringsAsFactors = FALSE
    )
  }
  out <- if (length(rows) > 0L) do.call(rbind, rows) else
    .emptyAssociation("position")[, c("locus", "position", "n", "n_residues",
                                      "statistic", "df", "p_value"),
                                  drop = FALSE]
  attr(out, "n_skipped") <- skipped
  out
}

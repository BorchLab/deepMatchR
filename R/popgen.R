# ---------------------------------------------------------------------------
# Population genetics on HLA typing.
#
# Three things make HLA different from the SNP case most popgen code is
# written for, and each one shows up as a decision here.
#
# Loci are hyper-polymorphic. A locus with 200 observed alleles has 20,100
# genotype classes, so a chi-square goodness-of-fit test on genotype counts is
# testing a table that is almost all zeroes and its p-value is not
# interpretable. The default Hardy-Weinberg test is therefore a Monte Carlo
# exact test on Levene's conditional probability of the genotype array, which
# is what the HLA literature uses; the chi-square is available but says so
# when its expected counts are too small.
#
# Allele frequencies are mostly small. A Wald interval on a frequency of 0.3%
# can run below zero, so the confidence interval is the Wilson score interval,
# which cannot.
#
# Typing is incomplete in ways that matter to a denominator. A sample with one
# resolved allele at a locus contributes one observed chromosome to a
# frequency estimate, but it cannot contribute a genotype, so it is in the
# denominator for `alleleFrequency()` and out of the one for `hweTest()`. Both
# report the count they actually used rather than assuming 2n.
# ---------------------------------------------------------------------------

#' Resolved allele calls for a locus, one row per observed chromosome
#'
#' @param calls The full calls table as a data.frame.
#' @param locus Locus to extract.
#' @param at_resolution Field count to truncate to, or `NULL`.
#' @return A data.frame of `sample_id` and `allele`.
#' @keywords internal
#' @noRd
.observedChromosomes <- function(calls, locus, at_resolution = NULL) {
  sub <- calls[calls$locus == locus, , drop = FALSE]
  usable <- sub$call_type %in% .DOSAGE_CALL_TYPES & !is.na(sub$allele)
  sub <- sub[usable, c("sample_id", "allele", "copy"), drop = FALSE]
  sub$allele <- .truncateAllele(sub$allele, at_resolution)
  sub[order(sub$sample_id, sub$copy), c("sample_id", "allele"), drop = FALSE]
}

#' Samples with exactly two resolved alleles at a locus
#'
#' @param chrom A [.observedChromosomes()] table.
#' @return A data.frame of `sample_id`, `a1` and `a2`.
#' @keywords internal
#' @noRd
.resolvedGenotypes <- function(chrom) {
  if (nrow(chrom) == 0L) {
    return(data.frame(sample_id = character(0), a1 = character(0),
                      a2 = character(0), stringsAsFactors = FALSE))
  }
  n <- table(chrom$sample_id)
  keep <- names(n)[n == 2L]
  sub <- chrom[chrom$sample_id %in% keep, , drop = FALSE]
  if (nrow(sub) == 0L) {
    return(data.frame(sample_id = character(0), a1 = character(0),
                      a2 = character(0), stringsAsFactors = FALSE))
  }
  split_al <- split(sub$allele, sub$sample_id)
  data.frame(
    sample_id = names(split_al),
    a1 = vapply(split_al, `[`, character(1), 1L),
    a2 = vapply(split_al, `[`, character(1), 2L),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

#' Loci to work over, validated against the object
#' @keywords internal
#' @noRd
.popgenLoci <- function(x, loci) {
  present <- hlaLoci(x)
  if (is.null(loci)) {
    return(present)
  }
  loci <- as.character(loci)
  unknown <- setdiff(loci, present)
  if (length(unknown) > 0L) {
    stop("Locus/loci not on this object: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(present, collapse = ", "), ".", call. = FALSE)
  }
  loci
}

#' Wilson score interval for a binomial proportion
#'
#' @description
#' Used instead of the Wald interval because most HLA allele frequencies are
#' small: a Wald interval on a count of 2 out of 400 chromosomes extends below
#' zero, and reporting a negative frequency bound is worse than reporting a
#' slightly conservative one.
#'
#' @param x Successes. @param n Trials. @param conf_level Coverage.
#' @return A two-column matrix of `lower` and `upper`.
#' @keywords internal
#' @noRd
.wilsonInterval <- function(x, n, conf_level = 0.95) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  out <- matrix(NA_real_, nrow = length(x), ncol = 2L,
                dimnames = list(NULL, c("lower", "upper")))
  ok <- n > 0L
  if (!any(ok)) {
    return(out)
  }
  xo <- x[ok]
  no <- n[ok]
  denom <- no + z^2
  centre <- (xo + z^2 / 2) / denom
  half <- (z / denom) * sqrt(xo * (no - xo) / no + z^2 / 4)
  out[ok, 1L] <- pmax(0, centre - half)
  out[ok, 2L] <- pmin(1, centre + half)
  out
}

#' Allele frequencies with confidence intervals
#'
#' @description
#' Counts resolved alleles per locus and divides by the number of chromosomes
#' actually observed at that locus, with a Wilson score interval on each
#' frequency.
#'
#' @details
#' The denominator is observed chromosomes, not twice the number of samples. A
#' sample with one resolved allele at a locus contributes one chromosome, and a
#' sample with none contributes nothing -- so a half-typed cohort gives smaller
#' counts rather than frequencies biased toward whatever was reported.
#' `n_chromosomes` is returned so the denominator is never implicit.
#'
#' Only calls resolved to a single allele are counted. A serologic call, an
#' ambiguity string or an NMDP code names a set of alleles rather than one, so
#' counting it would mean choosing a member; those are excluded and the
#' chromosome is not counted.
#'
#' @param x An `hla_genotype` or `hla_pairs` object.
#' @param loci Loci to tabulate, or `NULL` for all of them.
#' @param at_resolution Truncate alleles to this many fields before counting,
#'   which is how you move between allele-level and two-field frequencies.
#' @param conf_level Coverage of the Wilson interval.
#' @param min_count Drop alleles seen fewer than this many times.
#' @param verbose Emit a summary message.
#' @param ... Passed between methods.
#'
#' @return A data.frame with columns `locus`, `allele`, `count`,
#'   `n_chromosomes`, `frequency`, `conf_low` and `conf_high`, ordered by
#'   locus and then descending frequency.
#'
#' @seealso [hweTest()] for the Hardy-Weinberg check on the same counts,
#'   [hlaLD()] for two-locus linkage disequilibrium.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = c("A*01:01", "A*02:01", "A*02:01", "A*03:01"),
#'   A_2 = c("A*02:01", "A*02:01", "A*03:01", "A*03:01")
#' ))
#' alleleFrequency(geno, verbose = FALSE)
#'
#' # Two-field frequencies from allele-level typing.
#' alleleFrequency(geno, at_resolution = 1L, verbose = FALSE)
#'
#' @export
alleleFrequency <- function(x, ...) {
  UseMethod("alleleFrequency")
}

#' @rdname alleleFrequency
#' @export
alleleFrequency.hla_genotype <- function(x, loci = NULL, at_resolution = NULL,
                                         conf_level = 0.95, min_count = 0L,
                                         verbose = TRUE, ...) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number strictly between 0 and 1.",
         call. = FALSE)
  }
  loci <- .popgenLoci(x, loci)
  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)

  rows <- lapply(loci, function(L) {
    chrom <- .observedChromosomes(calls, L, at_resolution)
    if (nrow(chrom) == 0L) {
      return(NULL)
    }
    tab <- sort(table(chrom$allele), decreasing = TRUE)
    n <- sum(tab)
    ci <- .wilsonInterval(as.integer(tab), rep(n, length(tab)), conf_level)
    data.frame(
      locus = L,
      allele = names(tab),
      count = as.integer(tab),
      n_chromosomes = n,
      frequency = as.numeric(tab) / n,
      conf_low = ci[, 1L],
      conf_high = ci[, 2L],
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- .emptyFrequency()
  }
  out <- out[out$count >= min_count, , drop = FALSE]
  out <- out[order(match(out$locus, loci), -out$frequency, out$allele), ,
             drop = FALSE]
  rownames(out) <- NULL
  if (verbose) {
    message("Tabulated ", nrow(out), " allele(s) over ",
            length(unique(out$locus)), " locus/loci.")
  }
  out
}

#' @rdname alleleFrequency
#' @export
alleleFrequency.hla_pairs <- function(x, ...) {
  alleleFrequency(x$genotypes, ...)
}

#' @keywords internal
#' @noRd
.emptyFrequency <- function() {
  data.frame(locus = character(0), allele = character(0), count = integer(0),
             n_chromosomes = integer(0), frequency = numeric(0),
             conf_low = numeric(0), conf_high = numeric(0),
             stringsAsFactors = FALSE)
}

#' Log conditional probability of a genotype array given allele counts
#'
#' @description
#' Levene's (1949) formula, the statistic Guo and Thompson's exact
#' Hardy-Weinberg test orders arrays by. Computed in log space because the
#' factorials overflow for any realistic cohort.
#'
#' @param geno_counts Counts of each observed unordered genotype.
#' @param allele_counts Counts of each allele (summing to twice the samples).
#' @param n_het Number of heterozygous individuals.
#' @return A single number.
#' @keywords internal
#' @noRd
.leveneLogProb <- function(geno_counts, allele_counts, n_het) {
  n <- sum(geno_counts)
  lgamma(n + 1) - sum(lgamma(geno_counts + 1)) +
    sum(lgamma(allele_counts + 1)) + n_het * log(2) -
    lgamma(2 * n + 1)
}

#' Summarise one genotype array
#' @keywords internal
#' @noRd
.arraySummary <- function(a1, a2) {
  key <- ifelse(a1 <= a2, paste(a1, a2, sep = "\r"), paste(a2, a1, sep = "\r"))
  list(geno = as.integer(table(key)), n_het = sum(a1 != a2))
}

#' Hardy-Weinberg equilibrium test
#'
#' @description
#' Tests whether genotype counts at a locus match the proportions expected
#' from its allele frequencies. The default is a Monte Carlo exact test, which
#' is the appropriate choice for loci with many alleles; the chi-square
#' goodness-of-fit test is available and reports when its approximation has
#' broken down.
#'
#' @details
#' ## Why the exact test is the default
#'
#' A locus with `k` observed alleles has `k(k+1)/2` genotype classes. At 50
#' alleles that is 1,275 classes for perhaps a few hundred samples, so almost
#' every expected count is far below 1 and the chi-square approximation does
#' not hold. The exact test instead conditions on the observed allele counts
#' and asks how unusual the observed genotype array is among arrays with the
#' same allele counts, using Levene's conditional probability. Arrays are
#' drawn by permuting the pooled alleles, which is the random-union-of-gametes
#' null, and the p-value is the proportion of draws no more probable than what
#' was observed. It is a Monte Carlo p-value, so it carries its own simulation
#' error -- raise `n_sim` for a tighter one.
#'
#' ## Which samples count
#'
#' Only samples with exactly two resolved alleles at the locus, since anything
#' else is not a genotype. `n_samples` reports how many that was, which will
#' be below the cohort size whenever typing is incomplete.
#'
#' @param x An `hla_genotype` or `hla_pairs` object.
#' @param loci Loci to test, or `NULL` for all of them.
#' @param at_resolution Truncate alleles to this many fields first.
#' @param method `"exact"` (default) for the Monte Carlo exact test, or
#'   `"chisq"` for the goodness-of-fit test.
#' @param n_sim Permutations for the exact test.
#' @param seed Optional seed, so a Monte Carlo p-value is reproducible.
#' @param verbose Emit messages, including the small-expected-count warning
#'   for `method = "chisq"`.
#' @param ... Passed between methods.
#'
#' @return A data.frame with columns `locus`, `n_samples`, `n_alleles`,
#'   `obs_het`, `exp_het`, `statistic`, `df`, `p_value` and `method`.
#'   `statistic` and `df` are `NA` for the exact test, which has neither.
#'
#' @references
#' Levene H (1949). On a matching problem arising in genetics. *Annals of
#' Mathematical Statistics* 20:91-94.
#'
#' Guo SW, Thompson EA (1992). Performing the exact test of Hardy-Weinberg
#' proportion for multiple alleles. *Biometrics* 48:361-372.
#'
#' @seealso [alleleFrequency()] for the frequencies this conditions on.
#'
#' @examples
#' set.seed(1)
#' geno <- simulateCohort(n = 60, loci = "A", verbose = FALSE)
#' hweTest(geno, n_sim = 500, seed = 1, verbose = FALSE)
#'
#' @export
hweTest <- function(x, ...) {
  UseMethod("hweTest")
}

#' @rdname hweTest
#' @export
hweTest.hla_genotype <- function(x, loci = NULL, at_resolution = NULL,
                                 method = c("exact", "chisq"),
                                 n_sim = 10000L, seed = NULL,
                                 verbose = TRUE, ...) {
  method <- match.arg(method)
  loci <- .popgenLoci(x, loci)
  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  if (!is.null(seed)) {
    .withSeed(seed)
  }

  rows <- lapply(loci, function(L) {
    g <- .resolvedGenotypes(.observedChromosomes(calls, L, at_resolution))
    .hweOneLocus(g, L, method, n_sim, verbose)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- .emptyHwe()
  }
  rownames(out) <- NULL
  out
}

#' @rdname hweTest
#' @export
hweTest.hla_pairs <- function(x, ...) {
  hweTest(x$genotypes, ...)
}

#' @keywords internal
#' @noRd
.emptyHwe <- function() {
  data.frame(locus = character(0), n_samples = integer(0),
             n_alleles = integer(0), obs_het = numeric(0),
             exp_het = numeric(0), statistic = numeric(0), df = integer(0),
             p_value = numeric(0), method = character(0),
             stringsAsFactors = FALSE)
}

#' Hardy-Weinberg test for one locus
#' @keywords internal
#' @noRd
.hweOneLocus <- function(g, locus, method, n_sim, verbose) {
  blank <- data.frame(
    locus = locus, n_samples = nrow(g), n_alleles = 0L,
    obs_het = NA_real_, exp_het = NA_real_, statistic = NA_real_,
    df = NA_integer_, p_value = NA_real_,
    method = method, stringsAsFactors = FALSE
  )
  if (nrow(g) == 0L) {
    return(blank)
  }
  pool <- c(g$a1, g$a2)
  allele_counts <- table(pool)
  k <- length(allele_counts)
  n <- nrow(g)
  p <- as.numeric(allele_counts) / sum(allele_counts)
  obs_het <- mean(g$a1 != g$a2)
  # Nei's unbiased expected heterozygosity, so a small cohort is not reported
  # as more homozygous than it is.
  exp_het <- (2 * n / (2 * n - 1)) * (1 - sum(p^2))
  blank$n_alleles <- k
  blank$obs_het <- obs_het
  blank$exp_het <- if (2 * n > 1) exp_het else NA_real_

  if (k < 2L) {
    # One allele: every sample is the same homozygote, which is trivially in
    # equilibrium and has nothing to test.
    blank$p_value <- NA_real_
    return(blank)
  }

  if (identical(method, "chisq")) {
    key <- ifelse(g$a1 <= g$a2, paste(g$a1, g$a2, sep = "\r"),
                  paste(g$a2, g$a1, sep = "\r"))
    obs_tab <- table(key)
    al <- names(allele_counts)
    grid <- expand.grid(i = seq_len(k), j = seq_len(k))
    grid <- grid[grid$i <= grid$j, , drop = FALSE]
    exp_n <- n * ifelse(grid$i == grid$j, p[grid$i]^2,
                        2 * p[grid$i] * p[grid$j])
    gkey <- paste(al[grid$i], al[grid$j], sep = "\r")
    obs_n <- as.numeric(obs_tab[match(gkey, names(obs_tab))])
    obs_n[is.na(obs_n)] <- 0
    stat <- sum((obs_n - exp_n)^2 / exp_n)
    df <- k * (k - 1L) / 2L
    blank$statistic <- stat
    blank$df <- as.integer(df)
    blank$p_value <- stats::pchisq(stat, df = df, lower.tail = FALSE)
    if (verbose && mean(exp_n < 5) > 0.2) {
      message("At locus ", locus, ", ", round(100 * mean(exp_n < 5)),
              "% of the ", length(exp_n), " genotype classes expect fewer ",
              "than 5 samples, so the chi-square approximation is not ",
              "reliable here. Use method = \"exact\".")
    }
    return(blank)
  }

  obs <- .arraySummary(g$a1, g$a2)
  obs_lp <- .leveneLogProb(obs$geno, as.integer(allele_counts), obs$n_het)
  # Permuting the pooled alleles and re-pairing them is a draw from the
  # conditional null: allele counts are held exactly, only the pairing varies.
  n_le <- 0L
  for (b in seq_len(n_sim)) {
    perm <- sample(pool)
    sim <- .arraySummary(perm[seq_len(n)], perm[n + seq_len(n)])
    lp <- .leveneLogProb(sim$geno, as.integer(allele_counts), sim$n_het)
    # A tolerance, because two arrays that are the same probability in exact
    # arithmetic can differ in the last bit after the lgamma sums.
    if (lp <= obs_lp + 1e-9) {
      n_le <- n_le + 1L
    }
  }
  # (n_le + 1) / (n_sim + 1): the observed array is one of the draws, which
  # keeps the p-value from ever being exactly 0.
  blank$p_value <- (n_le + 1L) / (n_sim + 1L)
  blank
}

#' Two-locus haplotype frequencies
#'
#' @description
#' Maximum-likelihood haplotype frequencies for a pair of loci, estimated by
#' EM. Phase is not observed in typing data, so a double heterozygote is
#' consistent with two different haplotype pairs and the frequencies have to
#' be inferred rather than counted.
#'
#' @details
#' Exactly two loci. The EM for three or more loci is the same idea but the
#' number of phase configurations grows quickly and the likelihood surface
#' stops being well behaved; for multi-locus haplotypes use a dedicated
#' implementation such as the `haplo.stats` package.
#'
#' Only samples with two resolved alleles at both loci are used, since a
#' sample missing an allele at either locus contributes no phase information.
#' Iteration starts from linkage equilibrium and stops when no frequency moves
#' by more than `tol`.
#'
#' @param x An `hla_genotype` or `hla_pairs` object.
#' @param loci Exactly two loci.
#' @param at_resolution Truncate alleles to this many fields first.
#' @param tol Convergence tolerance on the largest frequency change.
#' @param max_iter Iteration cap.
#' @param min_freq Drop haplotypes estimated below this frequency from the
#'   returned table. They still contributed to the fit.
#' @param verbose Report the number of samples, haplotypes and iterations.
#' @param ... Passed between methods.
#'
#' @return A data.frame with columns `locus_1`, `allele_1`, `locus_2`,
#'   `allele_2` and `frequency`, ordered by descending frequency, with the
#'   number of samples used in the `n_samples` attribute and whether EM
#'   converged in `converged`.
#'
#' @seealso [hlaLD()], which builds on these frequencies.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = c("A*01:01", "A*01:01", "A*02:01", "A*02:01"),
#'   A_2 = c("A*02:01", "A*01:01", "A*02:01", "A*02:01"),
#'   B_1 = c("B*08:01", "B*08:01", "B*44:02", "B*44:02"),
#'   B_2 = c("B*44:02", "B*08:01", "B*44:02", "B*44:02")
#' ))
#' hlaHaplotypes(geno, loci = c("A", "B"), verbose = FALSE)
#'
#' @export
hlaHaplotypes <- function(x, ...) {
  UseMethod("hlaHaplotypes")
}

#' @rdname hlaHaplotypes
#' @export
hlaHaplotypes.hla_genotype <- function(x, loci, at_resolution = NULL,
                                       tol = 1e-8, max_iter = 500L,
                                       min_freq = 0, verbose = TRUE, ...) {
  loci <- .popgenLoci(x, loci)
  if (length(loci) != 2L) {
    stop("'loci' must name exactly two loci; got ", length(loci),
         ". Multi-locus haplotype estimation is out of scope here -- see ",
         "the haplo.stats package.", call. = FALSE)
  }
  calls <- as.data.frame(hlaCalls(x), stringsAsFactors = FALSE)
  g1 <- .resolvedGenotypes(.observedChromosomes(calls, loci[1L], at_resolution))
  g2 <- .resolvedGenotypes(.observedChromosomes(calls, loci[2L], at_resolution))
  shared <- intersect(g1$sample_id, g2$sample_id)
  g1 <- g1[match(shared, g1$sample_id), , drop = FALSE]
  g2 <- g2[match(shared, g2$sample_id), , drop = FALSE]

  fit <- .emHaplotypes(g1$a1, g1$a2, g2$a1, g2$a2, tol = tol,
                       max_iter = max_iter)
  out <- .haplotypeTable(fit, loci, min_freq)
  if (verbose) {
    message("Estimated ", nrow(out), " haplotype(s) from ", length(shared),
            " fully typed sample(s) in ", fit$iterations, " EM iteration(s)",
            if (!fit$converged) " (did not converge)" else "", ".")
  }
  attr(out, "n_samples") <- length(shared)
  attr(out, "converged") <- fit$converged
  out
}

#' @rdname hlaHaplotypes
#' @export
hlaHaplotypes.hla_pairs <- function(x, ...) {
  hlaHaplotypes(x$genotypes, ...)
}

#' @keywords internal
#' @noRd
.haplotypeTable <- function(fit, loci, min_freq) {
  if (length(fit$freq) == 0L) {
    return(data.frame(locus_1 = character(0), allele_1 = character(0),
                      locus_2 = character(0), allele_2 = character(0),
                      frequency = numeric(0), stringsAsFactors = FALSE))
  }
  parts <- do.call(rbind, strsplit(names(fit$freq), "\r", fixed = TRUE))
  out <- data.frame(
    locus_1 = loci[1L], allele_1 = parts[, 1L],
    locus_2 = loci[2L], allele_2 = parts[, 2L],
    frequency = as.numeric(fit$freq), stringsAsFactors = FALSE
  )
  out <- out[out$frequency >= min_freq, , drop = FALSE]
  out <- out[order(-out$frequency, out$allele_1, out$allele_2), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' EM for two-locus haplotype frequencies
#'
#' @param a1,a2 Locus 1 alleles, one pair per sample.
#' @param b1,b2 Locus 2 alleles, same samples in the same order.
#' @inheritParams hlaHaplotypes
#' @return A list with `freq` (named numeric, keys `"<a>\\r<b>"`),
#'   `iterations` and `converged`.
#' @keywords internal
#' @noRd
.emHaplotypes <- function(a1, a2, b1, b2, tol = 1e-8, max_iter = 500L) {
  n <- length(a1)
  if (n == 0L) {
    return(list(freq = numeric(0), iterations = 0L, converged = TRUE))
  }
  hk <- function(a, b) paste(a, b, sep = "\r")
  # The two phase configurations a double heterozygote is consistent with.
  cfg <- list(
    list(h1 = hk(a1, b1), h2 = hk(a2, b2)),
    list(h1 = hk(a1, b2), h2 = hk(a2, b1))
  )
  haps <- unique(c(cfg[[1L]]$h1, cfg[[1L]]$h2, cfg[[2L]]$h1, cfg[[2L]]$h2))
  idx <- lapply(cfg, function(c0) {
    list(h1 = match(c0$h1, haps), h2 = match(c0$h2, haps))
  })
  # When the two configurations give the same unordered haplotype pair -- any
  # sample homozygous at either locus -- the second must not be counted again.
  distinct <- !(pmin(idx[[1L]]$h1, idx[[1L]]$h2) ==
                  pmin(idx[[2L]]$h1, idx[[2L]]$h2) &
                  pmax(idx[[1L]]$h1, idx[[1L]]$h2) ==
                  pmax(idx[[2L]]$h1, idx[[2L]]$h2))

  # Start from linkage equilibrium: the product of the marginal frequencies.
  pa <- table(c(a1, a2)) / (2 * n)
  pb <- table(c(b1, b2)) / (2 * n)
  parts <- do.call(rbind, strsplit(haps, "\r", fixed = TRUE))
  freq <- as.numeric(pa[parts[, 1L]]) * as.numeric(pb[parts[, 2L]])
  freq <- freq / sum(freq)
  names(freq) <- haps

  converged <- FALSE
  it <- 0L
  for (it in seq_len(max_iter)) {
    w1 <- freq[idx[[1L]]$h1] * freq[idx[[1L]]$h2]
    w2 <- freq[idx[[2L]]$h1] * freq[idx[[2L]]$h2]
    w2[!distinct] <- 0
    tot <- w1 + w2
    # A sample whose every configuration has collapsed to zero probability
    # carries no information this iteration; splitting it evenly keeps the
    # update defined instead of producing NaN.
    flat <- tot <= 0
    w1[flat] <- 0.5
    w2[flat] <- 0.5
    tot[flat] <- 1
    p1 <- w1 / tot
    p2 <- w2 / tot

    acc <- function(i, w) {
      as.numeric(tapply(w, factor(i, levels = seq_along(haps)), sum,
                        default = 0))
    }
    # Every sample contributes exactly two haplotypes, split across the two
    # configurations by their posterior weights.
    counts <- acc(idx[[1L]]$h1, p1) + acc(idx[[1L]]$h2, p1) +
      acc(idx[[2L]]$h1, p2) + acc(idx[[2L]]$h2, p2)
    new <- counts / (2 * n)
    new <- new / sum(new)
    names(new) <- haps
    delta <- max(abs(new - freq))
    freq <- new
    if (delta < tol) {
      converged <- TRUE
      break
    }
  }
  # EM drives an impossible haplotype to numerical, not exact, zero. The floor
  # is far below any frequency a real cohort could estimate -- one copy in a
  # cohort of 50,000 is 1e-5 -- and far above the 1e-29 the iteration leaves
  # behind, so it removes noise without removing data.
  list(freq = freq[freq > 1e-10], iterations = it, converged = converged)
}

#' Two-locus linkage disequilibrium
#'
#' @description
#' Linkage disequilibrium between HLA loci, summarised with measures that are
#' defined for many alleles rather than two. Haplotype frequencies come from
#' [hlaHaplotypes()].
#'
#' @details
#' ## Why not r-squared alone
#'
#' `r2` and `D'` are defined for a pair of alleles. With 30 alleles at one
#' locus and 50 at the other there are 1,500 such pairs, so a single number
#' for the locus pair has to be a summary over them. Two are returned:
#'
#' * `wn` is Cramer's V on the haplotype table -- the normalised chi-square
#'   statistic, 0 at equilibrium and 1 when one locus determines the other. It
#'   is the measure the HLA population-genetics literature reports, and it is
#'   the one to compare across locus pairs with different allele counts.
#' * `dprime` is Hedrick's multi-allelic D': the allele-pair D' values
#'   weighted by the product of their marginal frequencies. It is on the same
#'   scale as the two-allele D' people already have intuitions for.
#'
#' `chisq` and its `df` are reported as well, but a locus pair with many rare
#' alleles will have a sparse haplotype table, so treat the p-value the way
#' you would treat any sparse contingency table.
#'
#' Use `detail = TRUE` to get the per-haplotype values instead: the ones that
#' tell you *which* alleles are in disequilibrium, which is usually the
#' interesting question.
#'
#' @param x An `hla_genotype` or `hla_pairs` object.
#' @param loci Loci to consider; every pair among them is scored. `NULL` uses
#'   every locus on the object.
#' @param at_resolution Truncate alleles to this many fields first.
#' @param detail Return one row per haplotype rather than one per locus pair.
#' @param min_freq When `detail = TRUE`, drop haplotypes below this frequency.
#' @param verbose Emit progress messages.
#' @param ... Passed between methods.
#'
#' @return With `detail = FALSE` (default), a data.frame with columns
#'   `locus_1`, `locus_2`, `n_samples`, `n_haplotypes`, `wn`, `dprime`,
#'   `chisq`, `df` and `p_value`, one row per locus pair. With
#'   `detail = TRUE`, columns `locus_1`, `allele_1`, `locus_2`, `allele_2`,
#'   `frequency`, `expected`, `d`, `dprime` and `r2`, one row per haplotype.
#'
#' @references
#' Hedrick PW (1987). Gametic disequilibrium measures: proceed with caution.
#' *Genetics* 117:331-341.
#'
#' @seealso [hlaHaplotypes()] for the frequencies, [alleleFrequency()] for the
#'   marginals.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   A_1 = c("A*01:01", "A*01:01", "A*02:01", "A*02:01"),
#'   A_2 = c("A*02:01", "A*01:01", "A*02:01", "A*02:01"),
#'   B_1 = c("B*08:01", "B*08:01", "B*44:02", "B*44:02"),
#'   B_2 = c("B*44:02", "B*08:01", "B*44:02", "B*44:02")
#' ))
#' hlaLD(geno, loci = c("A", "B"), verbose = FALSE)
#' hlaLD(geno, loci = c("A", "B"), detail = TRUE, verbose = FALSE)
#'
#' @export
hlaLD <- function(x, ...) {
  UseMethod("hlaLD")
}

#' @rdname hlaLD
#' @export
hlaLD.hla_genotype <- function(x, loci = NULL, at_resolution = NULL,
                               detail = FALSE, min_freq = 0,
                               verbose = TRUE, ...) {
  loci <- .popgenLoci(x, loci)
  if (length(loci) < 2L) {
    stop("Linkage disequilibrium needs at least two loci; got ",
         length(loci), ".", call. = FALSE)
  }
  combos <- utils::combn(loci, 2L, simplify = FALSE)
  rows <- lapply(combos, function(pair) {
    hap <- hlaHaplotypes(x, loci = pair, at_resolution = at_resolution,
                         verbose = FALSE)
    .ldFromHaplotypes(hap, pair, detail, min_freq)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- if (detail) .emptyLdDetail() else .emptyLd()
  }
  rownames(out) <- NULL
  if (verbose) {
    message("Scored ", length(combos), " locus pair(s).")
  }
  out
}

#' @rdname hlaLD
#' @export
hlaLD.hla_pairs <- function(x, ...) {
  hlaLD(x$genotypes, ...)
}

#' @keywords internal
#' @noRd
.emptyLd <- function() {
  data.frame(locus_1 = character(0), locus_2 = character(0),
             n_samples = integer(0), n_haplotypes = integer(0),
             wn = numeric(0), dprime = numeric(0), chisq = numeric(0),
             df = integer(0), p_value = numeric(0), stringsAsFactors = FALSE)
}

#' @keywords internal
#' @noRd
.emptyLdDetail <- function() {
  data.frame(locus_1 = character(0), allele_1 = character(0),
             locus_2 = character(0), allele_2 = character(0),
             frequency = numeric(0), expected = numeric(0), d = numeric(0),
             dprime = numeric(0), r2 = numeric(0), stringsAsFactors = FALSE)
}

#' LD measures from an estimated haplotype table
#'
#' @description
#' Works over the complete grid of allele combinations, not only the
#' haplotypes that were observed. A combination estimated at zero is not
#' missing data: it is a haplotype that should have occurred and did not,
#' which is exactly where negative disequilibrium lives. Summing the
#' chi-square over observed haplotypes alone would discard that and understate
#' every measure here.
#'
#' @param hap An [hlaHaplotypes()] result.
#' @param pair The two locus names.
#' @param detail Per-haplotype or per-locus-pair output.
#' @param min_freq Frequency floor for the detailed output.
#' @return A data.frame.
#' @keywords internal
#' @noRd
.ldFromHaplotypes <- function(hap, pair, detail, min_freq) {
  n_samp <- attr(hap, "n_samples")
  if (is.null(n_samp)) n_samp <- 0L
  if (nrow(hap) == 0L) {
    return(if (detail) .emptyLdDetail() else
      data.frame(locus_1 = pair[1L], locus_2 = pair[2L],
                 n_samples = n_samp, n_haplotypes = 0L, wn = NA_real_,
                 dprime = NA_real_, chisq = NA_real_, df = NA_integer_,
                 p_value = NA_real_, stringsAsFactors = FALSE))
  }
  p <- tapply(hap$frequency, hap$allele_1, sum)
  q <- tapply(hap$frequency, hap$allele_2, sum)
  grid <- expand.grid(allele_1 = names(p), allele_2 = names(q),
                      KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  freq <- hap$frequency[match(paste(grid$allele_1, grid$allele_2, sep = "\r"),
                              paste(hap$allele_1, hap$allele_2, sep = "\r"))]
  freq[is.na(freq)] <- 0
  pi_ <- as.numeric(p[grid$allele_1])
  qj <- as.numeric(q[grid$allele_2])
  expected <- pi_ * qj
  d <- freq - expected
  # D' needs the sign-dependent maximum: how far D could have gone before a
  # haplotype frequency went negative or a marginal was exceeded.
  dmax <- ifelse(d >= 0,
                 pmin(pi_ * (1 - qj), (1 - pi_) * qj),
                 pmin(pi_ * qj, (1 - pi_) * (1 - qj)))
  dprime_ij <- ifelse(dmax > 0, d / dmax, 0)
  r2_ij <- ifelse(pi_ > 0 & pi_ < 1 & qj > 0 & qj < 1,
                  d^2 / (pi_ * (1 - pi_) * qj * (1 - qj)), NA_real_)

  if (detail) {
    out <- data.frame(
      locus_1 = pair[1L], allele_1 = grid$allele_1,
      locus_2 = pair[2L], allele_2 = grid$allele_2,
      frequency = freq, expected = expected, d = d,
      dprime = dprime_ij, r2 = r2_ij, stringsAsFactors = FALSE
    )
    out <- out[out$frequency >= min_freq, , drop = FALSE]
    return(out[order(-out$frequency, out$allele_1, out$allele_2), ,
               drop = FALSE])
  }

  k <- length(p)
  m <- length(q)
  # The normalised chi-square: between 0 and min(k, m) - 1.
  x2n <- sum(d[expected > 0]^2 / expected[expected > 0])
  wn <- if (min(k, m) > 1L) sqrt(x2n / (min(k, m) - 1L)) else NA_real_
  # Hedrick's multi-allelic D': the allele-pair values weighted by the
  # marginals, so a rare haplotype in strong disequilibrium cannot dominate.
  dprime <- sum(expected * abs(dprime_ij))
  chisq <- 2 * n_samp * x2n
  df <- (k - 1L) * (m - 1L)
  data.frame(
    locus_1 = pair[1L], locus_2 = pair[2L],
    n_samples = n_samp, n_haplotypes = sum(freq > 0),
    wn = wn, dprime = dprime, chisq = chisq, df = as.integer(df),
    p_value = if (df > 0L) stats::pchisq(chisq, df, lower.tail = FALSE) else
      NA_real_,
    stringsAsFactors = FALSE
  )
}

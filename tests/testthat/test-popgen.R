# tests/testthat/test-popgen.R
#
# All offline: these work from the calls table, not from sequences, so no IMGT
# fixture is needed. Every expected number below is either counted by hand or
# derived from a closed form.

# ---------------------------------------------------------------------------
# alleleFrequency()
# ---------------------------------------------------------------------------

.freqGeno <- function() {
  hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01", "A*02:01", "A*03:01"),
    A_2 = c("A*02:01", "A*02:01", "A*03:01", "A*03:01")
  ))
}

test_that("alleleFrequency counts chromosomes and orders by frequency", {
  out <- alleleFrequency(.freqGeno(), verbose = FALSE)
  expect_identical(
    colnames(out),
    c("locus", "allele", "count", "n_chromosomes", "frequency",
      "conf_low", "conf_high")
  )
  # 8 chromosomes: A*02:01 x4, A*03:01 x3, A*01:01 x1.
  expect_identical(out$allele, c("A*02:01", "A*03:01", "A*01:01"))
  expect_identical(out$count, c(4L, 3L, 1L))
  expect_true(all(out$n_chromosomes == 8L))
  expect_equal(out$frequency, c(0.5, 0.375, 0.125))
  expect_equal(sum(out$frequency), 1)
})

test_that("the confidence interval is Wilson, so it stays inside [0, 1]", {
  out <- alleleFrequency(.freqGeno(), verbose = FALSE)
  expect_true(all(out$conf_low >= 0))
  expect_true(all(out$conf_high <= 1))
  expect_true(all(out$conf_low < out$frequency))
  expect_true(all(out$conf_high > out$frequency))

  # A Wald interval on 1 of 400 runs below zero; Wilson cannot.
  ci <- deepMatchR:::.wilsonInterval(1L, 400L)
  expect_true(ci[1L] > 0)
  expect_equal(unname(ci[1L, ]),
               c(0.00044176, 0.01402290), tolerance = 1e-6)
  expect_true(ci[1L, "lower"] < 1 / 400 && 1 / 400 < ci[1L, "upper"])

  # Narrower coverage gives a narrower interval.
  wide <- alleleFrequency(.freqGeno(), conf_level = 0.99, verbose = FALSE)
  expect_true(all(wide$conf_high >= out$conf_high))
})

test_that("the denominator is chromosomes observed, not twice the samples", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01", "A*02:01"),
    A_2 = c("A*02:01", NA, NA)
  ))
  out <- alleleFrequency(geno, verbose = FALSE)
  # Four resolved calls, not six: the two unreported slots are not counted as
  # anything, in either the numerator or the denominator.
  expect_true(all(out$n_chromosomes == 4L))
  expect_identical(out$count[out$allele == "A*02:01"], 3L)
})

test_that("calls that name a set of alleles are not counted", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A2", "A*01:01/A*01:02"),
    A_2 = c("A*02:01", "A*02:01", "A*02:01")
  ))
  out <- alleleFrequency(geno, verbose = FALSE)
  # The serologic call and the ambiguity string resolve to no single allele,
  # so four calls remain.
  expect_true(all(out$n_chromosomes == 4L))
  expect_identical(sum(out$count), 4L)
})

test_that("alleleFrequency honours at_resolution, min_count and loci", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*02:01", "A*02:05", "A*01:01"),
    A_2 = c("A*02:01", "A*02:01", "A*01:01"),
    B_1 = c("B*07:02", "B*07:02", "B*08:01"),
    B_2 = c("B*07:02", "B*07:02", "B*08:01")
  ))
  coarse <- alleleFrequency(geno, loci = "A", at_resolution = 1L,
                            verbose = FALSE)
  expect_identical(coarse$allele, c("A*02", "A*01"))
  expect_identical(coarse$count, c(4L, 2L))

  rare_dropped <- alleleFrequency(geno, loci = "A", min_count = 2L,
                                  verbose = FALSE)
  expect_false("A*02:05" %in% rare_dropped$allele)

  expect_identical(unique(alleleFrequency(geno, loci = "B",
                                          verbose = FALSE)$locus), "B")
  expect_error(alleleFrequency(geno, loci = "DRB1"), "not on this object")
})

test_that("alleleFrequency validates conf_level and handles an empty locus", {
  expect_error(alleleFrequency(.freqGeno(), conf_level = 1),
               "strictly between 0 and 1")
  geno <- hlaGeno(data.frame(A_1 = NA_character_, A_2 = NA_character_))
  out <- alleleFrequency(geno, verbose = FALSE)
  expect_identical(nrow(out), 0L)
  expect_identical(colnames(out), colnames(deepMatchR:::.emptyFrequency()))
})

test_that("alleleFrequency works on a pairs object", {
  geno <- .freqGeno()
  pairs <- pairHLA(geno, recipient = "sample1", donor = "sample2",
                   verbose = FALSE)
  expect_identical(alleleFrequency(pairs, verbose = FALSE),
                   alleleFrequency(geno, verbose = FALSE))
})

# ---------------------------------------------------------------------------
# Levene's conditional probability
# ---------------------------------------------------------------------------

test_that("Levene's formula gives probabilities that sum to one", {
  # Two samples, alleles A and B with two copies each. Only two arrays are
  # possible: both heterozygous, or one AA and one BB.
  both_het <- deepMatchR:::.leveneLogProb(geno_counts = 2L,
                                          allele_counts = c(2L, 2L),
                                          n_het = 2L)
  two_homs <- deepMatchR:::.leveneLogProb(geno_counts = c(1L, 1L),
                                          allele_counts = c(2L, 2L),
                                          n_het = 0L)
  expect_equal(exp(both_het), 2 / 3)
  expect_equal(exp(two_homs), 1 / 3)
  expect_equal(exp(both_het) + exp(two_homs), 1)
})

test_that(".arraySummary counts genotype classes and heterozygotes", {
  s <- deepMatchR:::.arraySummary(c("a", "b", "a", "a"),
                                  c("b", "a", "a", "b"))
  # a/b three times (slot order does not matter) and a/a once.
  expect_identical(sort(s$geno), c(1L, 3L))
  expect_identical(s$n_het, 3L)
})

# ---------------------------------------------------------------------------
# hweTest()
# ---------------------------------------------------------------------------

test_that("a cohort built to Hardy-Weinberg proportions is not rejected", {
  # Allele frequency 0.5 each, so 25% AA, 50% AB, 25% BB.
  n <- 100L
  df <- data.frame(
    A_1 = c(rep("A*01:01", 25), rep("A*01:01", 50), rep("A*02:01", 25)),
    A_2 = c(rep("A*01:01", 25), rep("A*02:01", 50), rep("A*02:01", 25))
  )
  out <- hweTest(hlaGeno(df), n_sim = 2000L, seed = 1L, verbose = FALSE)
  expect_identical(out$n_samples, n)
  expect_identical(out$n_alleles, 2L)
  expect_equal(out$obs_het, 0.5)
  expect_gt(out$p_value, 0.05)
  # The exact test has no test statistic to report.
  expect_true(is.na(out$statistic))
  expect_true(is.na(out$df))
  expect_identical(out$method, "exact")
})

test_that("a cohort of nothing but homozygotes is rejected", {
  df <- data.frame(
    A_1 = c(rep("A*01:01", 50), rep("A*02:01", 50)),
    A_2 = c(rep("A*01:01", 50), rep("A*02:01", 50))
  )
  out <- hweTest(hlaGeno(df), n_sim = 2000L, seed = 1L, verbose = FALSE)
  expect_equal(out$obs_het, 0)
  expect_lt(out$p_value, 0.001)
})

test_that("an excess of heterozygotes is rejected too", {
  df <- data.frame(
    A_1 = rep("A*01:01", 100),
    A_2 = rep("A*02:01", 100)
  )
  out <- hweTest(hlaGeno(df), n_sim = 2000L, seed = 1L, verbose = FALSE)
  expect_equal(out$obs_het, 1)
  expect_lt(out$p_value, 0.001)
})

test_that("the Monte Carlo p-value is never zero and is reproducible", {
  df <- data.frame(
    A_1 = rep("A*01:01", 60),
    A_2 = rep("A*02:01", 60)
  )
  geno <- hlaGeno(df)
  out1 <- hweTest(geno, n_sim = 200L, seed = 7L, verbose = FALSE)
  out2 <- hweTest(geno, n_sim = 200L, seed = 7L, verbose = FALSE)
  expect_identical(out1$p_value, out2$p_value)
  expect_gt(out1$p_value, 0)
  expect_equal(out1$p_value, 1 / 201)
})

test_that("expected heterozygosity is Nei's unbiased estimator", {
  df <- data.frame(
    A_1 = c("A*01:01", "A*01:01", "A*02:01"),
    A_2 = c("A*02:01", "A*01:01", "A*02:01")
  )
  out <- hweTest(hlaGeno(df), n_sim = 200L, seed = 1L, verbose = FALSE)
  p <- c(3, 3) / 6
  expect_equal(out$exp_het, (6 / 5) * (1 - sum(p^2)))
  expect_equal(out$obs_het, 1 / 3)
})

test_that("the chi-square method reports its statistic and warns when sparse", {
  df <- data.frame(
    A_1 = c(rep("A*01:01", 25), rep("A*01:01", 50), rep("A*02:01", 25)),
    A_2 = c(rep("A*01:01", 25), rep("A*02:01", 50), rep("A*02:01", 25))
  )
  out <- hweTest(hlaGeno(df), method = "chisq", verbose = FALSE)
  expect_identical(out$method, "chisq")
  expect_identical(out$df, 1L)
  # Observed equals expected exactly, so the statistic is zero.
  expect_equal(out$statistic, 0)
  expect_equal(out$p_value, 1)

  # Many alleles in a small cohort: the approximation has broken down and the
  # function must say so rather than hand back a confident p-value.
  many <- data.frame(
    A_1 = paste0("A*", sprintf("%02d", 1:10), ":01"),
    A_2 = paste0("A*", sprintf("%02d", 11:20), ":01")
  )
  expect_message(hweTest(hlaGeno(many), method = "chisq"),
                 "chi-square approximation is not reliable")
})

test_that("hweTest uses only samples that have a full genotype", {
  df <- data.frame(
    A_1 = c("A*01:01", "A*01:01", "A*02:01", "A*01:01"),
    A_2 = c("A*02:01", "A*01:01", "A*02:01", NA)
  )
  out <- hweTest(hlaGeno(df), n_sim = 200L, seed = 1L, verbose = FALSE)
  expect_identical(out$n_samples, 3L)
})

test_that("a monomorphic locus has nothing to test", {
  geno <- hlaGeno(data.frame(A_1 = rep("A*01:01", 5),
                             A_2 = rep("A*01:01", 5)))
  out <- hweTest(geno, n_sim = 100L, seed = 1L, verbose = FALSE)
  expect_identical(out$n_alleles, 1L)
  expect_true(is.na(out$p_value))
  expect_equal(out$obs_het, 0)
})

test_that("hweTest returns one row per locus with the documented columns", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*02:01", "A*02:01"),
    B_1 = c("B*07:02", "B*08:01"), B_2 = c("B*08:01", "B*08:01")
  ))
  out <- hweTest(geno, n_sim = 100L, seed = 1L, verbose = FALSE)
  expect_identical(out$locus, c("A", "B"))
  expect_identical(
    colnames(out),
    c("locus", "n_samples", "n_alleles", "obs_het", "exp_het", "statistic",
      "df", "p_value", "method")
  )
  expect_identical(nrow(hweTest(hlaGeno(data.frame(A_1 = NA_character_)),
                                n_sim = 10L, verbose = FALSE)), 1L)
})

test_that("hweTest leaves the global random state alone", {
  set.seed(99)
  before <- .Random.seed
  hweTest(hlaGeno(data.frame(A_1 = c("A*01:01", "A*02:01"),
                             A_2 = c("A*02:01", "A*02:01"))),
          n_sim = 50L, seed = 3L, verbose = FALSE)
  expect_identical(.Random.seed, before)
})

# ---------------------------------------------------------------------------
# hlaHaplotypes()
# ---------------------------------------------------------------------------

.ldGeno <- function() {
  # Perfect linkage: A*01:01 only ever travels with B*08:01, A*02:01 only with
  # B*44:02. The first sample is the double heterozygote whose phase the EM
  # has to infer.
  hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*01:01", "A*02:01", "A*02:01"),
    A_2 = c("A*02:01", "A*01:01", "A*02:01", "A*02:01"),
    B_1 = c("B*08:01", "B*08:01", "B*44:02", "B*44:02"),
    B_2 = c("B*44:02", "B*08:01", "B*44:02", "B*44:02")
  ))
}

test_that("the EM recovers the haplotypes under perfect linkage", {
  out <- hlaHaplotypes(.ldGeno(), loci = c("A", "B"), verbose = FALSE)
  expect_identical(
    colnames(out),
    c("locus_1", "allele_1", "locus_2", "allele_2", "frequency")
  )
  # Only the two real haplotypes survive; the impossible ones are driven to
  # numerical zero and dropped.
  expect_identical(nrow(out), 2L)
  expect_identical(paste(out$allele_1, out$allele_2),
                   c("A*02:01 B*44:02", "A*01:01 B*08:01"))
  expect_equal(out$frequency, c(5 / 8, 3 / 8))
  expect_equal(sum(out$frequency), 1)
  expect_identical(attr(out, "n_samples"), 4L)
  expect_true(attr(out, "converged"))
})

test_that("the EM matches direct counting when phase is unambiguous", {
  # Every sample is homozygous at locus B, so each haplotype is determined and
  # the answer is a plain count -- the case where EM has to agree with
  # arithmetic.
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01", "A*01:01", "A*03:01"),
    A_2 = c("A*02:01", "A*02:01", "A*03:01", "A*03:01"),
    B_1 = c("B*07:02", "B*07:02", "B*08:01", "B*08:01"),
    B_2 = c("B*07:02", "B*07:02", "B*08:01", "B*08:01")
  ))
  out <- hlaHaplotypes(geno, loci = c("A", "B"), verbose = FALSE)
  key <- paste(out$allele_1, out$allele_2)
  f <- stats::setNames(out$frequency, key)
  # Eight chromosomes in total.
  expect_equal(unname(f["A*01:01 B*07:02"]), 1 / 8)
  expect_equal(unname(f["A*02:01 B*07:02"]), 3 / 8)
  expect_equal(unname(f["A*01:01 B*08:01"]), 1 / 8)
  expect_equal(unname(f["A*03:01 B*08:01"]), 3 / 8)
  expect_equal(sum(out$frequency), 1)
})

test_that("hlaHaplotypes needs exactly two loci and only full genotypes", {
  geno <- .ldGeno()
  expect_error(hlaHaplotypes(geno, loci = "A"), "exactly two loci")
  expect_error(hlaHaplotypes(geno, loci = c("A", "B", "A")),
               "exactly two loci")

  partial <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*01:01"), A_2 = c("A*02:01", NA),
    B_1 = c("B*08:01", "B*08:01"), B_2 = c("B*44:02", "B*44:02")
  ))
  out <- hlaHaplotypes(partial, loci = c("A", "B"), verbose = FALSE)
  expect_identical(attr(out, "n_samples"), 1L)
})

test_that("hlaHaplotypes reports what it did and honours min_freq", {
  geno <- .ldGeno()
  expect_message(hlaHaplotypes(geno, loci = c("A", "B")),
                 "Estimated 2 haplotype\\(s\\) from 4 fully typed sample")
  out <- hlaHaplotypes(geno, loci = c("A", "B"), min_freq = 0.5,
                       verbose = FALSE)
  expect_identical(nrow(out), 1L)
})

test_that("hlaHaplotypes on no shared samples is empty, not an error", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", NA), A_2 = c("A*02:01", NA),
    B_1 = c(NA, "B*08:01"), B_2 = c(NA, "B*44:02")
  ))
  out <- hlaHaplotypes(geno, loci = c("A", "B"), verbose = FALSE)
  expect_identical(nrow(out), 0L)
  expect_identical(attr(out, "n_samples"), 0L)
})

# ---------------------------------------------------------------------------
# hlaLD()
# ---------------------------------------------------------------------------

test_that("perfect linkage gives wn and dprime of one", {
  out <- hlaLD(.ldGeno(), loci = c("A", "B"), verbose = FALSE)
  expect_identical(
    colnames(out),
    c("locus_1", "locus_2", "n_samples", "n_haplotypes", "wn", "dprime",
      "chisq", "df", "p_value")
  )
  expect_identical(nrow(out), 1L)
  expect_equal(out$wn, 1)
  expect_equal(out$dprime, 1)
  expect_identical(out$df, 1L)
  # Two haplotypes actually occur, though all four combinations are scored.
  expect_identical(out$n_haplotypes, 2L)
})

test_that("independent loci give wn and dprime of zero", {
  # Four fully homozygous individuals covering every combination: phase is
  # determined, all four haplotypes are at 0.25 and both marginals at 0.5, so
  # D is exactly 0 everywhere.
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*01:01", "A*02:01", "A*02:01"),
    A_2 = c("A*01:01", "A*01:01", "A*02:01", "A*02:01"),
    B_1 = c("B*08:01", "B*44:02", "B*08:01", "B*44:02"),
    B_2 = c("B*08:01", "B*44:02", "B*08:01", "B*44:02")
  ))
  out <- hlaLD(geno, loci = c("A", "B"), verbose = FALSE)
  expect_equal(out$wn, 0)
  expect_equal(out$dprime, 0)
  expect_equal(out$chisq, 0)
  expect_equal(out$p_value, 1)
})

test_that("the detailed output gives per-haplotype D, D' and r-squared", {
  out <- hlaLD(.ldGeno(), loci = c("A", "B"), detail = TRUE, verbose = FALSE)
  expect_identical(
    colnames(out),
    c("locus_1", "allele_1", "locus_2", "allele_2", "frequency", "expected",
      "d", "dprime", "r2")
  )
  # Under perfect linkage every observed haplotype is at |D'| = 1 and r2 = 1.
  expect_true(all(abs(out$dprime) == 1))
  expect_true(all(abs(out$r2 - 1) < 1e-8))
  # D is the haplotype frequency minus the product of the marginals.
  expect_equal(out$d, out$frequency - out$expected)
})

test_that("hlaLD scores every locus pair and needs at least two loci", {
  geno <- hlaGeno(data.frame(
    A_1 = "A*01:01", A_2 = "A*02:01",
    B_1 = "B*07:02", B_2 = "B*08:01",
    C_1 = "C*07:01", C_2 = "C*07:02"
  ))
  out <- hlaLD(geno, verbose = FALSE)
  expect_identical(nrow(out), 3L)
  expect_identical(paste(out$locus_1, out$locus_2),
                   c("A B", "A C", "B C"))
  expect_error(hlaLD(geno, loci = "A"), "at least two loci")
})

test_that("hlaLD is empty rather than wrong when nothing is comparable", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", NA), A_2 = c("A*02:01", NA),
    B_1 = c(NA, "B*08:01"), B_2 = c(NA, "B*44:02")
  ))
  out <- hlaLD(geno, loci = c("A", "B"), verbose = FALSE)
  expect_identical(nrow(out), 1L)
  expect_identical(out$n_haplotypes, 0L)
  expect_true(is.na(out$wn))
  detail <- hlaLD(geno, loci = c("A", "B"), detail = TRUE, verbose = FALSE)
  expect_identical(nrow(detail), 0L)
  expect_identical(colnames(detail), colnames(deepMatchR:::.emptyLdDetail()))
})

test_that("hlaLD works on a pairs object", {
  geno <- .ldGeno()
  pairs <- pairHLA(geno, recipient = c("sample1", "sample2"),
                   donor = c("sample3", "sample4"), verbose = FALSE)
  expect_identical(hlaLD(pairs, loci = c("A", "B"), verbose = FALSE),
                   hlaLD(geno, loci = c("A", "B"), verbose = FALSE))
})

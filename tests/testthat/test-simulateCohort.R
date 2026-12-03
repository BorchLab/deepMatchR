# tests/testthat/test-simulateCohort.R
#
# The simulator exists to be a network-free, PHI-free fixture for the rest of
# the package, so these tests check the two things that would make it useless
# for that: that it is reproducible, and that what it emits is a structurally
# valid genotype the other verbs accept.

two_allele_freq <- function() {
  data.frame(
    locus  = c("A", "A"),
    allele = c("A*01:01", "A*02:01"),
    freq   = c(0.5, 0.5),
    stringsAsFactors = FALSE
  )
}

# --- shape of the output -----------------------------------------------------

test_that("simulateCohort returns a valid genotype with the requested panel", {
  g <- simulateCohort(n = 6, seed = 1, verbose = FALSE)
  expect_s3_class(g, "hla_genotype")
  expect_true(validateHlaGeno(g))
  expect_identical(hlaLoci(g), c("A", "B", "C", "DRB1", "DQB1"))
  expect_length(hlaSamples(g), 6L)
  expect_identical(hlaSamples(g), sprintf("sim%02d", 1:6))
  # two copies per locus, nothing missing by default
  expect_identical(nrow(hlaCalls(g)), 6L * 5L * 2L)
  expect_true(all(hlaCalls(g)$call_type == "allele"))
  expect_true(all(copyNumber(g) == 2L))
})

test_that("every simulated allele is a real two-field allele at its locus", {
  g <- simulateCohort(n = 10, seed = 11, verbose = FALSE)
  dt <- hlaCalls(g)
  expect_true(all(grepl("^[A-Z0-9]+\\*[0-9]+:[0-9]+$", dt$allele)))
  expect_identical(sub("\\*.*$", "", dt$allele), dt$locus)
  expect_true(all(dt$resolution == 2L))
})

test_that("locus names are accepted in the forms a user would type", {
  a <- simulateCohort(n = 2, loci = c("HLA-A", "hla_b"), seed = 1,
                      verbose = FALSE)
  expect_identical(hlaLoci(a), c("A", "B"))
  # and duplicates collapse rather than doubling the panel
  b <- simulateCohort(n = 2, loci = c("A", "A", "HLA-A"), seed = 1,
                      verbose = FALSE)
  expect_identical(hlaLoci(b), "A")
})

# --- reproducibility ---------------------------------------------------------

test_that("a seed makes the cohort reproducible, and different seeds differ", {
  one <- simulateCohort(n = 6, seed = 1, verbose = FALSE)
  two <- simulateCohort(n = 6, seed = 1, verbose = FALSE)
  expect_identical(hlaAlleles(one), hlaAlleles(two))

  other <- simulateCohort(n = 6, seed = 2, verbose = FALSE)
  expect_false(identical(hlaAlleles(one), hlaAlleles(other)))
})

test_that("seeding the cohort does not disturb the caller's random stream", {
  # the whole point of restoring .Random.seed: a seeded fixture inside a
  # simulation must not shift the simulation
  set.seed(99)
  expected <- stats::runif(3)

  set.seed(99)
  invisible(simulateCohort(n = 3, seed = 1, verbose = FALSE))
  got <- stats::runif(3)

  expect_equal(got, expected)
})

test_that("without a seed the caller's stream drives the draw", {
  set.seed(7)
  one <- hlaAlleles(simulateCohort(n = 4, loci = "A", verbose = FALSE))
  set.seed(7)
  two <- hlaAlleles(simulateCohort(n = 4, loci = "A", verbose = FALSE))
  expect_identical(one, two)
})

test_that("a bad seed is rejected", {
  expect_error(simulateCohort(n = 2, seed = "one", verbose = FALSE),
               "'seed' must be a single number")
  expect_error(simulateCohort(n = 2, seed = c(1, 2), verbose = FALSE),
               "'seed' must be a single number")
})

# --- Hardy-Weinberg ----------------------------------------------------------

test_that("the two copies are drawn independently, giving Hardy-Weinberg", {
  # p = q = 0.5 predicts 25% / 50% / 25%; 600 individuals is enough to see it
  g <- simulateCohort(n = 600, loci = "A", frequencies = two_allele_freq(),
                      seed = 42, verbose = FALSE)
  al <- hlaAlleles(g)
  hom1 <- sum(al[, 1] == "A*01:01" & al[, 2] == "A*01:01")
  hom2 <- sum(al[, 1] == "A*02:01" & al[, 2] == "A*02:01")
  het  <- 600L - hom1 - hom2

  expect_equal(hom1 / 600, 0.25, tolerance = 0.06)
  expect_equal(hom2 / 600, 0.25, tolerance = 0.06)
  expect_equal(het / 600, 0.50, tolerance = 0.06)
  # homozygotes are produced by the sampling, not inserted
  expect_true(any(isHomozygous(g)[, "A"]))
})

test_that("a zero frequency allele is never drawn", {
  freq <- two_allele_freq()
  freq$freq <- c(1, 0)
  g <- simulateCohort(n = 50, loci = "A", frequencies = freq, seed = 1,
                      verbose = FALSE)
  expect_setequal(unique(as.vector(hlaAlleles(g))), "A*01:01")
})

# --- DRB3/4/5 ----------------------------------------------------------------

test_that("DRB3/4/5 copy number follows the DRB1 haplotype groups", {
  g <- simulateCohort(n = 40, loci = c("DRB1", "DRB3", "DRB4", "DRB5"),
                      seed = 4, verbose = FALSE)
  wide <- g$data
  group <- function(col) sub("^DRB1\\*(\\d\\d).*$", "\\1", wide[[col]])
  groups <- cbind(group("DRB1_1"), group("DRB1_2"))

  cn <- copyNumber(g)
  for (gene in c("DRB3", "DRB4", "DRB5")) {
    expected <- rowSums(
      matrix(groups %in% deepMatchR:::.DRB1_SECONDARY[[gene]], nrow = nrow(groups))
    )
    expect_identical(as.integer(cn[, gene]), as.integer(expected),
                     info = gene)
  }
  # DRB1 itself is always two copies
  expect_true(all(cn[, "DRB1"] == 2L))
})

test_that("a secondary DRB gene with no copies is absent, not untyped", {
  g <- simulateCohort(n = 30, loci = c("DRB1", "DRB4"), seed = 4,
                      verbose = FALSE)
  dt <- hlaCalls(g)
  drb4 <- dt[dt$locus == "DRB4", ]
  expect_true(any(drb4$call_type == "absent"))
  expect_false(any(drb4$call_type == "untyped"))
  expect_true(all(is.na(drb4$allele[drb4$call_type == "absent"])))
  # the three states are what the long schema exists to distinguish
  expect_true(all(copyNumber(g)[, "DRB4"] %in% 0:2))
})

test_that("DRB3/4/5 cannot be simulated without DRB1", {
  expect_error(simulateCohort(n = 2, loci = c("A", "DRB3"), verbose = FALSE),
               "needs 'DRB1' in 'loci'")
  expect_error(simulateCohort(n = 2, loci = c("DRB4", "DRB5"), verbose = FALSE),
               "DRB4/DRB5")
})

# --- degraded typing ---------------------------------------------------------

test_that("missing_rate produces untyped calls and ambiguity_rate produces lists", {
  g <- simulateCohort(n = 60, missing_rate = 0.2, ambiguity_rate = 0.2,
                      seed = 3, verbose = FALSE)
  tab <- table(hlaCalls(g)$call_type)
  expect_true(tab[["untyped"]] > 0L)
  expect_true(tab[["ambiguity_list"]] > 0L)
  expect_true(tab[["allele"]] > 0L)
  # ambiguity is reported as such
  expect_true(any(isAmbiguous(g), na.rm = TRUE))
  # and the candidates are real alleles at the right locus
  amb <- hlaCalls(g)[hlaCalls(g)$call_type == "ambiguity_list", ]
  cand <- unlist(amb$candidates)
  expect_true(all(grepl("^[A-Z0-9]+\\*[0-9]+:[0-9]+$", cand)))
})

test_that("rates of zero leave the typing complete", {
  g <- simulateCohort(n = 20, seed = 5, verbose = FALSE)
  expect_true(all(hlaCalls(g)$call_type == "allele"))
})

test_that("degrading never overwrites a gene known to be absent", {
  # an absence is a result; it is not a slot waiting to be filled
  g <- simulateCohort(n = 60, loci = c("DRB1", "DRB4"), missing_rate = 0.5,
                      ambiguity_rate = 0.5, seed = 8, verbose = FALSE)
  dt <- hlaCalls(g)
  drb4 <- dt[dt$locus == "DRB4", ]
  expect_true(any(drb4$call_type == "absent"))
  # every absent row still carries the sentinel verbatim
  expect_true(all(grepl("^DRBX\\*N+$", drb4$allele_raw[drb4$call_type == "absent"])))
})

# --- return modes ------------------------------------------------------------

test_that("return = 'data.frame' gives a wide table with sample ids", {
  df <- simulateCohort(n = 3, loci = c("A", "B"), seed = 7,
                       return = "data.frame", verbose = FALSE)
  expect_s3_class(df, "data.frame")
  expect_identical(colnames(df),
                   c("sample_id", "A_1", "A_2", "B_1", "B_2"))
  expect_identical(nrow(df), 3L)
  # and it round-trips back into an object
  expect_identical(hlaSamples(hlaGeno(df)), df$sample_id)
})

test_that("return = 'pairs' pairs the individuals off", {
  p <- simulateCohort(n = 6, loci = c("A", "B"), seed = 2, return = "pairs",
                      verbose = FALSE)
  expect_s3_class(p, "hla_pairs")
  expect_identical(length(p), 3L)
  expect_length(hlaSamples(p), 6L)
  tab <- hlaPairs(p)
  expect_identical(unique(tab$relationship), "unrelated")
  # no individual is used twice
  expect_length(unique(c(tab$recipient_id, tab$donor_id)), 6L)
})

test_that("an odd cohort leaves one individual unpaired, and says so", {
  expect_message(
    p <- simulateCohort(n = 5, loci = "A", seed = 2, return = "pairs"),
    "left unpaired"
  )
  expect_identical(length(p), 2L)
})

test_that("pairs need at least two individuals", {
  expect_error(simulateCohort(n = 1, return = "pairs", verbose = FALSE),
               "at least 2 to return pairs")
})

# --- the fixture property ----------------------------------------------------

test_that("a simulated cohort is scorable by the eplet verbs with no network", {
  # the reason the default universe is drawn from deepMatchR_eplets
  p <- simulateCohort(n = 4, loci = c("A", "B"), seed = 2, return = "pairs",
                      verbose = FALSE)
  out <- matchLoad(p, metric = "eplet", verbose = FALSE)
  expect_s3_class(out, "data.frame")
  expect_identical(nrow(out), 4L)              # 2 pairs x 2 loci
  expect_true(all(is.finite(out$value)))
  expect_true(all(out$value >= 0))

  # and the single-pair entry point agrees on the same two individuals
  geno <- simulateCohort(n = 4, loci = c("A", "B"), seed = 2, verbose = FALSE)
  first <- out[out$pair_id == out$pair_id[1], ]
  expect_equal(
    sum(first$value),
    as.numeric(calculateEpletLoad(geno[first$recipient_id[1]],
                                  geno[first$donor_id[1]]))
  )
})

# --- user-supplied frequencies ----------------------------------------------

test_that("user frequencies are used verbatim, in either accepted form", {
  from_df <- simulateCohort(n = 8, loci = "A", frequencies = two_allele_freq(),
                            seed = 5, verbose = FALSE)
  expect_true(all(as.vector(hlaAlleles(from_df)) %in%
                    c("A*01:01", "A*02:01")))

  from_list <- simulateCohort(
    n = 8, loci = "A",
    frequencies = list(A = c("A*01:01" = 1, "A*02:01" = 1)),
    seed = 5, verbose = FALSE)
  expect_identical(hlaAlleles(from_df), hlaAlleles(from_list))
})

test_that("frequencies need not sum to one", {
  freq <- two_allele_freq()
  freq$freq <- c(70, 30)
  g <- simulateCohort(n = 5, loci = "A", frequencies = freq, seed = 1,
                      verbose = FALSE)
  expect_s3_class(g, "hla_genotype")
})

test_that("a frequency column is optional and means uniform", {
  freq <- two_allele_freq()[, c("locus", "allele")]
  g <- simulateCohort(n = 40, loci = "A", frequencies = freq, seed = 1,
                      verbose = FALSE)
  expect_setequal(unique(as.vector(hlaAlleles(g))),
                  c("A*01:01", "A*02:01"))
})

test_that("bad frequency tables are rejected with a message that names the fault", {
  expect_error(
    simulateCohort(n = 2, loci = "A", frequencies = data.frame(x = 1),
                   verbose = FALSE),
    "needs 'locus' and 'allele' columns")
  expect_error(
    simulateCohort(n = 2, loci = c("A", "B"), frequencies = two_allele_freq(),
                   verbose = FALSE),
    "no entry for B")
  expect_error(
    simulateCohort(n = 2, loci = "A",
                   frequencies = list(A = c("B*07:02" = 1)), verbose = FALSE),
    "not at locus A")
  expect_error(
    simulateCohort(n = 2, loci = "A",
                   frequencies = list(A = c("A*01:01" = -1)), verbose = FALSE),
    "must be non-negative")
  expect_error(
    simulateCohort(n = 2, loci = "A",
                   frequencies = list(A = c("A*01:01" = 0)), verbose = FALSE),
    "not all zero")
  expect_error(
    simulateCohort(n = 2, loci = "A", frequencies = list(A = 1),
                   verbose = FALSE),
    "named numeric vector")
  expect_error(
    simulateCohort(n = 2, loci = "A", frequencies = list(c("A*01:01" = 1)),
                   verbose = FALSE),
    "named list")
})

test_that("a locus outside the default universe says to supply frequencies", {
  expect_error(simulateCohort(n = 2, loci = "MICA", verbose = FALSE),
               "No alleles are available for MICA")
  expect_error(simulateCohort(n = 2, loci = "MICA", verbose = FALSE),
               "supply 'frequencies'")
})

# --- provenance --------------------------------------------------------------

test_that("the genotype records what it was drawn from", {
  g <- simulateCohort(n = 4, loci = "A", seed = 13, verbose = FALSE)
  p <- g$provenance
  expect_identical(p$loader, "simulateCohort")
  expect_identical(p$seed, 13)
  expect_named(p$frequencies, "A")
  expect_true(all(as.vector(hlaAlleles(g)) %in% names(p$frequencies$A)))
  expect_equal(sum(p$frequencies$A), 1)
  expect_true(all(typingResolution(g) == 2L))
  expect_identical(g$typing$resolution, 2L)
  expect_identical(g$typing$method, "simulated")
})

# --- argument validation -----------------------------------------------------

test_that("the arguments are validated before anything is drawn", {
  expect_error(simulateCohort(n = 0, verbose = FALSE), "'n' must be a single")
  expect_error(simulateCohort(n = 2.5, verbose = FALSE), "'n' must be a single")
  expect_error(simulateCohort(n = 2, n_alleles = 0, verbose = FALSE),
               "'n_alleles' must be a single")
  expect_error(simulateCohort(n = 2, missing_rate = 1.5, verbose = FALSE),
               "'missing_rate' must be a single number between 0 and 1")
  expect_error(simulateCohort(n = 2, ambiguity_rate = -0.1, verbose = FALSE),
               "'ambiguity_rate' must be a single number between 0 and 1")
  expect_error(simulateCohort(n = 2, shape = -1, verbose = FALSE),
               "'shape' must be a single non-negative")
  expect_error(simulateCohort(n = 2, loci = character(0), verbose = FALSE),
               "non-empty character vector")
  expect_error(simulateCohort(n = 2, loci = 1:2, verbose = FALSE),
               "non-empty character vector")
})

test_that("verbose reports the draw and the honesty caveat", {
  expect_message(simulateCohort(n = 2, loci = "A", seed = 1),
                 "not population-realistic")
  expect_message(simulateCohort(n = 2, loci = "A", seed = 1),
                 "Simulated 2 individuals at 1 locus")
  expect_message(simulateCohort(n = 1, loci = "A", seed = 1),
                 "Simulated 1 individual at 1 locus")
  # user frequencies make no claim, so no caveat
  expect_message(
    simulateCohort(n = 2, loci = "A", frequencies = two_allele_freq(), seed = 1),
    "Simulated 2 individuals")
})

# --- helpers -----------------------------------------------------------------

test_that(".zipfWeights is a skewed distribution that sums to one", {
  w <- deepMatchR:::.zipfWeights(10, 1)
  expect_length(w, 10L)
  expect_equal(sum(w), 1)
  expect_true(all(diff(w) < 0))
  expect_equal(w[1] / w[2], 2)            # Zipf: first is twice the second
  expect_equal(w[1] / w[10], 10)

  flat <- deepMatchR:::.zipfWeights(10, 0)
  expect_equal(flat, rep(0.1, 10))        # shape 0 is uniform
})

test_that(".establishedFirst prefers short second fields but never starves the pool", {
  pool <- c("A*02:01", "A*02:05", "A*02:604", "A*02:1001")
  expect_identical(deepMatchR:::.establishedFirst(pool, 2),
                   c("A*02:01", "A*02:05"))
  # not enough short ones to fill the request: use everything
  expect_identical(deepMatchR:::.establishedFirst(pool, 4), pool)
})

test_that(".drb1Group reads the group off a DRB1 allele and nothing else", {
  expect_identical(deepMatchR:::.drb1Group(c("DRB1*15:01", "DRB1*04:01")),
                   c("15", "04"))
  expect_identical(deepMatchR:::.drb1Group("DRB1*03:01"), "03")
  # a non-DRB1 call has no group, and must not accidentally match one
  expect_false(deepMatchR:::.drb1Group("A*01:01") %in%
                 unlist(deepMatchR:::.DRB1_SECONDARY))
})

test_that("the DR haplotype groups are disjoint and cover the known carriers", {
  grp <- deepMatchR:::.DRB1_SECONDARY
  expect_named(grp, c("DRB5", "DRB3", "DRB4"))
  all_groups <- unlist(grp, use.names = FALSE)
  expect_identical(anyDuplicated(all_groups), 0L)
  # DRB1*01, *08 and *10 carry no secondary DRB gene
  expect_false(any(c("01", "08", "10") %in% all_groups))
})

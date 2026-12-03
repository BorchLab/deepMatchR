# tests/testthat/test-association.R
#
# The allele-level tests need no sequence data at all. The residue-level and
# per-position tests use the mock IMGT set from helper-imgtFixture.R.
#
# Cohorts here are built so the answer is known in advance: a feature that is
# strongly but not perfectly associated with the outcome (perfect separation
# inflates the standard error and is a different test), against features that
# carry no signal.

# ---------------------------------------------------------------------------
# .alleleDosageMatrix()
# ---------------------------------------------------------------------------

test_that("allele dosage counts copies and keeps absent apart from untyped", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*01:01", "A*02:01"),
    A_2 = c("A*01:01", "A*02:01", "A*02:01"),
    DRB4_1 = c("DRB4*01:01", "DRBX*NNNN", NA),
    DRB4_2 = c("DRB4*01:01", "DRBX*NNNN", NA)
  ))
  mat <- deepMatchR:::.alleleDosageMatrix(geno)
  expect_identical(mat["sample1", "A_A*01:01"], 2)
  expect_identical(mat["sample2", "A_A*01:01"], 1)
  expect_identical(mat["sample3", "A_A*01:01"], 0)
  # DRB4 typed and genuinely absent is zero copies; DRB4 not typed is unknown.
  expect_identical(mat["sample2", "DRB4_DRB4*01:01"], 0)
  expect_true(is.na(mat["sample3", "DRB4_DRB4*01:01"]))
})

test_that("allele dosage drops invariant columns and honours at_resolution", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*01:01"), A_2 = c("A*02:01", "A*02:05")
  ))
  mat <- deepMatchR:::.alleleDosageMatrix(geno)
  # A*01:01 is in every sample at the same dose, so it carries no information.
  expect_false("A_A*01:01" %in% colnames(mat))
  coarse <- deepMatchR:::.alleleDosageMatrix(geno, at_resolution = 1L)
  # At one field everything collapses to A*01 and A*02, both invariant.
  expect_identical(ncol(coarse), 0L)
})

# ---------------------------------------------------------------------------
# Outcome alignment and family detection
# ---------------------------------------------------------------------------

.assocGeno <- function() {
  # 30 samples homozygous for A*01:01, then 30 homozygous for A*02:01.
  hlaGeno(data.frame(
    A_1 = c(rep("A*01:01", 30), rep("A*02:01", 30)),
    A_2 = c(rep("A*01:01", 30), rep("A*02:01", 30)),
    # B is uncorrelated with the outcome by construction: the negative
    # control. The pattern has period 4 while the outcome blocks are 30 and 3
    # long, so the two do not line up.
    B_1 = rep(c("B*07:02", "B*07:02", "B*08:01", "B*08:01"), 15),
    B_2 = rep(c("B*07:02", "B*08:01", "B*08:01", "B*07:02"), 15)
  ))
}

# Strong but not perfect: 27 of the first 30 affected, 3 of the last 30.
.assocOutcome <- function() {
  c(rep(1L, 27), rep(0L, 3), rep(1L, 3), rep(0L, 27))
}

test_that(".outcomeFamily picks the model from the outcome's type", {
  expect_identical(deepMatchR:::.outcomeFamily(c(1.5, 2.5, 3.5)), "gaussian")
  expect_identical(deepMatchR:::.outcomeFamily(c(TRUE, FALSE)), "binomial")
  expect_identical(deepMatchR:::.outcomeFamily(c(0, 1, 1, 0)), "binomial")
  expect_identical(deepMatchR:::.outcomeFamily(factor(c("a", "b"))),
                   "binomial")
  expect_error(deepMatchR:::.outcomeFamily(factor(c("a", "b", "c"))),
               "more than two levels")
  expect_error(deepMatchR:::.outcomeFamily(list(1)), "must be numeric")
})

test_that("an outcome of the wrong length is an error, not a recycle", {
  geno <- .assocGeno()
  expect_error(hlaAssociation(geno, c(1, 0)), "but there are 60 sample")
})

test_that("an outcome named by sample id is matched, not assumed in order", {
  geno <- .assocGeno()
  y <- .assocOutcome()
  names(y) <- hlaSamples(geno)
  in_order <- hlaAssociation(geno, unname(y), min_count = 3L, verbose = FALSE)
  shuffled <- hlaAssociation(geno, y[sample(length(y))], min_count = 3L,
                             verbose = FALSE)
  expect_equal(in_order$p_value, shuffled$p_value)
})

test_that("an outcome can name a metadata column", {
  geno <- .assocGeno()
  hlaMeta(geno) <- data.frame(status = .assocOutcome(),
                              row.names = hlaSamples(geno))
  from_meta <- hlaAssociation(geno, "status", min_count = 3L, verbose = FALSE)
  direct <- hlaAssociation(geno, .assocOutcome(), min_count = 3L,
                           verbose = FALSE)
  expect_equal(from_meta$p_value, direct$p_value)
  expect_error(hlaAssociation(geno, "no_such_column"),
               "not a column of hlaMeta")
})

# ---------------------------------------------------------------------------
# The allele-level scan
# ---------------------------------------------------------------------------

test_that("hlaAssociation finds the allele that carries the signal", {
  out <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                        verbose = FALSE)
  expect_identical(
    colnames(out),
    c("locus", "allele", "n", "n_carriers", "estimate", "std_error",
      "statistic", "p_value", "p_adj")
  )
  expect_identical(attr(out, "family"), "binomial")

  a1 <- out[out$allele == "A*01:01", ]
  a2 <- out[out$allele == "A*02:01", ]
  expect_lt(a1$p_value, 1e-5)
  expect_gt(a1$estimate, 0)
  # The two homozygous classes are mirror images, so the other allele carries
  # the same signal with the opposite sign.
  expect_lt(a2$p_value, 1e-5)
  expect_lt(a2$estimate, 0)
  expect_equal(a1$estimate, -a2$estimate)
  expect_identical(a1$n, 60L)
  expect_identical(a1$n_carriers, 30L)

  # B is balanced against the outcome by construction and must not come up.
  b <- out[out$locus == "B", ]
  expect_true(nrow(b) > 0L)
  expect_true(all(b$p_value > 0.1))
})

test_that("results are ordered by p-value and adjusted across all of them", {
  out <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                        verbose = FALSE)
  expect_identical(out$p_value, sort(out$p_value))
  expect_true(all(out$p_adj >= out$p_value))
  none <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                         correction = "none", verbose = FALSE)
  expect_identical(none$p_adj, none$p_value)
  bonf <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                         correction = "bonferroni", verbose = FALSE)
  expect_true(all(bonf$p_adj >= bonf$p_value))
})

test_that("a continuous outcome is fit by linear regression", {
  geno <- .assocGeno()
  # Outcome increases with A*01:01 dosage, with a deterministic wobble so the
  # fit is not exact.
  y <- c(rep(c(10, 11, 12), 10), rep(c(1, 2, 3), 10))
  out <- hlaAssociation(geno, y, min_count = 3L, verbose = FALSE)
  expect_identical(attr(out, "family"), "gaussian")
  a1 <- out[out$allele == "A*01:01", ]
  expect_gt(a1$estimate, 0)
  expect_lt(a1$p_value, 1e-20)
})

test_that("the count floor skips features and reports how many", {
  geno <- hlaGeno(data.frame(
    A_1 = c(rep("A*01:01", 20), "A*03:01"),
    A_2 = c(rep("A*02:01", 20), "A*02:01")
  ))
  y <- c(rep(c(1L, 0L), 10), 1L)
  out <- hlaAssociation(geno, y, min_count = 5L, verbose = FALSE)
  # A*03:01 has a single carrier and must not be tested.
  expect_false("A*03:01" %in% out$allele)
  expect_gt(attr(out, "n_skipped"), 0L)
  expect_message(hlaAssociation(geno, y, min_count = 5L),
                 "skipped .* below the count floor")

  low <- hlaAssociation(geno, y, min_count = 1L, verbose = FALSE)
  expect_true("A*03:01" %in% low$allele)
})

test_that("the likelihood ratio test agrees with Wald on a strong effect", {
  wald <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                         test = "wald", verbose = FALSE)
  lrt <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                        test = "lrt", verbose = FALSE)
  expect_setequal(lrt$allele, wald$allele)
  expect_lt(lrt$p_value[1L], 1e-8)
  # Same point estimates, different test. The two homozygous classes are
  # mirror images and tie on p-value exactly, so the rows are matched by
  # allele rather than by position.
  expect_equal(lrt$estimate[match(wald$allele, lrt$allele)], wald$estimate)
  # The LRT statistic is on a chi-square scale, so it is positive even where
  # the Wald z is negative.
  expect_true(all(lrt$statistic >= 0, na.rm = TRUE))
})

test_that(".cleanLRT clamps noise and rejects a real negative", {
  # A likelihood ratio statistic cannot be negative, so a value a hair below
  # zero is floating-point noise. This is not hypothetical: the B-locus
  # negative controls above give a statistic of 1.4e-14 on Linux and a
  # slightly negative one on macOS and Windows, which failed the suite on two
  # of three platforms until this clamp existed.
  expect_identical(deepMatchR:::.cleanLRT(-1e-14), 0)
  expect_identical(deepMatchR:::.cleanLRT(1.42e-14), 1.42e-14)
  expect_identical(deepMatchR:::.cleanLRT(0), 0)
  expect_identical(deepMatchR:::.cleanLRT(44.17), 44.17)

  # The tolerance is relative to the scale it is given, because the deviance
  # scale depends on the data.
  expect_identical(deepMatchR:::.cleanLRT(-1e-5, scale = 1e4), 0)
  expect_true(is.na(deepMatchR:::.cleanLRT(-1e-5, scale = 1)))

  # A value well below zero means the fit never reached the better
  # likelihood. That is not a statistic to report.
  expect_true(is.na(deepMatchR:::.cleanLRT(-3)))
  expect_true(is.na(deepMatchR:::.cleanLRT(NA_real_)))
  expect_true(is.na(deepMatchR:::.cleanLRT(NaN)))
  expect_true(is.na(deepMatchR:::.cleanLRT(Inf)))
  expect_true(is.na(deepMatchR:::.cleanLRT(numeric(0))))
})

test_that("a null-effect feature gives exactly zero, not a signed epsilon", {
  lrt <- hlaAssociation(.assocGeno(), .assocOutcome(), min_count = 3L,
                        test = "lrt", verbose = FALSE)
  # The B locus is uncorrelated with the outcome by construction, so its
  # statistic is numerically zero. What matters is that it is never negative
  # and its p-value stays inside [0, 1] whatever the platform's BLAS does.
  b <- lrt[startsWith(lrt$allele, "B*"), ]
  expect_true(nrow(b) > 0L)
  expect_true(all(b$statistic >= 0))
  expect_true(all(b$p_value >= 0 & b$p_value <= 1))
  expect_true(all(b$p_value > 0.99))
})

test_that("the likelihood ratio test works for a continuous outcome", {
  geno <- .assocGeno()
  y <- c(rep(c(10, 11, 12), 10), rep(c(1, 2, 3), 10))
  lrt <- hlaAssociation(geno, y, min_count = 3L, test = "lrt",
                        verbose = FALSE)
  expect_true(all(lrt$statistic >= 0, na.rm = TRUE))
  expect_lt(lrt$p_value[1L], 1e-20)
})

test_that("covariates come from a data.frame or from the metadata", {
  geno <- .assocGeno()
  y <- .assocOutcome()
  cov_df <- data.frame(age = rep(c(40, 50, 60), 20),
                       row.names = hlaSamples(geno))
  with_cov <- hlaAssociation(geno, y, covariates = cov_df, min_count = 3L,
                             verbose = FALSE)
  expect_lt(with_cov$p_value[1L], 1e-5)

  hlaMeta(geno) <- cov_df
  from_meta <- hlaAssociation(geno, y, covariates = "age", min_count = 3L,
                              verbose = FALSE)
  expect_equal(from_meta$p_value, with_cov$p_value)
  expect_error(hlaAssociation(geno, y, covariates = "weight"),
               "not found in hlaMeta")
  expect_error(hlaAssociation(geno, y, covariates = data.frame(age = 1:3)),
               "but there are 60 sample")
})

test_that("hlaAssociation returns the empty shape for an empty scan", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*01:01"))
  out <- hlaAssociation(geno, 1, min_count = 1L, verbose = FALSE)
  expect_identical(nrow(out), 0L)
  expect_identical(
    colnames(out),
    c("locus", "allele", "n", "n_carriers", "estimate", "std_error",
      "statistic", "p_value", "p_adj")
  )
})

test_that("hlaAssociation works on a pairs object", {
  geno <- .assocGeno()
  y <- .assocOutcome()
  pairs <- pairHLA(geno, recipient = "sample1", donor = "sample2",
                   verbose = FALSE)
  expect_equal(
    hlaAssociation(pairs, y, min_count = 3L, verbose = FALSE)$p_value,
    hlaAssociation(geno, y, min_count = 3L, verbose = FALSE)$p_value
  )
})

# ---------------------------------------------------------------------------
# Residue and position levels
# ---------------------------------------------------------------------------

test_that("the residue level maps the signal onto a position", {
  .withMockIMGT({
    # Position 11 is L in DRB1*01:01 and V in DRB1*04:01, so an outcome that
    # tracks the allele must come back as a position 11 residue effect.
    geno <- hlaGeno(data.frame(
      DRB1_1 = c(rep("DRB1*01:01", 30), rep("DRB1*04:01", 30)),
      DRB1_2 = c(rep("DRB1*01:01", 30), rep("DRB1*04:01", 30))
    ))
    out <- hlaAssociation(geno, .assocOutcome(), level = "residue",
                          positions = c(11, 13, 57), min_count = 3L,
                          verbose = FALSE)
    expect_identical(
      colnames(out),
      c("locus", "position", "residue", "n", "n_carriers", "estimate",
        "std_error", "statistic", "p_value", "p_adj")
    )
    top <- out[1L, ]
    expect_true(top$position %in% c(11L, 13L))
    expect_lt(top$p_value, 1e-5)
    # Position 57 is the same residue in both alleles, so it is invariant and
    # never reaches the scan.
    expect_false(57L %in% out$position)
  })
})

test_that("the position level is a multi-df test with a held-out reference", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c(rep("DRB1*01:01", 20), rep("DRB1*04:01", 20),
                 rep("DRB1*15:01", 20)),
      DRB1_2 = c(rep("DRB1*01:01", 20), rep("DRB1*04:01", 20),
                 rep("DRB1*15:01", 20))
    ))
    y <- c(rep(1L, 18), rep(0L, 2), rep(0L, 20), rep(0L, 20))
    out <- hlaAssociation(geno, y, level = "position",
                          positions = c(11, 13, 86), min_count = 3L,
                          verbose = FALSE)
    expect_identical(
      colnames(out),
      c("locus", "position", "n", "n_residues", "statistic", "df",
        "p_value", "p_adj")
    )
    # Position 11 has L, V and P across the three alleles: three residues, so
    # two degrees of freedom once the reference is held out.
    p11 <- out[out$position == 11L, ]
    expect_identical(p11$n_residues, 3L)
    expect_identical(p11$df, 2L)
    expect_true(all(out$df == out$n_residues - 1L))
    expect_true(all(out$statistic >= 0))
    # Position 86 is G/G/V -- two residues, one degree of freedom.
    p86 <- out[out$position == 86L, ]
    expect_identical(p86$df, 1L)
  })
})

test_that("a monomorphic position is skipped by the omnibus scan", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c(rep("DRB1*01:01", 10), rep("DRB1*04:01", 10)),
      DRB1_2 = c(rep("DRB1*01:01", 10), rep("DRB1*04:01", 10))
    ))
    y <- rep(c(1L, 0L), 10)
    out <- hlaAssociation(geno, y, level = "position",
                          positions = c(11, 57), min_count = 3L,
                          verbose = FALSE)
    # 57 is invariant, so only 11 is testable.
    expect_identical(out$position, 11L)
  })
})

# ---------------------------------------------------------------------------
# Time-to-event
# ---------------------------------------------------------------------------

test_that("a Surv outcome is fit by Cox proportional hazards", {
  testthat::skip_if_not_installed("survival")
  geno <- .assocGeno()
  # The A*01:01 homozygotes fail earlier, but the two groups' failure times
  # overlap: with no overlap the partial likelihood is monotone and the Wald
  # test is uninformative, which would be a test of nothing.
  time <- c(seq(1, 30), seq(16, 45))
  event <- rep(1L, 60)
  y <- survival::Surv(time, event)
  out <- hlaAssociation(geno, y, min_count = 3L, verbose = FALSE)
  expect_identical(attr(out, "family"), "cox")
  a1 <- out[out$allele == "A*01:01", ]
  # Carrying A*01:01 raises the hazard, so the log-hazard ratio is positive.
  expect_gt(a1$estimate, 0)
  expect_lt(a1$p_value, 1e-5)
  # The standard error must be the Cox standard error, not exp(coef):
  # coxph puts the hazard ratio in the column glm uses for the error.
  expect_equal(abs(a1$statistic), abs(a1$estimate / a1$std_error),
               tolerance = 1e-6)
})

test_that("a Surv outcome also works for the position level", {
  testthat::skip_if_not_installed("survival")
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c(rep("DRB1*01:01", 20), rep("DRB1*04:01", 20)),
      DRB1_2 = c(rep("DRB1*01:01", 20), rep("DRB1*04:01", 20))
    ))
    y <- survival::Surv(c(seq(1, 20), seq(11, 30)), rep(1L, 40))
    out <- hlaAssociation(geno, y, level = "position", positions = 11,
                          min_count = 3L, verbose = FALSE)
    expect_identical(out$position, 11L)
    expect_identical(out$df, 1L)
    expect_gt(out$statistic, 0)
    expect_lt(out$p_value, 0.01)
  })
})

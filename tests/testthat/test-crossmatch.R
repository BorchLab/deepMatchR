# tests/testthat/test-crossmatch.R
#
# Offline throughout: the SAB example and the eplet registry are both bundled.
# The crossmatch and cPRA expectations are computed by hand; the eplet
# deconvolution is checked against stats::fisher.test on its own output, so
# the test does not just restate the implementation.

.sab1 <- function() {
  data(deepMatchR_example, package = "deepMatchR", envir = environment())
  get("deepMatchR_example", envir = environment())[["ClassI_example"]]
}

# A tiny synthetic panel, so statuses are checkable without looking anything
# up: one strongly positive bead, one clearly negative, one borderline.
.miniSAB <- function() {
  data.frame(
    BeadID = 1:4,
    SpecAbbr = c("-,-,-,-,-,-,-,-", "A1,-,-,-,-,-,-,-", "A2,-,-,-,-,-,-,-",
                 "A3,-,-,-,-,-,-,-"),
    Specificity = c("-,-,-,-,-,-", "A*01:01,-,-,-,-,-", "A*02:01,-,-,-,-,-",
                    "A*03:01,-,-,-,-,-"),
    NormalValue = c(NA, 8000, 150, 2000),
    RawData = c(50, 8200, 200, 2100),
    CountValue = c(70L, 65L, 10L, 55L),
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# .sabPanel()
# ---------------------------------------------------------------------------

test_that(".sabPanel marks positivity at the cutoff, not above it", {
  p <- deepMatchR:::.sabPanel(.miniSAB(), cutoff = 2000)
  expect_identical(
    p$positive[match(c("A*01:01", "A*02:01", "A*03:01"), p$allele)],
    c(TRUE, FALSE, TRUE)
  )
  # A bead exactly at the cutoff is positive, so raising the cutoff by one
  # flips it.
  p2 <- deepMatchR:::.sabPanel(.miniSAB(), cutoff = 2001)
  expect_false(p2$positive[p2$allele == "A*03:01"])
})

test_that(".sabPanel rejects a frame that is not a SAB result", {
  expect_error(deepMatchR:::.sabPanel(data.frame(x = 1), cutoff = 2000),
               "BeadID")
})

# ---------------------------------------------------------------------------
# virtualCrossmatch()
# ---------------------------------------------------------------------------

test_that("virtualCrossmatch assigns the three statuses correctly", {
  donor <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                              B_1 = "B*07:02", B_2 = "B*07:02"))
  out <- virtualCrossmatch(.miniSAB(), donor, cutoff = 2000, verbose = FALSE)
  expect_identical(
    colnames(out),
    c("sample_id", "locus", "donor_allele", "status", "mfi", "n_beads",
      "beads")
  )
  st <- stats::setNames(out$status, out$donor_allele)
  expect_identical(unname(st["A*01:01"]), "unacceptable")
  expect_identical(unname(st["A*02:01"]), "acceptable")
  # B is not on this class I A-only panel at all.
  expect_identical(unname(st["B*07:02"]), "not on panel")
  expect_equal(out$mfi[out$donor_allele == "A*01:01"], 8000)
  expect_true(is.na(out$mfi[out$donor_allele == "B*07:02"]))
  expect_identical(out$n_beads[out$donor_allele == "B*07:02"], 0L)
  expect_identical(attr(out, "cutoff"), 2000)
})

test_that("an untested allele makes the prediction indeterminate, not negative", {
  # Every tested allele is below cutoff, but one was never on the panel.
  donor <- hlaGeno(data.frame(A_1 = "A*02:01", A_2 = "A*02:01",
                              B_1 = "B*07:02", B_2 = "B*07:02"))
  out <- virtualCrossmatch(.miniSAB(), donor, cutoff = 2000, level = "donor",
                           verbose = FALSE)
  expect_identical(
    colnames(out),
    c("sample_id", "n_alleles", "n_unacceptable", "n_not_on_panel",
      "max_mfi", "prediction")
  )
  expect_identical(out$n_unacceptable, 0L)
  expect_identical(out$n_not_on_panel, 1L)
  expect_identical(out$prediction, "indeterminate")
})

test_that("a donor whose every allele was measured and passed is negative", {
  donor <- hlaGeno(data.frame(A_1 = "A*02:01", A_2 = "A*02:01"))
  out <- virtualCrossmatch(.miniSAB(), donor, cutoff = 2000, level = "donor",
                           verbose = FALSE)
  expect_identical(out$prediction, "negative")
  expect_identical(out$n_not_on_panel, 0L)
})

test_that("one unacceptable allele is enough to predict positive", {
  donor <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                              B_1 = "B*07:02", B_2 = "B*07:02"))
  out <- virtualCrossmatch(.miniSAB(), donor, cutoff = 2000, level = "donor",
                           verbose = FALSE)
  expect_identical(out$prediction, "positive")
  expect_equal(out$max_mfi, 8000)
})

test_that("the cutoff decides what is unacceptable", {
  donor <- hlaGeno(data.frame(A_1 = "A*03:01", A_2 = "A*03:01"))
  low <- virtualCrossmatch(.miniSAB(), donor, cutoff = 1000,
                           level = "donor", verbose = FALSE)
  high <- virtualCrossmatch(.miniSAB(), donor, cutoff = 5000,
                            level = "donor", verbose = FALSE)
  expect_identical(low$prediction, "positive")
  expect_identical(high$prediction, "negative")
})

test_that("virtualCrossmatch screens several candidate donors at once", {
  donors <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01"),
    A_2 = c("A*02:01", "A*02:01")
  ))
  out <- virtualCrossmatch(.miniSAB(), donors, level = "donor",
                           verbose = FALSE)
  expect_identical(nrow(out), 2L)
  expect_identical(out$sample_id, c("sample1", "sample2"))
  expect_identical(out$prediction, c("positive", "negative"))
})

test_that("virtualCrossmatch takes a bare allele vector", {
  out <- virtualCrossmatch(.miniSAB(), c("A*01:01", "A*99:01"),
                           verbose = FALSE)
  expect_true(all(is.na(out$sample_id)))
  expect_identical(out$status, c("unacceptable", "not on panel"))
})

test_that("longer donor allele names are matched at two fields", {
  out <- virtualCrossmatch(.miniSAB(), "A*01:01:01:01", verbose = FALSE)
  expect_identical(out$status, "unacceptable")
  # One field cannot identify a two-field bead.
  expect_identical(virtualCrossmatch(.miniSAB(), "A*01", verbose = FALSE)$status,
                   "not on panel")
})

test_that("virtualCrossmatch validates its inputs", {
  donor <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  expect_error(virtualCrossmatch(.miniSAB(), donor, cutoff = "high"),
               "must be a single number")
  pairs <- pairHLA(hlaGeno(data.frame(A_1 = c("A*01:01", "A*02:01"),
                                      A_2 = c("A*02:01", "A*02:01"))),
                   recipient = "sample1", donor = "sample2", verbose = FALSE)
  expect_error(virtualCrossmatch(.miniSAB(), pairs),
               "does not carry")
})

test_that("virtualCrossmatch restricts to the requested loci and reports", {
  donor <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                              B_1 = "B*07:02", B_2 = "B*08:01"))
  out <- virtualCrossmatch(.miniSAB(), donor, loci = "A", verbose = FALSE)
  expect_identical(unique(out$locus), "A")
  expect_message(virtualCrossmatch(.miniSAB(), donor),
                 "unacceptable and 2 untested")
  empty <- virtualCrossmatch(.miniSAB(), character(0), verbose = FALSE)
  expect_identical(nrow(empty), 0L)
  expect_identical(colnames(empty), colnames(deepMatchR:::.emptyXmAllele()))
})

test_that("virtualCrossmatch works on the real class I panel", {
  donor <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*24:02",
                              B_1 = "B*08:01", B_2 = "B*57:01"))
  out <- virtualCrossmatch(.sab1(), donor, cutoff = 2000, verbose = FALSE)
  expect_identical(nrow(out), 4L)
  expect_false(any(out$status == "not on panel"))
  # A*24:02 and B*57:01 are strongly positive in this serum; A*01:01 and
  # B*08:01 are at zero.
  st <- stats::setNames(out$status, out$donor_allele)
  expect_identical(unname(st["A*24:02"]), "unacceptable")
  expect_identical(unname(st["B*57:01"]), "unacceptable")
  expect_identical(unname(st["A*01:01"]), "acceptable")
  expect_identical(unname(st["B*08:01"]), "acceptable")
})

# ---------------------------------------------------------------------------
# calculateCPRA()
# ---------------------------------------------------------------------------

.cpraFreq <- function() {
  data.frame(
    locus = c("A", "A", "A", "B", "B"),
    allele = c("A*01:01", "A*02:01", "A*03:01", "B*07:02", "B*08:01"),
    frequency = c(0.2, 0.3, 0.5, 0.6, 0.4),
    stringsAsFactors = FALSE
  )
}

test_that("cPRA is one minus the product of the per-locus compatibilities", {
  cpra <- calculateCPRA(c("A*01:01", "B*08:01"), .cpraFreq(), verbose = FALSE)
  # A: f = 0.2, so (1 - 0.2)^2 = 0.64. B: f = 0.4, so 0.36.
  expect_equal(as.numeric(cpra), 1 - 0.64 * 0.36)
  bl <- attr(cpra, "by_locus")
  expect_identical(bl$locus, c("A", "B"))
  expect_equal(bl$freq_unacceptable, c(0.2, 0.4))
  expect_equal(bl$p_compatible, c(0.64, 0.36))
  expect_identical(bl$n_unacceptable, c(1L, 1L))
})

test_that("no unacceptable antigens is a cPRA of zero and all of them is one", {
  expect_equal(as.numeric(calculateCPRA(character(0), .cpraFreq(),
                                        verbose = FALSE)), 0)
  everything <- calculateCPRA(.cpraFreq()$allele, .cpraFreq(),
                              verbose = FALSE)
  expect_equal(as.numeric(everything), 1)
})

test_that("several unacceptable antigens at one locus add up", {
  cpra <- calculateCPRA(c("A*01:01", "A*02:01"), .cpraFreq(), loci = "A",
                        verbose = FALSE)
  expect_equal(as.numeric(cpra), 1 - (1 - 0.5)^2)
})

test_that("an antigen the frequency table does not know is reported", {
  expect_message(
    cpra <- calculateCPRA(c("A*01:01", "A*99:01"), .cpraFreq()),
    "lower bound"
  )
  expect_identical(attr(cpra, "unmatched"), "A*99:01")
  # It contributes nothing, so the figure matches the known antigen alone.
  expect_equal(as.numeric(cpra),
               as.numeric(calculateCPRA("A*01:01", .cpraFreq(),
                                        verbose = FALSE)))
})

test_that("calculateCPRA accepts a virtualCrossmatch result directly", {
  xm <- virtualCrossmatch(.miniSAB(), c("A*01:01", "A*02:01"),
                          verbose = FALSE)
  cpra <- calculateCPRA(xm, .cpraFreq(), loci = "A", verbose = FALSE)
  # Only A*01:01 came back unacceptable.
  expect_equal(as.numeric(cpra), 1 - 0.64)
})

test_that("calculateCPRA pairs with alleleFrequency()", {
  geno <- hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01", "A*02:01", "A*03:01"),
    A_2 = c("A*02:01", "A*02:01", "A*03:01", "A*03:01")
  ))
  freq <- alleleFrequency(geno, verbose = FALSE)
  cpra <- calculateCPRA("A*02:01", freq, verbose = FALSE)
  expect_equal(as.numeric(cpra), 1 - (1 - 0.5)^2)
})

test_that("calculateCPRA validates its inputs and honours at_resolution", {
  expect_error(calculateCPRA("A*01:01", data.frame(x = 1)),
               "must be a data.frame with")
  expect_error(calculateCPRA(data.frame(a = 1), .cpraFreq()),
               "virtualCrossmatch\\(\\) result")
  coarse <- calculateCPRA("A*01:99", .cpraFreq(), at_resolution = 1L,
                          verbose = FALSE)
  # At one field both the antigen and the table collapse to A*01.
  expect_equal(as.numeric(coarse), 1 - (1 - 0.2)^2)
})

# ---------------------------------------------------------------------------
# deconvoluteEplets()
# ---------------------------------------------------------------------------

test_that("deconvoluteEplets ranks eplets by how well they separate beads", {
  out <- deconvoluteEplets(.sab1(), cutoff = 2000, top = 10,
                           verbose = FALSE)
  expect_identical(
    colnames(out),
    c("eplet", "exposition", "n_alleles", "n_pos_with", "n_pos_total",
      "n_neg_with", "n_neg_total", "sensitivity", "specificity",
      "odds_ratio", "p_value", "p_adj")
  )
  expect_lte(nrow(out), 10L)
  expect_true(nrow(out) > 0L)
  expect_identical(out$p_value, sort(out$p_value))
  # The counts must be internally consistent.
  expect_true(all(out$n_pos_with + out$n_neg_with == out$n_alleles))
  expect_true(all(out$n_pos_with <= out$n_pos_total))
  expect_true(all(out$n_neg_with <= out$n_neg_total))
  expect_equal(out$sensitivity, out$n_pos_with / out$n_pos_total)
  expect_equal(out$specificity,
               (out$n_neg_total - out$n_neg_with) / out$n_neg_total)
  expect_true(all(out$sensitivity >= 0 & out$sensitivity <= 1))
  expect_true(all(out$specificity >= 0 & out$specificity <= 1))
  expect_true(all(out$p_adj >= out$p_value))
})

test_that("the p-value is the one-sided Fisher exact test", {
  out <- deconvoluteEplets(.sab1(), cutoff = 2000, top = 5, verbose = FALSE)
  for (i in seq_len(nrow(out))) {
    tab <- matrix(c(out$n_pos_with[i],
                    out$n_pos_total[i] - out$n_pos_with[i],
                    out$n_neg_with[i],
                    out$n_neg_total[i] - out$n_neg_with[i]),
                  nrow = 2L)
    expect_equal(out$p_value[i],
                 stats::fisher.test(tab, alternative = "greater")$p.value,
                 tolerance = 1e-10,
                 info = paste("eplet", out$eplet[i]))
  }
})

test_that("deconvoluteEplets drops eplets on too few panel alleles", {
  loose <- deconvoluteEplets(.sab1(), min_alleles = 1L, top = NULL,
                             verbose = FALSE)
  strict <- deconvoluteEplets(.sab1(), min_alleles = 20L, top = NULL,
                              verbose = FALSE)
  expect_gt(nrow(loose), nrow(strict))
  expect_true(all(strict$n_alleles >= 20L))
})

test_that("a cutoff that puts every bead on one side explains nothing", {
  expect_message(out <- deconvoluteEplets(.sab1(), cutoff = 1e9),
                 "same side of the cutoff")
  expect_identical(nrow(out), 0L)
  expect_identical(colnames(out),
                   colnames(deepMatchR:::.emptyDeconvolution()))
  expect_message(deconvoluteEplets(.sab1(), cutoff = -1),
                 "same side of the cutoff")
})

test_that("deconvoluteEplets honours the evidence filter and correction", {
  all_ev <- deconvoluteEplets(.sab1(), evidence_level = NULL, top = NULL,
                              verbose = FALSE)
  verified <- deconvoluteEplets(.sab1(), evidence_level = "A1", top = NULL,
                                verbose = FALSE)
  expect_gt(nrow(all_ev), nrow(verified))
  none <- deconvoluteEplets(.sab1(), correction = "none", top = 5,
                            verbose = FALSE)
  expect_identical(none$p_adj, none$p_value)
})

test_that("deconvoluteEplets works on the class II panel", {
  data(deepMatchR_example, package = "deepMatchR", envir = environment())
  sab2 <- get("deepMatchR_example", envir = environment())[["ClassII_example"]]
  out <- deconvoluteEplets(sab2, cutoff = 2000, top = 5, verbose = FALSE)
  expect_true(nrow(out) > 0L)
  expect_true(all(out$n_pos_with + out$n_neg_with == out$n_alleles))
})

# ---------------------------------------------------------------------------
# sabQC()
# ---------------------------------------------------------------------------

test_that("sabQC flags low bead counts and saturation", {
  qc <- sabQC(.miniSAB(), cutoff = 2000, min_count = 30L, saturation = 5000,
              verbose = FALSE)
  expect_identical(
    colnames(qc),
    c("bead", "specificity", "mfi", "raw", "count", "positive", "low_count",
      "saturated", "mfi_treated", "prozone")
  )
  expect_identical(qc$low_count, c(FALSE, FALSE, TRUE, FALSE))
  expect_identical(qc$saturated, c(FALSE, TRUE, FALSE, FALSE))
  expect_identical(qc$positive, c(FALSE, TRUE, FALSE, TRUE))

  summ <- attr(qc, "summary")
  expect_identical(summ$n_beads, 4L)
  expect_identical(summ$n_positive, 2L)
  expect_identical(summ$n_low_count, 1L)
  expect_identical(summ$n_saturated, 1L)
  # Prozone cannot be assessed from one run.
  expect_true(is.na(summ$n_prozone))
  expect_true(all(is.na(qc$prozone)))
})

test_that("sabQC detects prozone only when a treated run is supplied", {
  untreated <- .miniSAB()
  treated <- .miniSAB()
  # The A*02:01 bead was suppressed: it rises from 150 to 9000 on treatment.
  treated$NormalValue <- c(NA, 8100, 9000, 2050)
  qc <- sabQC(untreated, treated = treated, cutoff = 2000,
              prozone_ratio = 2, verbose = FALSE)
  expect_identical(qc$prozone, c(FALSE, FALSE, TRUE, FALSE))
  expect_equal(qc$mfi_treated, c(NA, 8100, 9000, 2050))
  expect_identical(attr(qc, "summary")$n_prozone, 1L)
  expect_message(sabQC(untreated, treated = treated), "look like prozone")
})

test_that("a rise that stays below the cutoff is not called prozone", {
  untreated <- .miniSAB()
  treated <- .miniSAB()
  # Four times higher, but still a negative bead: nothing was unmasked.
  treated$NormalValue <- c(NA, 8000, 600, 2000)
  qc <- sabQC(untreated, treated = treated, cutoff = 2000, verbose = FALSE)
  expect_false(any(qc$prozone, na.rm = TRUE))
})

test_that("sabQC copes with a SAB export lacking the optional columns", {
  minimal <- .miniSAB()[, c("BeadID", "SpecAbbr", "Specificity",
                            "NormalValue")]
  qc <- sabQC(minimal, verbose = FALSE)
  expect_true(all(is.na(qc$raw)))
  expect_true(all(is.na(qc$count)))
  expect_true(all(is.na(qc$low_count)))
  expect_true(is.na(attr(qc, "summary")$n_low_count))
  expect_message(sabQC(minimal), "bead counts not reported")
})

test_that("sabQC summarises the real class I run", {
  qc <- sabQC(.sab1(), cutoff = 2000, verbose = FALSE)
  summ <- attr(qc, "summary")
  expect_identical(summ$n_beads, nrow(.sab1()))
  expect_identical(summ$n_positive, sum(.sab1()$NormalValue >= 2000,
                                        na.rm = TRUE))
  expect_gt(summ$max_mfi, 20000)
})

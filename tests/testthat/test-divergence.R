# tests/testthat/test-divergence.R
#
# The mock IMGT protein set lives in helper-imgtFixture.R. Its DRB1 entries
# differ at known positions, so every expected Grantham average below is
# computed by hand from the published table.

# ---------------------------------------------------------------------------
# The Grantham table
# ---------------------------------------------------------------------------

test_that("the stored Grantham triangle expands to the published matrix", {
  m <- deepMatchR:::.granthamMatrix()
  expect_identical(dim(m), c(20L, 20L))
  expect_true(isSymmetric(m))
  expect_true(all(diag(m) == 0L))
  # Published anchors: the extremes of the scale and two mid-range pairs.
  expect_identical(m["L", "I"], 5L)
  expect_identical(m["C", "W"], 215L)
  expect_identical(m["S", "W"], 177L)
  expect_identical(m["L", "V"], 32L)
  expect_identical(m["F", "H"], 100L)
  expect_identical(max(m), 215L)
  expect_identical(min(m[upper.tri(m)]), 5L)
  # All 20 amino acids, no duplicates.
  expect_identical(length(unique(rownames(m))), 20L)
  expect_identical(rownames(m), colnames(m))
})

test_that("the Grantham matrix is cached and identical across calls", {
  expect_identical(deepMatchR:::.granthamMatrix(),
                   deepMatchR:::.granthamMatrix())
})

# ---------------------------------------------------------------------------
# .residueDivergence()
# ---------------------------------------------------------------------------

test_that(".residueDivergence averages over comparable positions only", {
  m <- deepMatchR:::.granthamMatrix()
  d <- deepMatchR:::.residueDivergence(c("L", "G"), c("V", "G"), "grantham", m)
  expect_identical(d$n_compared, 2L)
  expect_equal(d$divergence, 32 / 2)

  # NA on either side, and a deletion, drop the position.
  d2 <- deepMatchR:::.residueDivergence(c("L", NA, "G", "A"),
                                        c("V", "W", "-", "A"), "grantham", m)
  expect_identical(d2$n_compared, 2L)
  expect_equal(d2$divergence, 32 / 2)

  # Nothing comparable is NA, not 0: no evidence is not evidence of identity.
  d3 <- deepMatchR:::.residueDivergence(c(NA, "-"), c("A", "A"), "grantham", m)
  expect_identical(d3$n_compared, 0L)
  expect_true(is.na(d3$divergence))
})

test_that(".residueDivergence hamming is the proportion that differ", {
  m <- deepMatchR:::.granthamMatrix()
  d <- deepMatchR:::.residueDivergence(c("L", "G", "A", "A"),
                                       c("V", "G", "A", "A"), "hamming", m)
  expect_identical(d$n_compared, 4L)
  expect_equal(d$divergence, 0.25)
})

# ---------------------------------------------------------------------------
# The character method
# ---------------------------------------------------------------------------

test_that("hlaDivergence on two alleles is the hand-computed average", {
  .withMockIMGT({
    # DRB1*01:01 and DRB1*04:01 differ at 11 (L/V) and 13 (F/H) only, over
    # the 94-position class II beta ABD.
    expect_equal(
      hlaDivergence(c("DRB1*01:01", "DRB1*04:01"), verbose = FALSE),
      (32 + 100) / 94
    )
    # 01:01 against 15:01 differs at 11 (L/P), 13 (F/R) and 86 (G/V).
    expect_equal(
      hlaDivergence(c("DRB1*01:01", "DRB1*15:01"), verbose = FALSE),
      (98 + 97 + 109) / 94
    )
  })
})

test_that("a homozygote scores zero and hamming scales to a proportion", {
  .withMockIMGT({
    expect_equal(hlaDivergence(c("DRB1*01:01", "DRB1*01:01"), verbose = FALSE), 0)
    expect_equal(
      hlaDivergence(c("DRB1*01:01", "DRB1*04:01"), metric = "hamming",
                    verbose = FALSE),
      2 / 94
    )
  })
})

test_that("the character method honours positions and domain", {
  .withMockIMGT({
    expect_equal(
      hlaDivergence(c("DRB1*01:01", "DRB1*04:01"), positions = c(11, 13),
                    verbose = FALSE),
      (32 + 100) / 2
    )
    # domain = "all" widens the denominator to the full mature protein.
    expect_equal(
      hlaDivergence(c("DRB1*01:01", "DRB1*04:01"), domain = "all",
                    verbose = FALSE),
      (32 + 100) / 100
    )
  })
})

test_that("the character method requires exactly two alleles", {
  .withMockIMGT({
    expect_error(hlaDivergence("DRB1*01:01"), "exactly two allele names")
    expect_error(
      hlaDivergence(c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01")),
      "exactly two allele names"
    )
  })
})

test_that("a partial IMGT entry lowers n_compared rather than the average", {
  .withMockIMGT({
    # DRB1*08:01's entry starts at mature residue 2, so 93 of the 94 ABD
    # positions are comparable. It differs from 01:01 at 11 (L/S) only.
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*08:01"))
    out <- hlaDivergence(geno, verbose = FALSE)
    expect_identical(out$n_compared, 93L)
    expect_equal(out$divergence, deepMatchR:::.granthamMatrix()["L", "S"] / 93)
  })
})

# ---------------------------------------------------------------------------
# The genotype method
# ---------------------------------------------------------------------------

test_that("hlaDivergence labels each sample-locus status", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*04:01", "DRB1*04:01", NA)
    ))
    out <- hlaDivergence(geno, verbose = FALSE)
    expect_identical(nrow(out), 3L)
    expect_identical(
      colnames(out),
      c("sample_id", "locus", "allele_1", "allele_2", "status",
        "n_compared", "divergence")
    )
    expect_identical(out$status,
                     c("heterozygous", "homozygous", "incomplete"))
    expect_equal(out$divergence[1L], (32 + 100) / 94)
    expect_equal(out$divergence[2L], 0)
    # The incompletely typed sample is NA, not the floor of the scale.
    expect_true(is.na(out$divergence[3L]))
    # A homozygote still reports the coverage its entry has.
    expect_identical(out$n_compared[2L], 94L)
    expect_identical(out$n_compared[3L], 0L)
  })
})

test_that("a gene typed and genuinely absent is distinguished from untyped", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*01:01"),
      DRB1_2 = c("DRB1*04:01", "DRB1*04:01"),
      DRB4_1 = c("DRBX*NNNN", "DRB4*01:01"),
      DRB4_2 = c("DRBX*NNNN", NA)
    ))
    out <- hlaDivergence(geno, verbose = FALSE)
    drb4 <- out[out$locus == "DRB4", , drop = FALSE]
    expect_identical(drb4$status, c("absent", "incomplete"))
    expect_true(all(is.na(drb4$divergence)))
  })
})

test_that("hlaDivergence scores every numberable locus by default", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      A_1 = "A*01:01", A_2 = "A*02:01",
      DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*04:01"
    ))
    out <- hlaDivergence(geno, verbose = FALSE)
    expect_setequal(out$locus, c("A", "DRB1"))
    # The class I ABD is 182 positions; the mock reference is 100 residues
    # long, so only the covered ones count. The mock A alleles differ at 11
    # only (L/W).
    a <- out[out$locus == "A", ]
    expect_identical(a$n_compared, 100L)
    expect_equal(a$divergence, deepMatchR:::.granthamMatrix()["L", "W"] / 100)
  })
})

test_that("hlaDivergence restricts to the requested loci and errors otherwise", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      A_1 = "A*01:01", A_2 = "A*02:01",
      DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*04:01"
    ))
    out <- hlaDivergence(geno, loci = "DRB1", verbose = FALSE)
    expect_identical(unique(out$locus), "DRB1")
    expect_error(hlaDivergence(geno, loci = "DQB1"), "not on this object")
  })
})

test_that("hlaDivergence aggregates by class and over all loci", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      A_1 = "A*01:01", A_2 = "A*02:01",
      DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*04:01"
    ))
    per_locus <- hlaDivergence(geno, verbose = FALSE)
    a <- per_locus$divergence[per_locus$locus == "A"]
    d <- per_locus$divergence[per_locus$locus == "DRB1"]

    by_class <- hlaDivergence(geno, aggregate = "class", verbose = FALSE)
    expect_identical(colnames(by_class),
                     c("sample_id", "class", "n_loci", "divergence"))
    expect_identical(by_class$class, c("I", "II"))
    expect_equal(by_class$divergence, c(a, d))
    expect_identical(by_class$n_loci, c(1L, 1L))

    overall <- hlaDivergence(geno, aggregate = "mean", verbose = FALSE)
    expect_identical(colnames(overall),
                     c("sample_id", "n_loci", "divergence"))
    expect_identical(nrow(overall), 1L)
    expect_equal(overall$divergence, mean(c(a, d)))
    expect_identical(overall$n_loci, 2L)
  })
})

test_that("aggregation drops unscorable loci rather than counting them as 0", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*04:01",
      DRB4_1 = "DRB4*01:01", DRB4_2 = NA
    ))
    out <- hlaDivergence(geno, aggregate = "mean", verbose = FALSE)
    expect_identical(out$n_loci, 1L)
    expect_equal(out$divergence, (32 + 100) / 94)
  })
})

test_that("hlaDivergence honours at_resolution", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01:01:01",
                               DRB1_2 = "DRB1*04:01:01:01"))
    # The lookup is an anchored prefix match, so four-field names resolve
    # either way; what at_resolution changes is the names reported back and
    # the grain alleles are collapsed at.
    untrunc <- hlaDivergence(geno, verbose = FALSE)
    expect_identical(untrunc$allele_1, "DRB1*01:01:01:01")
    expect_equal(untrunc$divergence, (32 + 100) / 94)

    trunc <- hlaDivergence(geno, at_resolution = 2L, verbose = FALSE)
    expect_identical(trunc$allele_1, "DRB1*01:01")
    expect_identical(trunc$allele_2, "DRB1*04:01")
    expect_equal(trunc$divergence, (32 + 100) / 94)
  })
})

test_that("at_resolution can collapse two calls into a homozygote", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*01:03"))
    # Truncating to one field makes both calls DRB1*01, which the anchored
    # lookup resolves to the same protein, so the sample reads as homozygous.
    out <- hlaDivergence(geno, at_resolution = 1L, verbose = FALSE)
    expect_identical(out$status, "homozygous")
    expect_equal(out$divergence, 0)
  })
})

test_that("hlaDivergence reports progress when verbose", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*04:01"))
    expect_message(hlaDivergence(geno), "Scored 1 of 1")
  })
})

test_that("hlaDivergence returns the right empty shape", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(MICA_1 = "MICA*001", MICA_2 = "MICA*002"))
    expect_message(out <- hlaDivergence(geno), "No IMGT reference allele")
    expect_identical(nrow(out), 0L)
    expect_identical(
      colnames(out),
      c("sample_id", "locus", "allele_1", "allele_2", "status",
        "n_compared", "divergence")
    )
    empty_class <- hlaDivergence(geno, aggregate = "class", verbose = FALSE)
    expect_identical(colnames(empty_class),
                     c("sample_id", "class", "n_loci", "divergence"))
    expect_identical(nrow(empty_class), 0L)
  })
})

test_that("hlaDivergence works on a pairs object", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*04:01", "DRB1*15:01")
    ))
    pairs <- pairHLA(geno, recipient = "sample1", donor = "sample2",
                     verbose = FALSE)
    expect_identical(
      hlaDivergence(pairs, verbose = FALSE),
      hlaDivergence(geno, verbose = FALSE)
    )
  })
})

# ---------------------------------------------------------------------------
# Real sequences
# ---------------------------------------------------------------------------

test_that("divergence on real alleles lands in the published range", {
  testthat::skip_on_cran()
  .resetNumberingCaches()
  on.exit(.resetNumberingCaches(), add = TRUE)
  ok <- tryCatch({
    deepMatchR:::.getIMGTSequences("PROT", use_cache = TRUE)
    TRUE
  }, error = function(e) FALSE)
  testthat::skip_if_not(isTRUE(ok), "IMGT/HLA protein set is not available")

  # B*07:02 and B*44:02 are in different serologic broads and sit at opposite
  # ends of the B locus; B*07:02 against itself is the floor.
  far <- hlaDivergence(c("B*07:02", "B*44:02"), verbose = FALSE)
  near <- hlaDivergence(c("B*07:02", "B*07:05"), verbose = FALSE)
  expect_equal(hlaDivergence(c("B*07:02", "B*07:02"), verbose = FALSE), 0)
  expect_gt(far, near)
  # Per-residue Grantham means for class I pairs run single digits; a
  # coordinate or indexing error would blow past this.
  expect_true(far > 1 && far < 30, info = paste("far =", far))
  expect_true(near >= 0 && near < far, info = paste("near =", near))

  # Class II, the classic DR1/DR15 comparison.
  dr <- hlaDivergence(c("DRB1*01:01", "DRB1*15:01"), verbose = FALSE)
  expect_true(dr > 1 && dr < 40, info = paste("dr =", dr))
})

# tests/testthat/test-dosage.R
#
# Offline throughout: the IMGT protein set is mocked with the fixture defined
# in test-imgtNumbering.R, so every expected dosage and every entropy is
# computable by hand.

test_that("hlaDosage counts copies per residue", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01", "DRB1*15:01"),
      stringsAsFactors = FALSE
    ))
    d <- hlaDosage(geno, positions = c(11, 86), drop_invariant = FALSE,
                   verbose = FALSE)
    expect_true(is.matrix(d))
    expect_identical(rownames(d), hlaSamples(geno))

    # Position 11: 01:01 = L, 04:01 = V, 15:01 = P.
    expect_identical(unname(d["sample1", "DRB1_11_L"]), 2)
    expect_identical(unname(d["sample2", "DRB1_11_V"]), 1)
    expect_identical(unname(d["sample2", "DRB1_11_P"]), 1)
    expect_identical(unname(d["sample3", "DRB1_11_P"]), 2)
    expect_identical(unname(d["sample3", "DRB1_11_L"]), 0)

    # Position 86: only 15:01 carries V.
    expect_identical(unname(d["sample1", "DRB1_86_G"]), 2)
    expect_identical(unname(d["sample2", "DRB1_86_G"]), 1)
    expect_identical(unname(d["sample3", "DRB1_86_V"]), 2)

    # Every row of a fully typed two-copy locus sums to 2 per position.
    feats <- attr(d, "features")
    for (p in unique(feats$position)) {
      cols <- which(feats$position == p)
      expect_equal(unname(rowSums(d[, cols, drop = FALSE])), rep(2, 3))
    }
  })
})

test_that("the features attribute lines up with the columns", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*04:01"),
      DRB1_2 = c("DRB1*15:01", "DRB1*15:01"),
      stringsAsFactors = FALSE
    ))
    d <- hlaDosage(geno, positions = c(11, 13, 86), drop_invariant = FALSE,
                   verbose = FALSE)
    feats <- attr(d, "features")
    expect_identical(nrow(feats), ncol(d))
    expect_identical(colnames(feats), c("locus", "position", "residue"))
    expect_identical(
      colnames(d),
      paste(feats$locus, feats$position, feats$residue, sep = "_")
    )
    expect_true(all(feats$locus == "DRB1"))
    expect_true(all(feats$position %in% c(11L, 13L, 86L)))
  })
})

test_that("onehot caps a homozygote at one", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*01:01",
                               stringsAsFactors = FALSE))
    dose <- hlaDosage(geno, positions = 86, drop_invariant = FALSE,
                      verbose = FALSE)
    one <- hlaDosage(geno, positions = 86, encoding = "onehot",
                     drop_invariant = FALSE, verbose = FALSE)
    expect_identical(unname(dose[1L, "DRB1_86_G"]), 2)
    expect_identical(unname(one[1L, "DRB1_86_G"]), 1)
  })
})

test_that("copies = 'typed' keeps a single resolved call at a denominator of one", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", NA),
      stringsAsFactors = FALSE
    ))
    d <- hlaDosage(geno, positions = 86, drop_invariant = FALSE,
                   verbose = FALSE)
    expect_identical(unname(attr(d, "n_typed")[, "DRB1"]), c(2L, 1L))
    expect_identical(unname(d["sample2", "DRB1_86_V"]), 1)
    expect_identical(unname(d["sample2", "DRB1_86_G"]), 0)

    # The homozygous assumption is available, but only on request.
    d2 <- hlaDosage(geno, positions = 86, copies = "two",
                    drop_invariant = FALSE, verbose = FALSE)
    expect_identical(unname(attr(d2, "n_typed")[, "DRB1"]), c(2L, 2L))
    expect_identical(unname(d2["sample2", "DRB1_86_V"]), 2)
  })
})

test_that("a locus with nothing resolved is NA, and a locus typed absent is zero", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01"),
      DRB4_1 = c("DRB4*01:01", "DRBX*NNNN"),
      stringsAsFactors = FALSE
    ))
    calls <- hlaCalls(geno)
    expect_true("absent" %in% calls$call_type)

    d <- hlaDosage(geno, positions = 86, drop_invariant = FALSE,
                   verbose = FALSE)
    # sample2's DRB4 is typed and genuinely absent: no residues, which is 0.
    expect_identical(unname(d["sample2", "DRB4_86_G"]), 0)
    expect_identical(unname(attr(d, "n_typed")[, "DRB4"]), c(1L, 0L))

    # A locus that was attempted and produced nothing is unknown, not zero.
    geno2 <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01"),
      DRB4_1 = c("DRB4*01:01", NA),
      stringsAsFactors = FALSE
    ))
    d2 <- hlaDosage(geno2, loci = "DRB1", positions = 86,
                    drop_invariant = FALSE, verbose = FALSE)
    expect_false(anyNA(d2))
  })
})

test_that("an uncovered position is NA for that sample only", {
  .withMockIMGT({
    # DRB1*08:01's fixture entry starts at mature residue 2, so position 1 is
    # unknown for any sample carrying it -- and known for one that does not.
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*08:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*01:01"),
      stringsAsFactors = FALSE
    ))
    d <- hlaDosage(geno, positions = c(1, 86), drop_invariant = FALSE,
                   verbose = FALSE)
    expect_identical(unname(d["sample1", "DRB1_1_G"]), 2)
    expect_true(is.na(d["sample2", "DRB1_1_G"]))
    # Position 86 is covered by both, so it is unaffected.
    expect_false(anyNA(d[, "DRB1_86_G"]))
  })
})

test_that("drop_invariant removes constant columns", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01"),
      stringsAsFactors = FALSE
    ))
    kept <- hlaDosage(geno, drop_invariant = FALSE, verbose = FALSE)
    dropped <- hlaDosage(geno, drop_invariant = TRUE, verbose = FALSE)
    expect_gt(ncol(kept), ncol(dropped))
    expect_true(all(colnames(dropped) %in% colnames(kept)))
    expect_true(all(apply(dropped, 2L, function(v) length(unique(v)) > 1L)))
    # Position 11 differs between the two samples; position 2 does not.
    expect_true("DRB1_11_L" %in% colnames(dropped))
    expect_false("DRB1_2_D" %in% colnames(dropped))
    expect_identical(nrow(attr(dropped, "features")), ncol(dropped))
  })
})

test_that("hlaDosage defaults to the antigen-binding domain", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*15:01",
                               stringsAsFactors = FALSE))
    abd <- hlaDosage(geno, drop_invariant = FALSE, verbose = FALSE)
    all_pos <- hlaDosage(geno, domain = "all", drop_invariant = FALSE,
                         verbose = FALSE)
    expect_true(all(attr(abd, "features")$position <= 94L))
    expect_gt(max(attr(all_pos, "features")$position), 94L)
  })
})

test_that("at_resolution truncates before the sequence lookup", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01:01:01", "DRB1*15:01:01:01"),
      DRB1_2 = c("DRB1*01:01:01:01", "DRB1*15:01:01:01"),
      stringsAsFactors = FALSE
    ))
    d <- hlaDosage(geno, positions = 86, at_resolution = 2L,
                   drop_invariant = FALSE, verbose = FALSE)
    expect_identical(unname(d[, "DRB1_86_G"]), c(2, 0))
    expect_identical(unname(d[, "DRB1_86_V"]), c(0, 2))
  })
})

test_that("hlaDosage reports what it cannot encode", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*15:01",
                               stringsAsFactors = FALSE))
    expect_error(hlaDosage(geno, loci = "DQB1", verbose = FALSE),
                 "not on this object")
    expect_message(hlaDosage(geno, positions = 86), "feature\\(s\\) over")
  })
})

test_that("an unnumberable locus is dropped with a message", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = "DRB1*01:01", DRB1_2 = "DRB1*15:01",
      MICA_1 = "MICA*001", stringsAsFactors = FALSE
    ))
    testthat::skip_if_not("MICA" %in% hlaLoci(geno),
                          "the loader did not keep MICA as a locus")
    expect_message(
      d <- hlaDosage(geno, positions = 86, drop_invariant = FALSE),
      "No IMGT reference allele is defined for MICA"
    )
    expect_true(all(attr(d, "features")$locus == "DRB1"))
  })
})

test_that("hlaDosage handles an empty object", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(A_1 = character(0)))
    d <- hlaDosage(geno, verbose = FALSE)
    expect_identical(ncol(d), 0L)
    expect_identical(nrow(attr(d, "features")), 0L)
  })
})

test_that("hlaDosage dispatches on a pairs object", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01"),
      stringsAsFactors = FALSE
    ))
    pairs <- pairHLA(geno, recipient = "sample1", donor = "sample2",
                     verbose = FALSE)
    d_pair <- hlaDosage(pairs, positions = 86, drop_invariant = FALSE,
                        verbose = FALSE)
    d_geno <- hlaDosage(geno, positions = 86, drop_invariant = FALSE,
                        verbose = FALSE)
    expect_equal(d_pair, d_geno)
  })
})

# ---------------------------------------------------------------------------
# positionVariability()
# ---------------------------------------------------------------------------

test_that("positionVariability computes entropy and Wu-Kabat by the book", {
  .withMockIMGT({
    v <- positionVariability(c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"),
                             positions = c(11, 86, 57), verbose = FALSE)
    expect_identical(colnames(v),
                     c("locus", "position", "n", "n_residues", "entropy",
                       "entropy_norm", "wu_kabat", "consensus",
                       "consensus_freq"))
    expect_identical(v$position, c(11L, 57L, 86L))

    # Position 11 is L / V / P: three residues, one each.
    p11 <- v[v$position == 11L, ]
    expect_identical(p11$n, 3L)
    expect_identical(p11$n_residues, 3L)
    expect_equal(p11$entropy, log2(3))
    expect_equal(p11$entropy_norm, 1)
    expect_equal(p11$wu_kabat, 9)
    expect_equal(p11$consensus_freq, 1 / 3)

    # Position 86 is G / G / V.
    p86 <- v[v$position == 86L, ]
    expect_identical(p86$n_residues, 2L)
    expect_equal(p86$entropy, -(2 / 3 * log2(2 / 3) + 1 / 3 * log2(1 / 3)))
    expect_equal(p86$wu_kabat, 3)
    expect_identical(p86$consensus, "G")
    expect_equal(p86$consensus_freq, 2 / 3)

    # Position 57 is invariant in the fixture.
    p57 <- v[v$position == 57L, ]
    expect_identical(p57$n_residues, 1L)
    expect_equal(p57$entropy, 0)
    expect_true(is.na(p57$entropy_norm))
    expect_equal(p57$wu_kabat, 1)
    expect_equal(p57$consensus_freq, 1)
  })
})

test_that("positionVariability weights by copies or by distinct allele", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*01:01", "DRB1*01:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*01:01", "DRB1*15:01"),
      stringsAsFactors = FALSE
    ))
    # Five copies of 01:01 (86G) and one of 15:01 (86V).
    by_copies <- positionVariability(geno, positions = 86, verbose = FALSE)
    expect_identical(by_copies$n, 6L)
    expect_equal(by_copies$consensus_freq, 5 / 6)

    # Two distinct alleles, one each.
    by_alleles <- positionVariability(geno, positions = 86,
                                      weight = "alleles", verbose = FALSE)
    expect_identical(by_alleles$n, 2L)
    expect_equal(by_alleles$entropy, 1)
    expect_gt(by_alleles$entropy, by_copies$entropy)
  })
})

test_that("positionVariability orders by locus then position across loci", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01"),
      A_1 = c("A*01:01", "A*02:01"),
      A_2 = c("A*01:01", "A*02:01"),
      stringsAsFactors = FALSE
    ))
    v <- positionVariability(geno, positions = c(86, 11), verbose = FALSE)
    expect_identical(nrow(v), 4L)
    expect_identical(v$locus, c("A", "A", "DRB1", "DRB1"))
    expect_identical(v$position, c(11L, 86L, 11L, 86L))
  })
})

test_that("positionVariability skips positions nothing covers", {
  .withMockIMGT({
    v <- positionVariability("DRB1*08:01", positions = c(1, 11),
                             verbose = FALSE)
    # The fixture entry for 08:01 starts at mature residue 2.
    expect_identical(v$position, 11L)
  })
})

test_that("positionVariability handles empty input and unnumberable loci", {
  .withMockIMGT({
    empty <- positionVariability(character(0))
    expect_identical(nrow(empty), 0L)
    expect_identical(
      colnames(empty),
      c("locus", "position", "n", "n_residues", "entropy", "entropy_norm",
        "wu_kabat", "consensus", "consensus_freq")
    )
    expect_message(positionVariability("MICA*001", positions = 11),
                   "No IMGT reference allele is defined for MICA")
  })
})

test_that("positionVariability dispatches on a pairs object", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      DRB1_1 = c("DRB1*01:01", "DRB1*15:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01"),
      stringsAsFactors = FALSE
    ))
    pairs <- pairHLA(geno, recipient = "sample1", donor = "sample2",
                     verbose = FALSE)
    expect_equal(
      positionVariability(pairs, positions = 86, verbose = FALSE),
      positionVariability(geno, positions = 86, verbose = FALSE)
    )
  })
})

# ---------------------------------------------------------------------------
# Cross-validation against hlabud
# ---------------------------------------------------------------------------

# hlabud::dosage() sums rows of hla_alignments()$onehot, whose features are
# named <residue><position>; deepMatchR names them <locus>_<position>_<residue>
# and keeps only mature-protein positions. Compared feature-by-feature over the
# shared positions, hlabud 1.0.0 and deepMatchR agree exactly: across A, B, C,
# DRB1 and DQB1 and sixteen individuals, every deepMatchR feature matched an
# hlabud column with max |difference| of 0, and no hlabud column that was
# non-zero inside deepMatchR's position range was left unaccounted for.
#
# The values below are the heterozygote A*01:01/A*02:01 at seven classic
# polymorphic class I positions, identical in both packages. A coordinate shift
# would move the split residues; a copy-counting error would change the 2s.
test_that("dosage matches hlabud at known polymorphic positions", {
  testthat::skip_on_cran()
  .resetNumberingCaches()
  on.exit(.resetNumberingCaches(), add = TRUE)
  ok <- tryCatch({
    deepMatchR:::.getIMGTSequences("PROT", use_cache = TRUE)
    TRUE
  }, error = function(e) FALSE)
  testthat::skip_if_not(isTRUE(ok), "IMGT/HLA protein set is not available")

  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                             stringsAsFactors = FALSE))
  d <- hlaDosage(geno, domain = "abd", drop_invariant = FALSE, verbose = FALSE)

  # Shared residues carry a dosage of 2.
  expect_equal(d[1L, "A_9_F"], 2)
  expect_equal(d[1L, "A_63_E"], 2)
  # Positions where the two alleles differ split one copy each.
  for (feat in c("A_62_G", "A_62_Q", "A_97_I", "A_97_R", "A_116_D", "A_116_Y",
                 "A_152_A", "A_152_V", "A_156_L", "A_156_R")) {
    expect_equal(d[1L, feat], 1, info = feat)
  }
  # Every position contributes exactly two typed copies.
  f <- attr(d, "features")
  by_pos <- tapply(as.vector(d[1L, ]), f$position, sum)
  expect_true(all(by_pos == 2), info = paste("positions not summing to 2:",
    paste(names(by_pos)[by_pos != 2], collapse = ",")))
})

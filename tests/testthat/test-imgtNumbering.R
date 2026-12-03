# tests/testthat/test-imgtNumbering.R
#
# The mock IMGT protein set these tests run against lives in
# helper-imgtFixture.R, so test-dosage.R can use the same one.
#
# The one test that uses the real IMGT set checks the derived numbering against
# the bundled eplet registry, whose names encode position and residue. It skips
# unless the set is reachable.

# ---------------------------------------------------------------------------
# The reference table and its self-check
# ---------------------------------------------------------------------------

test_that("every numberable locus has a complete reference spec", {
  for (L in deepMatchR:::.numberableLoci()) {
    spec <- deepMatchR:::.IMGT_REF[[L]]
    expect_true(is.character(spec$allele) && nzchar(spec$allele), info = L)
    expect_true(startsWith(spec$allele, paste0(L, "*")), info = L)
    expect_true(is.integer(spec$offset) && spec$offset > 0L, info = L)
    expect_true(nchar(spec$motif) == 8L, info = L)
    expect_identical(length(spec$abd), 2L, info = L)
    expect_true(spec$abd[1L] < spec$abd[2L], info = L)
  }
})

test_that(".imgtReference reports offset, mature length and ABD", {
  .withMockIMGT({
    ref <- deepMatchR:::.imgtReference("DRB1")
    expect_identical(ref$allele, "DRB1*01:01:01:01")
    expect_identical(ref$offset, 29L)
    expect_identical(ref$n_mature, 100L)
    expect_identical(ref$abd, c(1L, 94L))
  })
})

test_that(".imgtReference rejects a shifted mature start instead of renumbering", {
  .resetNumberingCaches()
  on.exit(.resetNumberingCaches(), add = TRUE)
  shifted <- function(gene, type, suppressMessages = TRUE, ...) {
    s <- .mockIMGT(gene, type)
    # One extra leader residue: the mature protein now starts at 30, so every
    # derived position would be off by one. That must be an error, not a
    # silent shift.
    s[["DRB1*01:01:01:01"]] <- paste0("M", s[["DRB1*01:01:01:01"]])
    s
  }
  testthat::with_mocked_bindings(
    getIMGT = shifted,
    .package = "immReferent",
    expect_error(deepMatchR:::.imgtReference("DRB1"),
                 "signal-peptide length")
  )
})

test_that(".imgtReference errors for a locus with no reference allele", {
  expect_error(deepMatchR:::.imgtReference("MICA"),
               "No IMGT reference allele")
})

test_that(".imgtReference errors when the reference allele is missing", {
  .resetNumberingCaches()
  on.exit(.resetNumberingCaches(), add = TRUE)
  without <- function(gene, type, suppressMessages = TRUE, ...) {
    s <- .mockIMGT(gene, type)
    s[names(s) != "DRB1*01:01:01:01"]
  }
  testthat::with_mocked_bindings(
    getIMGT = without,
    .package = "immReferent",
    expect_error(deepMatchR:::.imgtReference("DRB1"),
                 "not in the installed IMGT/HLA protein set")
  )
})

# ---------------------------------------------------------------------------
# alleleResidues()
# ---------------------------------------------------------------------------

test_that("alleleResidues returns the residues the fixture encodes", {
  .withMockIMGT({
    res <- alleleResidues(c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"),
                          positions = c(11, 13, 86), verbose = FALSE)
    expect_true(is.matrix(res))
    expect_identical(dim(res), c(3L, 3L))
    expect_identical(colnames(res), c("11", "13", "86"))
    expect_identical(rownames(res),
                     c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"))
    expect_identical(unname(res["DRB1*01:01", ]), c("L", "F", "G"))
    expect_identical(unname(res["DRB1*04:01", ]), c("V", "H", "G"))
    expect_identical(unname(res["DRB1*15:01", ]), c("P", "R", "V"))
  })
})

test_that("alleleResidues places a partial entry without shifting positions", {
  .withMockIMGT({
    res <- alleleResidues("DRB1*08:01", positions = c(1, 2, 3, 11, 86),
                          verbose = FALSE)
    # The entry starts at mature residue 2, so 1 is unknown and the rest must
    # still land on their own positions.
    expect_true(is.na(res[1L, "1"]))
    expect_identical(res[1L, "2"], "D")
    expect_identical(res[1L, "3"], "T")
    expect_identical(res[1L, "11"], "S")
    expect_identical(res[1L, "86"], "G")
  })
})

test_that("alleleResidues is NA for an allele IMGT does not have", {
  .withMockIMGT({
    expect_message(
      res <- alleleResidues(c("DRB1*01:01", "DRB1*99:99"), positions = 11),
      "not found in the IMGT/HLA"
    )
    expect_identical(res[1L, 1L], "L")
    expect_true(is.na(res[2L, 1L]))
  })
})

test_that("alleleResidues refuses to mix coordinate systems", {
  .withMockIMGT({
    expect_error(
      alleleResidues(c("DRB1*01:01", "A*01:01"), positions = 11),
      "spans more than one locus"
    )
    # Naming the locus explicitly is how you override the inference.
    res <- alleleResidues(c("A*01:01", "A*02:01"), positions = 11,
                          locus = "A", verbose = FALSE)
    expect_identical(unname(res[, 1L]), c("L", "W"))
  })
})

test_that("alleleResidues honours domain and positions", {
  .withMockIMGT({
    abd <- alleleResidues("DRB1*01:01", verbose = FALSE)
    expect_identical(ncol(abd), 94L)
    expect_identical(colnames(abd)[1L], "1")
    expect_identical(colnames(abd)[94L], "94")

    all_pos <- alleleResidues("DRB1*01:01", domain = "all", verbose = FALSE)
    expect_identical(ncol(all_pos), 100L)

    expect_message(
      beyond <- alleleResidues("DRB1*01:01", positions = c(86, 500)),
      "outside the DRB1 reference allele"
    )
    expect_identical(beyond[1L, "86"], "G")
    expect_true(is.na(beyond[1L, "500"]))
  })
})

test_that("alleleResidues keeps the input order and repeats duplicates", {
  .withMockIMGT({
    res <- alleleResidues(c("DRB1*15:01", "DRB1*01:01", "DRB1*15:01"),
                          positions = 86, verbose = FALSE)
    expect_identical(unname(res[, 1L]), c("V", "G", "V"))
    expect_identical(nrow(res), 3L)
  })
})

test_that("alleleResidues validates its input", {
  .withMockIMGT({
    empty <- alleleResidues(character(0))
    expect_identical(dim(empty), c(0L, 0L))
    expect_error(alleleResidues(c("DRB1*01:01", NA)), "must not contain NA")
    expect_error(alleleResidues("DRB1*01:01", positions = c(1, -3)),
                 "positive integers")
  })
})

test_that(".projectToReference marks deletions and rejects a bad alignment", {
  ref <- .mockMature()
  # A clean one-residue deletion in the middle.
  with_del <- paste0(substr(ref, 1L, 49L), substr(ref, 51L, nchar(ref)))
  proj <- deepMatchR:::.projectToReference(with_del, ref)
  expect_identical(length(proj), nchar(ref))
  expect_identical(sum(proj == "-", na.rm = TRUE), 1L)

  # Nothing in common: no projection is better than a wrong one.
  junk <- strrep("W", 100L)
  expect_true(all(is.na(deepMatchR:::.projectToReference(junk, ref))))
  expect_true(all(is.na(deepMatchR:::.projectToReference("", ref))))
})

# ---------------------------------------------------------------------------
# Numbering against the real eplet registry
# ---------------------------------------------------------------------------

test_that("derived numbering agrees with the bundled eplet registry", {
  testthat::skip_on_cran()
  .resetNumberingCaches()
  on.exit(.resetNumberingCaches(), add = TRUE)
  ok <- tryCatch({
    deepMatchR:::.getIMGTSequences("PROT", use_cache = TRUE)
    TRUE
  }, error = function(e) FALSE)
  testthat::skip_if_not(isTRUE(ok), "IMGT/HLA protein set is not available")

  out <- deepMatchR:::.validateNumbering(
    loci = c("A", "B", "C", "DRB1", "DQB1", "DPB1"),
    n_alleles = 25L
  )
  expect_identical(nrow(out), 6L)
  expect_true(all(out$n_checked > 0L))
  # Not 1.0: a handful of registry rows name an allele whose protein no longer
  # matches the name, which is allele-identity drift between the registry's
  # IMGT release and the installed one, not a coordinate error. A shifted
  # coordinate system would put this near zero.
  expect_true(all(out$agreement > 0.99),
              info = paste(out$locus, round(out$agreement, 4),
                           collapse = "; "))
})

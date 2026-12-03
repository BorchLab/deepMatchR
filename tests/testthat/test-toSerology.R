# tests/testthat/test-toSerology.R

# --- Single Allele Conversion Tests ---

test_that("toSerology converts Class I alleles correctly", {
  # A locus
  expect_equal(toSerology("A*01:01"), "A1")
  expect_equal(toSerology("A*02:01"), "A2")
  expect_equal(toSerology("A*03:01"), "A3")

  # B locus
  expect_equal(toSerology("B*07:02"), "B7")
  expect_equal(toSerology("B*08:01"), "B8")

  # C locus (note: returns "Cw" prefix)
  result <- toSerology("C*01:02")
  expect_true(grepl("^Cw", result))
})

test_that("toSerology converts Class II alleles correctly", {
  # DRB1 locus
  expect_equal(toSerology("DRB1*03:01"), "DR17")
  expect_equal(toSerology("DRB1*04:01"), "DR4")

  # DQB1 locus
  result <- toSerology("DQB1*02:01")
  expect_true(grepl("^DQ", result))
})

test_that("toSerology handles DRB3/4/5 loci",
{
  # DRB3 -> DR52
  result <- toSerology("DRB3*01:01")
  expect_true(grepl("^DR", result))

  # DRB4 -> DR53
  result <- toSerology("DRB4*01:01")
  expect_true(grepl("^DR", result))

  # DRB5 -> DR51
  result <- toSerology("DRB5*01:01")
  expect_true(grepl("^DR", result))
})

# --- Vector Input Tests ---

test_that("toSerology handles vector input", {
  alleles <- c("A*01:01", "B*07:02", "DRB1*03:01")
  result <- toSerology(alleles)

  expect_length(result, 3)
  expect_equal(result[1], "A1")
  expect_equal(result[2], "B7")
  expect_equal(result[3], "DR17")
})

test_that("toSerology handles NA/empty values in vectors", {
  alleles <- c("A*01:01", NA, "", "B*07:02")
  result <- toSerology(alleles)

  expect_length(result, 4)
  expect_equal(result[1], "A1")
  expect_true(is.na(result[2]))
  expect_true(is.na(result[3]))
  expect_equal(result[4], "B7")
})

# --- hla_genotype Input Tests ---

test_that("toSerology works with hla_genotype - serology return", {
  df <- data.frame(
    A_1 = "A*01:01", A_2 = "A*02:01",
    B_1 = "B*07:02", B_2 = "B*08:01",
    stringsAsFactors = FALSE
  )
  geno <- hlaGeno(df)

  result <- toSerology(geno, return = "serology")

  expect_true(is.character(result))
  expect_true("A1" %in% result)
  expect_true("A2" %in% result)
  expect_true("B7" %in% result)
  expect_true("B8" %in% result)
})

test_that("toSerology works with hla_genotype - genotype return", {
  df <- data.frame(
    A_1 = "A*01:01", A_2 = "A*02:01",
    stringsAsFactors = FALSE
  )
  geno <- hlaGeno(df)

  result <- toSerology(geno, return = "genotype")

  expect_s3_class(result, "hla_genotype")
  expect_true("A_ser_1" %in% names(result$data))
  expect_true("A_ser_2" %in% names(result$data))
  expect_equal(result$data$A_ser_1, "A1")
  expect_equal(result$data$A_ser_2, "A2")
})

test_that("toSerology works with hla_genotype - data.frame return", {
  df <- data.frame(
    A_1 = "A*01:01", A_2 = "A*02:01",
    stringsAsFactors = FALSE
  )
  geno <- hlaGeno(df)

  result <- toSerology(geno, return = "data.frame")

  expect_s3_class(result, "data.frame")
  expect_true(all(c("allele", "locus", "serology", "serology_full") %in% names(result)))
})

# --- data.frame Return Tests ---

test_that("toSerology data.frame return has correct structure", {
  result <- toSerology(c("A*01:01", "B*07:02"), return = "data.frame")

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 2)
  expect_true(all(c("allele", "locus", "allele_2f", "serology", "serology_full") %in% names(result)))
})

# --- Split Resolution Tests ---

test_that("WMDA already assigns the split, so there is nothing to resolve", {
  # DRB1*15:01 comes back DR15 -- the split -- straight from the lookup. This
  # is why resolve_splits never had anything to do: the table it searched is
  # unique by allele and already held DR15.
  expect_identical(toSerology("DRB1*15:01"), "DR15")
  expect_identical(toSerology("B*51:01"), "B51")
})

test_that("resolve_splits is deprecated and warns only when passed", {
  expect_warning(toSerology("DRB1*15:01", resolve_splits = TRUE),
                 "deprecated and ignored")
  expect_warning(toSerology("DRB1*15:01", resolve_splits = FALSE),
                 "deprecated and ignored")
  # Setting it either way gives the answer it always gave.
  expect_identical(
    suppressWarnings(toSerology("DRB1*15:01", resolve_splits = FALSE)),
    "DR15"
  )
  # The default path is silent: nobody is warned for not using it.
  expect_silent(toSerology("DRB1*15:01"))
})

test_that("level = 'broad' rolls a split up to its broad", {
  expect_identical(toSerology("DRB1*15:01", level = "broad"), "DR2")
  expect_identical(toSerology("B*51:01", level = "broad"), "B5")
  expect_identical(toSerology("A*23:01", level = "broad"), "A9")
  # An antigen that is not a split of anything is already at that level.
  expect_identical(toSerology("A*01:01", level = "broad"),
                   toSerology("A*01:01"))
})

test_that("an allele WMDA assigns only a broad for keeps that broad", {
  # About 10% of alleles get a broad-level assignment because WMDA declines
  # to split them. A*26:10 is one: it is A10, and inferring A26 from the
  # family number would be a guess dressed as a lookup.
  expect_identical(toSerology("A*26:10"), "A10")
  expect_identical(toSerology("A*26:10", level = "broad"), "A10")
})

test_that("level = 'broad' works through a genotype and a data.frame", {
  geno <- hlaGeno(data.frame(
    DRB1_1 = "DRB1*15:01", DRB1_2 = "DRB1*03:01",
    stringsAsFactors = FALSE
  ))
  broad <- toSerology(geno, level = "broad", return = "data.frame")
  expect_identical(broad$serology_full[broad$allele == "DRB1*15:01"], "DR2")
  split <- toSerology(geno, return = "data.frame")
  expect_identical(split$serology_full[split$allele == "DRB1*15:01"], "DR15")
})

# --- Multi-field Allele Tests ---

test_that("toSerology handles multi-field alleles", {
  # Three-field
  expect_equal(toSerology("A*01:01:01"), "A1")

  # Four-field
  expect_equal(toSerology("A*01:01:01:01"), "A1")
})

# --- Error Handling Tests ---

test_that("toSerology validates input types", {
  expect_error(toSerology(123), "character")
  expect_error(toSerology(list(a = "A*01:01")), "character")
})

test_that("toSerology respects na_action parameter", {
  # NA action - should return NA silently
  result <- toSerology("INVALID*99:99", na_action = "NA")
  expect_true(is.na(result))

  # warn action - should return NA with warning
  expect_warning(
    toSerology("INVALID*99:99", na_action = "warn"),
    "No serology mapping"
  )

  # error action - should stop
  expect_error(
    toSerology("INVALID*99:99", na_action = "error"),
    "No serology mapping"
  )
})

test_that("toSerology handles malformed alleles gracefully", {
  # Missing asterisk
  result <- toSerology("A0101", na_action = "NA")
  expect_true(is.na(result))

  # Wrong format
  result <- toSerology("not_an_allele", na_action = "NA")
  expect_true(is.na(result))
})

# --- Edge Cases ---

test_that("toSerology handles empty input", {
  result <- toSerology(character(0))
  expect_length(result, 0)
})

test_that("toSerology handles single NA input", {
  result <- toSerology(NA_character_)
  expect_true(is.na(result))
})

test_that("toSerology handles whitespace in alleles", {
  expect_equal(toSerology("  A*01:01  "), "A1")
})

# --- updateWmdaData Tests ---

test_that("clearWmdaCache works without error", {
  # Should not error even if no cache exists
  expect_silent(clearWmdaCache(verbose = FALSE))
})

# ---------------------------------------------------------------------------
# return = "genotype" is built by the private constructor, not by a local
# structure() call that would quietly drop any field added to the class.
# ---------------------------------------------------------------------------

test_that("the genotype return carries the whole class, not just data", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                             B_1 = "B*07:02", stringsAsFactors = FALSE))
  out <- toSerology(geno, return = "genotype")

  expect_s3_class(out, "hla_genotype")
  expect_true(all(c("calls", "loci", "typing", "imgt_version", "provenance",
                    "data", "locus_present") %in% names(out)))
  expect_equal(hlaLoci(out), c("A", "B"))
  # the appended serologic columns are not allele slots
  expect_setequal(unique(hlaCalls(out)$locus), c("A", "B"))
})

test_that("the genotype return keeps fields the input object carried", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01"))
  imgtVersion(geno) <- "3.57.0"
  expect_identical(imgtVersion(toSerology(geno, return = "genotype")),
                   "3.57.0")
})

test_that("a third copy at a locus gets its own serologic column", {
  geno <- hlaGeno(data.frame(DRB1_1 = "DRB1*15:01", DRB1_2 = "DRB1*03:01",
                             DRB1_3 = "DRB1*04:01", stringsAsFactors = FALSE))
  out <- toSerology(geno, return = "genotype")$data

  expect_true("DRB1_ser_3" %in% names(out))
  expect_identical(out$DRB1_ser_3, "DR4")
  # the regression: anchoring the copy index on [12] mapped DRB1_3 to itself,
  # overwriting the allele with its serologic equivalent
  expect_identical(out$DRB1_3, "DRB1*04:01")
})

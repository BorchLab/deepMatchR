skip_if_no_se <- function() {
  testthat::skip_if_not_installed("SummarizedExperiment")
}

make_geno <- function() {
  hlaGeno(data.frame(
    A_1 = c("A*01:01", "A*02:01"),
    A_2 = c("A*02:01", "A*03:01"),
    B_1 = c("B*07:02", "B*08:01"),
    age = c(50, 60),
    stringsAsFactors = FALSE
  ))
}

test_that("coercion gives slots as rows and samples as columns", {
  skip_if_no_se()
  se <- asSummarizedExperiment(make_geno())
  expect_s4_class(se, "SummarizedExperiment")
  expect_identical(dim(se), c(3L, 2L))
  expect_identical(rownames(se), c("A_1", "A_2", "B_1"))
  expect_identical(colnames(se), c("sample1", "sample2"))
})

test_that("every assay is built and the set is selectable", {
  skip_if_no_se()
  se <- asSummarizedExperiment(make_geno())
  expect_setequal(SummarizedExperiment::assayNames(se),
                  c("allele", "allele_raw", "call_type", "resolution",
                    "ambiguous"))

  sub <- asSummarizedExperiment(make_geno(), assays = c("resolution", "allele"))
  expect_identical(SummarizedExperiment::assayNames(sub),
                   c("resolution", "allele"))
})

test_that("the allele assay holds the calls in the right cells", {
  skip_if_no_se()
  se <- asSummarizedExperiment(make_geno())
  a <- SummarizedExperiment::assay(se, "allele")
  expect_identical(a["A_1", "sample1"], "A*01:01")
  expect_identical(a["A_2", "sample2"], "A*03:01")
  # sample2 has no second B slot
  expect_true(is.na(a["B_1", "sample1"]) == FALSE)
  expect_type(a, "character")
})

test_that("numeric and logical assays keep their types", {
  skip_if_no_se()
  se <- asSummarizedExperiment(make_geno())
  expect_type(SummarizedExperiment::assay(se, "resolution"), "integer")
  expect_type(SummarizedExperiment::assay(se, "ambiguous"), "logical")
})

test_that("rowData names the locus and copy of each slot", {
  skip_if_no_se()
  rd <- as.data.frame(
    SummarizedExperiment::rowData(asSummarizedExperiment(make_geno()))
  )
  expect_named(rd, c("locus", "copy"))
  expect_identical(rd$locus, c("A", "A", "B"))
  expect_identical(rd$copy, c(1L, 2L, 1L))
})

test_that("colData carries the sample metadata", {
  skip_if_no_se()
  cd <- as.data.frame(
    SummarizedExperiment::colData(asSummarizedExperiment(make_geno()))
  )
  expect_identical(cd$age, c(50, 60))
  expect_identical(rownames(cd), c("sample1", "sample2"))
})

test_that("metadata carries what belongs to the typing, not to a call", {
  skip_if_no_se()
  g <- make_geno()
  imgtVersion(g) <- "3.57.0"
  md <- S4Vectors::metadata(asSummarizedExperiment(g))
  expect_setequal(names(md),
                  c("loci", "imgt_version", "typing", "provenance"))
  expect_identical(md$loci, c("A", "B"))
  expect_identical(md$imgt_version, "3.57.0")
})

test_that("rows follow the object's locus order, then copy", {
  skip_if_no_se()
  g <- hlaGeno(data.frame(DRB1_1 = "DRB1*15:01", B_1 = "B*07:02",
                          A_1 = "A*01:01", A_2 = "A*02:01"))
  se <- asSummarizedExperiment(g)
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  expect_identical(unique(rd$locus), hlaLoci(g))
  expect_identical(rownames(se), paste0(rd$locus, "_", rd$copy))
})

test_that("as() works in both directions", {
  skip_if_no_se()
  g <- make_geno()
  se <- methods::as(g, "SummarizedExperiment")
  expect_s4_class(se, "SummarizedExperiment")
  expect_s3_class(methods::as(se, "hla_genotype"), "hla_genotype")
})

# --- round trip -----------------------------------------------------------

test_that("a round trip preserves the calls, loci and metadata", {
  skip_if_no_se()
  g <- make_geno()
  imgtVersion(g) <- "3.57.0"
  back <- fromSummarizedExperiment(asSummarizedExperiment(g))
  expect_identical(hlaAlleles(back), hlaAlleles(g))
  expect_identical(hlaLoci(back), hlaLoci(g))
  expect_identical(imgtVersion(back), "3.57.0")
  expect_identical(hlaMeta(back)$age, c(50, 60))
})

test_that("serologic calls survive a round trip as serologic", {
  skip_if_no_se()
  ser <- combineHLA(
    loadHLA(data.frame(sample_id = "p1", A1 = "A1", A2 = "A3",
                       B1 = "B7", B2 = "B44"), verbose = FALSE),
    verbose = FALSE
  )
  back <- fromSummarizedExperiment(asSummarizedExperiment(ser))
  expect_identical(unique(hlaCalls(back)$call_type), "serology")
  expect_setequal(hlaCalls(back)$allele_raw, c("A1", "A3", "B7", "B44"))
})

test_that("absent and untyped stay distinguishable through a round trip", {
  skip_if_no_se()
  g <- hlaGeno(data.frame(A_1 = "A*01:01", DRB3_1 = "DRBX*NNNN",
                          DRB4_1 = NA_character_))
  back <- fromSummarizedExperiment(asSummarizedExperiment(g))
  cc <- as.data.frame(hlaCalls(back))
  expect_identical(cc$call_type[cc$locus == "DRB3"], "absent")
  expect_identical(cc$call_type[cc$locus == "DRB4"], "untyped")
})

test_that("a third copy at one locus coerces and comes back", {
  skip_if_no_se()
  g <- hlaGeno(data.frame(DRB1_1 = "DRB1*15:01", DRB1_2 = "DRB1*03:01",
                          DRB1_3 = "DRB1*04:01"))
  se <- asSummarizedExperiment(g)
  expect_identical(rownames(se), c("DRB1_1", "DRB1_2", "DRB1_3"))
  expect_identical(copyNumber(fromSummarizedExperiment(se))[1, "DRB1"], 3L)
})

test_that("an allele-only assay loses what allele_raw was carrying", {
  skip_if_no_se()
  ser <- combineHLA(
    loadHLA(data.frame(sample_id = "p1", A1 = "A1", A2 = "A3"),
            verbose = FALSE),
    verbose = FALSE
  )
  se <- asSummarizedExperiment(ser, assays = "allele")
  # allele is NA for a serologic call, so there is nothing left to classify
  back <- fromSummarizedExperiment(se)
  expect_identical(unique(hlaCalls(back)$call_type), "untyped")
})

# --- refusals -------------------------------------------------------------

test_that("coercion refuses what it cannot read", {
  skip_if_no_se()
  expect_error(asSummarizedExperiment(data.frame(A_1 = "A*01:01")),
               "must be an hla_genotype")
  expect_error(fromSummarizedExperiment(make_geno()),
               "must be a SummarizedExperiment")

  bare <- SummarizedExperiment::SummarizedExperiment(
    assays = list(allele = matrix("A*01:01", 1, 1,
                                  dimnames = list("x", "s1")))
  )
  expect_error(fromSummarizedExperiment(bare), "must carry 'locus' and 'copy'")

  no_allele <- SummarizedExperiment::SummarizedExperiment(
    assays = list(other = matrix(1, 1, 1, dimnames = list("A_1", "s1"))),
    rowData = data.frame(locus = "A", copy = 1L)
  )
  expect_error(fromSummarizedExperiment(no_allele),
               "no 'allele_raw' or 'allele' assay")
})

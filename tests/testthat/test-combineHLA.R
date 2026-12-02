# Tests for the combine half of the pipeline (R/combineHLA.R).

classI <- data.frame(
  sample_id = c("P1", "P2"),
  A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*03:01", "A*02:01"),
  B_1 = c("B*07:02", "B*08:01"), B_2 = c("B*44:02", "B*15:01"),
  stringsAsFactors = FALSE
)

classII <- data.frame(
  sample_id = c("P1", "P2"),
  DRB1_1 = c("DRB1*03:01", "DRB1*15:01"),
  DRB1_2 = c("DRB1*04:01", "DRB1*07:01"),
  stringsAsFactors = FALSE
)

test_that("one input produces a valid hla_genotype", {
  geno <- combineHLA(loadHLA(classI, verbose = FALSE), verbose = FALSE)
  expect_s3_class(geno, "hla_genotype")
  expect_true(validateHlaGeno(geno))
  expect_equal(hlaSamples(geno), c("P1", "P2"))
  expect_equal(hlaLoci(geno), c("A", "B"))
  expect_equal(dim(geno), c(2L, 2L))
})

test_that("the legacy members are materialized and allele-only", {
  geno <- combineHLA(loadHLA(classI, verbose = FALSE), verbose = FALSE)
  expect_true(is.data.frame(geno$data))
  expect_equal(nrow(geno$data), 2L)
  # no sample_id column: consumers that predate the accessors treat every
  # column of $data as an allele
  expect_equal(colnames(geno$data), c("A_1", "A_2", "B_1", "B_2"))
  expect_equal(geno$locus_present, c("A", "B"))
})

test_that("inputs at disjoint loci merge into one sample each", {
  calls <- loadHLA(list(I = classI, II = classII), verbose = FALSE)
  geno <- combineHLA(calls, verbose = FALSE)
  expect_equal(hlaSamples(geno), c("P1", "P2"))
  expect_equal(hlaLoci(geno), c("A", "B", "DRB1"))
  expect_equal(nrow(hlaCalls(geno)), 12L)
  expect_equal(unname(hlaAlleles(geno)["P1", "DRB1_1"]), "DRB1*03:01")
})

test_that("a merge across inputs is reported when verbose", {
  calls <- loadHLA(list(I = classI, II = classII), verbose = FALSE)
  expect_message(combineHLA(calls), "merged 2 sample")
})

test_that("conflicting typings for one sample are prefixed by default", {
  other <- classI
  other$A_1 <- c("A*11:01", "A*24:02")
  calls <- loadHLA(list(labA = classI, labB = other), verbose = FALSE)

  geno <- combineHLA(calls, verbose = FALSE)
  expect_equal(hlaSamples(geno), c("P1", "P2", "labB.P1", "labB.P2"))
  expect_equal(unname(hlaAlleles(geno)["P1", "A_1"]), "A*01:01")
  expect_equal(unname(hlaAlleles(geno)["labB.P1", "A_1"]), "A*11:01")
})

test_that("the prefixing is announced, not silent", {
  calls <- loadHLA(list(labA = classI, labB = classI), verbose = FALSE)
  expect_message(combineHLA(calls), "conflicting typings")
})

test_that("on_conflict = 'error' names the samples and both inputs", {
  calls <- loadHLA(list(labA = classI, labB = classI), verbose = FALSE)
  expect_error(combineHLA(calls, on_conflict = "error", verbose = FALSE),
               "P1, P2")
  expect_error(combineHLA(calls, on_conflict = "error", verbose = FALSE),
               "labA")
})

test_that("on_conflict = 'first' keeps the earlier typing", {
  other <- classI
  other$A_1 <- c("A*11:01", "A*24:02")
  calls <- loadHLA(list(labA = classI, labB = other), verbose = FALSE)

  geno <- combineHLA(calls, on_conflict = "first", verbose = FALSE)
  expect_equal(hlaSamples(geno), c("P1", "P2"))
  expect_equal(unname(hlaAlleles(geno)["P1", "A_1"]), "A*01:01")
})

test_that("on_conflict = 'first' reports what it dropped", {
  calls <- loadHLA(list(labA = classI, labB = classI), verbose = FALSE)
  expect_message(combineHLA(calls, on_conflict = "first"), "dropped 8 call")
})

test_that("on_conflict is validated", {
  calls <- loadHLA(classI, verbose = FALSE)
  expect_error(combineHLA(calls, on_conflict = "whatever"), "should be one of")
})

test_that("distinct samples across inputs are simply stacked", {
  other <- data.frame(
    sample_id = c("P3", "P4"),
    A_1 = c("A*11:01", "A*24:02"), A_2 = c("A*29:02", "A*32:01"),
    B_1 = c("B*35:01", "B*51:01"), B_2 = c("B*57:01", "B*18:01"),
    stringsAsFactors = FALSE
  )
  geno <- combineHLA(loadHLA(list(a = classI, b = other), verbose = FALSE),
                     verbose = FALSE)
  expect_equal(hlaSamples(geno), c("P1", "P2", "P3", "P4"))
  expect_equal(nrow(geno$data), 4L)
})

test_that("loci are returned in a canonical order, not input order", {
  rev_input <- data.frame(
    sample_id = "P1",
    DRB1_1 = "DRB1*03:01", B_1 = "B*07:02", A_1 = "A*01:01",
    stringsAsFactors = FALSE
  )
  geno <- combineHLA(loadHLA(rev_input, verbose = FALSE), verbose = FALSE)
  expect_equal(hlaLoci(geno), c("A", "B", "DRB1"))
})

test_that("an unrecognized locus is ordered last, not dropped", {
  expect_equal(deepMatchR:::.orderLoci(c("ZZZ", "DRB1", "A", "KIR")),
               c("A", "DRB1", "KIR", "ZZZ"))
})

test_that("loci = restricts and orders the panel", {
  calls <- loadHLA(list(I = classI, II = classII), verbose = FALSE)
  geno <- combineHLA(calls, loci = c("DRB1", "A"), verbose = FALSE)
  expect_equal(hlaLoci(geno), c("DRB1", "A"))
  expect_equal(sort(unique(hlaCalls(geno)$locus)), c("A", "DRB1"))
})

test_that("a requested locus that is absent warns rather than failing quietly", {
  calls <- loadHLA(classI, verbose = FALSE)
  expect_warning(combineHLA(calls, loci = c("A", "DQB1"), verbose = FALSE),
                 "not present in the data: DQB1")
})

test_that("restricting to nothing is an error", {
  calls <- loadHLA(classI, verbose = FALSE)
  expect_error(
    suppressWarnings(combineHLA(calls, loci = "DQB1", verbose = FALSE)),
    "No calls remain"
  )
})

test_that("metadata is matched by its identifier column", {
  meta <- data.frame(sample_id = c("P2", "P1"), age = c(55, 40),
                     stringsAsFactors = FALSE)
  geno <- combineHLA(loadHLA(classI, verbose = FALSE), metadata = meta,
                     verbose = FALSE)
  m <- hlaMeta(geno)
  expect_equal(rownames(m), c("P1", "P2"))
  expect_equal(m$age, c(40, 55))
  expect_false("sample_id" %in% colnames(m))
})

test_that("metadata without an identifier column is matched by row order", {
  meta <- data.frame(age = c(40, 55))
  geno <- combineHLA(loadHLA(classI, verbose = FALSE), metadata = meta,
                     verbose = FALSE)
  expect_equal(hlaMeta(geno)$age, c(40, 55))
})

test_that("metadata that cannot be matched is an error, not a recycle", {
  calls <- loadHLA(classI, verbose = FALSE)
  expect_error(
    combineHLA(calls, metadata = data.frame(age = 40), verbose = FALSE),
    "no sample identifier column to match on"
  )
  expect_error(
    combineHLA(calls, metadata = data.frame(sample_id = "P9", age = 40),
               verbose = FALSE),
    "no row for sample\\(s\\): P1, P2"
  )
  expect_error(combineHLA(calls, metadata = "age", verbose = FALSE),
               "must be a data frame")
})

test_that("provenance and typing are recorded", {
  geno <- combineHLA(loadHLA(list(I = classI, II = classII), verbose = FALSE),
                     imgt_version = "3.60.0", verbose = FALSE)
  expect_equal(imgtVersion(geno), "3.60.0")
  expect_equal(geno$provenance$loader, "combineHLA")
  expect_equal(geno$provenance$source, c("I", "II"))
  expect_s3_class(geno$provenance$created, "POSIXct")
  expect_equal(geno$typing$resolution, 2L)
  expect_equal(geno$typing$panel, c("A", "B", "DRB1"))
})

test_that("extra inputs can be passed through ...", {
  geno <- combineHLA(loadHLA(classI, verbose = FALSE),
                     loadHLA(classII, verbose = FALSE), verbose = FALSE)
  expect_equal(hlaLoci(geno), c("A", "B", "DRB1"))
})

test_that("a bare calls table is accepted", {
  tab <- loadHLA(classI, verbose = FALSE)[[1]]
  geno <- combineHLA(tab, verbose = FALSE)
  expect_equal(hlaSamples(geno), c("P1", "P2"))
})

test_that("bad inputs to combineHLA are rejected", {
  expect_error(combineHLA(list(1, 2)), "must be a calls table")
  expect_error(combineHLA("not a table"), "takes the output of loadHLA")
  expect_error(combineHLA(list()), "Nothing to combine")
  expect_error(
    combineHLA(loadHLA(data.frame(A1 = "1"), format = "wide", verbose = FALSE),
               verbose = FALSE),
    "contained no HLA calls"
  )
})

test_that("a round trip through GL Strings reproduces the genotype", {
  geno <- combineHLA(loadHLA(classI, verbose = FALSE), verbose = FALSE)
  gl <- asGLString(geno)
  back <- combineHLA(loadHLA(gl, verbose = FALSE), verbose = FALSE)
  expect_equal(hlaAlleles(back), hlaAlleles(geno))
  expect_equal(hlaSamples(back), hlaSamples(geno))
})

test_that("subsetting a combined object keeps its identifiers and panel", {
  geno <- combineHLA(loadHLA(list(I = classI, II = classII), verbose = FALSE),
                     verbose = FALSE)
  sub <- geno["P1", c("A", "DRB1")]
  expect_equal(hlaSamples(sub), "P1")
  expect_equal(hlaLoci(sub), c("A", "DRB1"))
  # the subset's legacy member must not pick up a locus named "sample"
  expect_equal(sub$locus_present, c("A", "DRB1"))
  expect_false("sample_id" %in% colnames(sub$data))
})

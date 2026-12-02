# Tests for the shared allele-column helpers and the single-sample guard added
# alongside them. These lock in two previously-broken behaviors:
#   * locus inference no longer invents loci from non-allele columns
#   * the pairwise load functions no longer silently analyze only row 1

test_that(".isLocusColumn recognizes allele columns and rejects everything else", {
  expect_true(all(.isLocusColumn(c("A_1", "A_2", "B_1", "C_2", "DRB1_1", "DRB3_2",
                                   "DQA1_1", "DQB1_2", "DPA1_1", "DPB1_2",
                                   "MICA_1", "DRA_1"))))
  expect_true(all(.isLocusColumn(c("HLA-A_1", "HLA_B_2"))))
  # non-allele columns
  expect_false(any(.isLocusColumn(c("sample_id", "patient_1", "age", "outcome",
                                    "txp_date", "BeadID"))))
  # serology columns that toSerology() itself appends must not be picked up
  expect_false(any(.isLocusColumn(c("A_ser_1", "A_ser_2", "DRB1_ser_1"))))
  # unknown locus token
  expect_false(.isLocusColumn("ZZZ_1"))
})

test_that(".locusOf strips prefix and copy index, NA for non-allele columns", {
  expect_equal(.locusOf(c("A_1", "DRB1_2", "HLA-A_1", "HLA_B_2")),
               c("A", "DRB1", "A", "B"))
  expect_true(all(is.na(.locusOf(c("sample_id", "age", "A_ser_1")))))
})

test_that(".alleleCols subsets by locus and preserves column order", {
  df <- data.frame(sample_id = "s1", A_1 = "A*01:01", A_2 = "A*02:01",
                   B_1 = "B*07:02", DRB1_1 = "DRB1*03:01", age = 50)
  expect_equal(.alleleCols(df, value = TRUE),
               c("A_1", "A_2", "B_1", "DRB1_1"))
  expect_equal(.alleleCols(df, loci = c("A", "B"), value = TRUE),
               c("A_1", "A_2", "B_1"))
  expect_equal(.alleleCols(df, loci = "DRB1", value = TRUE), "DRB1_1")
  expect_equal(.alleleCols(df, loci = "DQB1", value = TRUE), character(0))
  # index form lines up with the named form
  expect_equal(colnames(df)[.alleleCols(df)], .alleleCols(df, value = TRUE))
})

test_that(".lociFromWide does not invent loci from metadata columns", {
  df <- data.frame(sample_id = "s1", A_1 = "A*01:01", B_1 = "B*07:02",
                   age = 50, outcome = "graft_loss")
  expect_equal(.lociFromWide(df), c("A", "B"))
  # this is the specific regression: the old sub("_.*", "", .) inference
  # produced "sample" as a locus
  expect_false("sample" %in% .lociFromWide(df))
})

test_that(".assertSingleSample passes single-sample genotypes and non-genotypes", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  expect_true(.assertSingleSample(geno, "geno"))
  # non-genotype input is not this helper's business
  expect_true(.assertSingleSample("A*01:01"))
  expect_true(.assertSingleSample(NULL))
})

test_that(".assertSingleSample errors on a multi-sample genotype", {
  multi <- hlaGeno(data.frame(A_1 = c("A*01:01", "A*03:01"),
                              A_2 = c("A*02:01", "A*11:01")))
  expect_error(.assertSingleSample(multi, "recipient_geno"),
               "'recipient_geno' contains 2 samples")
})

test_that("pairwise load functions reject multi-sample genotypes instead of using row 1", {
  one  <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  many <- hlaGeno(data.frame(A_1 = c("A*01:01", "A*03:01"),
                             A_2 = c("A*02:01", "A*11:01")))

  expect_error(calculateEpletLoad(many, one), "contains 2 samples")
  expect_error(calculateEpletLoad(one, many), "contains 2 samples")
  expect_error(.extractAlleles(many, "recipient"), "'recipient' contains 2 samples")
})

# ---------------------------------------------------------------------------
# IMGT FASTA header matching. Synthetic headers so these never touch the network.
# ---------------------------------------------------------------------------

imgt_hdrs <- c(
  "HLA:HLA00001 A*01:01:01:01 365 bp",
  "HLA:HLA02169 A*01:01:01:02N 200 bp",
  "HLA:HLA14798 A*01:01:01:03 365 bp",
  "HLA:HLA00015 A*02:10 365 bp",
  "HLA:HLA02541 A*02:102 181 bp",
  "HLA:HLA00037 A*23:01:01:01 365 bp",
  "HLA:HLA00132 B*07:02:01:01 362 bp"
)

test_that(".imgtHeaderAllele pulls the allele out of the header", {
  expect_equal(.imgtHeaderAllele(imgt_hdrs[1]), "A*01:01:01:01")
  expect_equal(.imgtHeaderAllele(imgt_hdrs[2]), "A*01:01:01:02N")
  # a bare allele name (no accession/length) passes through unchanged
  expect_equal(.imgtHeaderAllele("A*01:01"), "A*01:01")
})

test_that(".matchAlleleIndex resolves exact and lower-resolution queries", {
  got <- function(q) {
    i <- .matchAlleleIndex(q, imgt_hdrs)
    if (is.na(i)) NA_character_ else .imgtHeaderAllele(imgt_hdrs)[i]
  }
  # exact
  expect_equal(got("A*01:01:01:01"), "A*01:01:01:01")
  expect_equal(got("A*02:10"), "A*02:10")
  expect_equal(got("B*07:02:01:01"), "B*07:02:01:01")
  # lower resolution resolves to a higher-resolution extension
  expect_equal(got("A*01:01"), "A*01:01:01:01")
  expect_equal(got("B*07:02"), "B*07:02:01:01")
  # an exact null-allele query is honored
  expect_equal(got("A*01:01:01:02N"), "A*01:01:01:02N")
})

test_that(".matchAlleleIndex prefers fully expressed alleles over null alleles", {
  # A*01:01 extends to both A*01:01:01:01 (365 aa) and A*01:01:01:02N (200 aa).
  # The truncated null allele must never win.
  hdrs <- c("HLA:HLA02169 A*01:01:01:02N 200 bp",   # null allele listed FIRST
            "HLA:HLA00001 A*01:01:01:01 365 bp")
  i <- .matchAlleleIndex("A*01:01", hdrs)
  expect_equal(.imgtHeaderAllele(hdrs)[i], "A*01:01:01:01")
})

test_that(".matchAlleleIndex rejects field-boundary and non-allele-field matches", {
  no_match <- function(q) expect_true(is.na(.matchAlleleIndex(q, imgt_hdrs)),
                                      info = paste("expected no match for", q))
  # must not match across a field boundary: previously returned A*02:10 / A*23
  no_match("A*02:1")
  no_match("A*2")
  # must not silently drop an expression suffix: previously returned A*01:01:01:02N
  no_match("A*01:01:01:02")
  # must not match the accession or the length field: previously returned A*01:01:01:01
  no_match("365")
  no_match("HLA00001")
  no_match("bp")
  no_match("A*")
  # genuinely absent allele
  no_match("A*99:99")
})

test_that(".matchAlleleIndex handles empty input", {
  expect_true(is.na(.matchAlleleIndex("A*01:01", character(0))))
})

test_that(".extractAlleles reads the calls, not every column of $data", {
  # the regression: $data[1, ] took covariate columns too, so a spreadsheet
  # carrying age and outcome handed "50" and "ok" to the binding predictor
  g <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                          age = 50, outcome = "ok"))
  expect_setequal(.extractAlleles(g), c("A*01:01", "A*02:01"))
  expect_false(any(c("50", "ok") %in% .extractAlleles(g)))
})

test_that(".extractAlleles reports calls that are not resolved alleles", {
  g <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A1",
                          B_1 = "B*07:02/B*07:03"))
  expect_warning(out <- .extractAlleles(g), "not resolved alleles")
  expect_identical(out, "A*01:01")
  expect_warning(.extractAlleles(g), "A1")
})

test_that(".extractAlleles stays quiet about expected absences", {
  g <- hlaGeno(data.frame(A_1 = "A*01:01", DRB3_1 = "DRBX*NNNN",
                          DRB4_1 = NA_character_))
  expect_silent(out <- .extractAlleles(g))
  expect_identical(out, "A*01:01")
})

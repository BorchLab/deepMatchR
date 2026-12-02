# Tests for the hla_genotype accessors.
#
# hlaGeno() now routes through the private constructor, so its objects carry a
# `calls` field. The derive-from-$data fallback still has to work, because an
# object saved before that change -- or hand-built by third-party code the way
# toSerology() used to -- has only `data` and `locus_present`. legacy_geno()
# below is that shape, and the first test pins the fallback against it.

make_geno <- function() {
  hlaGeno(data.frame(
    sample_id = c("P1", "P2", "P3"),
    A_1 = c("A*01:01", "A*02:01", "A*03:01"),
    A_2 = c("A*01:01", NA, "A*11:01"),
    B_1 = c("B*07:02/B*07:03", "B*08:01", "B*44:02"),
    DRB3_1 = c("DRBX*NNNN", "DRB3*01:01", "DRB3*02:02"),
    age = c(50, 61, 44),
    outcome = c("ok", "loss", "ok"),
    stringsAsFactors = FALSE
  ))
}

legacy_geno <- function() {
  # exactly the shape every hla_genotype had before the constructor landed
  structure(
    list(data = make_geno()$data, locus_present = c("A", "B", "DRB3")),
    class = "hla_genotype"
  )
}

test_that("accessors work on objects with no calls field (the $data fallback)", {
  old <- legacy_geno()
  expect_null(old$calls)
  expect_s3_class(hlaCalls(old), "data.table")
  expect_gt(nrow(hlaCalls(old)), 0L)

  # and the fallback agrees with the constructor on the same wide frame
  expect_equal(hlaCalls(old), hlaCalls(make_geno()))
  expect_equal(hlaSamples(old), hlaSamples(make_geno()))
  expect_equal(hlaLoci(old), hlaLoci(make_geno()))
  expect_equal(hlaAlleles(old), hlaAlleles(make_geno()))
})

test_that("hlaGeno now carries the normalized calls table", {
  geno <- make_geno()
  expect_s3_class(geno$calls, "data.table")
  expect_true(all(c("calls", "data", "locus_present") %in% names(geno)))
})

test_that("hlaSamples and hlaLoci read the real sample ids and loci", {
  geno <- make_geno()
  expect_equal(hlaSamples(geno), c("P1", "P2", "P3"))
  expect_equal(hlaLoci(geno), c("A", "B", "DRB3"))
  # the regression: metadata columns must not become loci
  expect_false(any(c("sample", "age", "outcome") %in% hlaLoci(geno)))
})

test_that("dim and dimnames describe samples by loci", {
  geno <- make_geno()
  expect_equal(dim(geno), c(3L, 3L))
  expect_equal(dimnames(geno), list(c("P1", "P2", "P3"), c("A", "B", "DRB3")))
})

test_that("hlaMeta derives covariates from non-allele columns", {
  geno <- make_geno()
  meta <- hlaMeta(geno)
  expect_true(all(c("age", "outcome") %in% colnames(meta)))
  expect_false(any(grepl("^A_|^B_|^DRB3_", colnames(meta))))
  expect_equal(nrow(meta), 3L)
})

test_that("hlaMeta<- validates row count", {
  geno <- make_geno()
  hlaMeta(geno) <- data.frame(score = 1:3)
  expect_equal(hlaMeta(geno)$score, 1:3)
  expect_error(suppressWarnings(hlaMeta(geno) <- data.frame(score = 1:2)),
               "one row per sample")
})

test_that("hlaMeta returns an empty frame when there are no covariates", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01"))
  expect_equal(nrow(hlaMeta(geno)), 1L)
  expect_equal(ncol(hlaMeta(geno)), 0L)
})

test_that("copyNumber counts resolved calls and reports gene absence as zero", {
  cn <- copyNumber(make_geno())
  expect_equal(cn["P1", "A"], 2L)     # homozygote, two resolved calls
  expect_equal(cn["P2", "A"], 1L)     # second slot untyped
  expect_equal(cn["P1", "DRB3"], 0L)  # DRBX*NNNN: typed, gene absent
  expect_equal(cn["P2", "DRB3"], 1L)
})

test_that("isHomozygous refuses to guess when the second slot is untyped", {
  hz <- isHomozygous(make_geno())
  expect_true(hz["P1", "A"])    # A*01:01 / A*01:01
  expect_false(hz["P3", "A"])   # A*03:01 / A*11:01
  # P2 has one resolved call and one untyped slot: not inferable either way
  expect_true(is.na(hz["P2", "A"]))
})

test_that("isAmbiguous flags ambiguity lists and NMDP codes only", {
  amb <- isAmbiguous(make_geno())
  expect_true(amb["P1", "B_1"])
  expect_false(amb["P2", "B_1"])
  expect_false(amb["P1", "A_1"])

  nmdp <- isAmbiguous(hlaGeno(data.frame(A_1 = "A*01:AB", A_2 = "A*02:01")))
  expect_true(nmdp[1, "A_1"])
  expect_false(nmdp[1, "A_2"])
})

test_that("typingResolution reports fields per call", {
  tr <- typingResolution(hlaGeno(data.frame(
    A_1 = "A*01:01:01:01", A_2 = "A*02:01", B_1 = "A1"
  )))
  expect_equal(tr[1, "A_1"], 4L)
  expect_equal(tr[1, "A_2"], 2L)
  expect_true(is.na(tr[1, "B_1"]))   # serologic, no field depth
})

test_that("hlaAlleles returns a sample-by-slot matrix", {
  geno <- make_geno()
  m <- hlaAlleles(geno)
  expect_true(is.matrix(m))
  expect_equal(rownames(m), c("P1", "P2", "P3"))
  expect_equal(m["P2", "A_1"], "A*02:01")
  # raw keeps the ambiguity string; canonical does not
  expect_equal(hlaAlleles(geno, raw = TRUE)["P1", "B_1"], "B*07:02/B*07:03")
  expect_true(is.na(hlaAlleles(geno, raw = FALSE)["P1", "B_1"]))
})

test_that("hlaAlleles restricts by locus and sample", {
  geno <- make_geno()
  expect_equal(colnames(hlaAlleles(geno, locus = "A")), c("A_1", "A_2"))
  expect_equal(rownames(hlaAlleles(geno, sample = "P1")), "P1")
})

test_that("imgtVersion round trips and defaults to NA", {
  geno <- make_geno()
  expect_true(is.na(imgtVersion(geno)))
  imgtVersion(geno) <- "3.57.0"
  expect_equal(imgtVersion(geno), "3.57.0")
})

test_that("subsetting preserves sample ids, loci and metadata", {
  geno <- make_geno()
  sub <- geno[1:2, "A"]
  expect_equal(hlaSamples(sub), c("P1", "P2"))
  expect_equal(hlaLoci(sub), "A")
  expect_equal(hlaMeta(sub)$age, c(50, 61))
  expect_s3_class(sub, "hla_genotype")
})

test_that("subsetting accepts character, numeric and logical indices", {
  geno <- make_geno()
  expect_equal(hlaSamples(geno[c("P1", "P3"), ]), c("P1", "P3"))
  expect_equal(hlaSamples(geno[c(TRUE, FALSE, TRUE), ]), c("P1", "P3"))
  expect_equal(hlaLoci(geno[, 1]), "A")
})

test_that("subsetting rejects unknown and out-of-bounds indices", {
  geno <- make_geno()
  expect_error(geno[, "DQB1"], "Unknown locus")
  expect_error(geno["nobody", ], "Unknown sample")
  expect_error(geno[99, ], "out of bounds")
  expect_error(geno[c(TRUE, FALSE), ], "must have length")
})

test_that("as.data.frame gives wide and long views", {
  geno <- make_geno()
  wide <- as.data.frame(geno)
  expect_true("sample_id" %in% colnames(wide))
  expect_equal(nrow(wide), 3L)

  long <- as.data.frame(geno, format = "long")
  expect_true(all(c("sample_id", "locus", "copy", "call_type") %in% colnames(long)))
  # the list column must not leak into a plain data.frame
  expect_false("candidates" %in% colnames(long))
})

test_that("summary reports per-locus call composition", {
  s <- summary(make_geno())
  expect_equal(s$locus, c("A", "B", "DRB3"))
  expect_equal(s$untyped[s$locus == "A"], 1L)       # P2 A_2
  expect_equal(s$ambiguous[s$locus == "B"], 1L)     # P1 B_1
  expect_equal(s$absent[s$locus == "DRB3"], 1L)     # P1 DRB3_1
})

test_that("accessors prefer a calls field when the object carries one", {
  geno <- make_geno()
  # a deliberately minimal calls table should win over $data
  geno$calls <- data.table::data.table(
    sample_id = "Z1", locus = "A", copy = 1L,
    allele = "A*68:01", allele_raw = "A*68:01",
    call_type = "allele", resolution = 2L,
    candidates = list("A*68:01"), locus_src = "A_1"
  )
  expect_equal(hlaSamples(geno), "Z1")
  expect_equal(hlaAlleles(geno)["Z1", "A_1"], "A*68:01")
})

test_that("locus filters are not shadowed by the data.table frame", {
  # Regression: `dt[dt$locus %in% locus]` evaluates `locus` against the COLUMN
  # inside data.table's `[`, so the filter silently matched everything.
  geno <- make_geno()
  expect_equal(colnames(hlaAlleles(geno, locus = "A")), c("A_1", "A_2"))
  expect_equal(colnames(hlaAlleles(geno, locus = c("A", "B"))),
               c("A_1", "A_2", "B_1"))
  expect_equal(colnames(hlaAlleles(geno, locus = "DRB3")), "DRB3_1")
  expect_equal(colnames(copyNumber(geno, loci = "A")), "A")
  expect_equal(colnames(isHomozygous(geno, loci = "B")), "B")
  # and the sample filter likewise
  expect_equal(rownames(hlaAlleles(geno, sample = c("P1", "P3"))), c("P1", "P3"))
})

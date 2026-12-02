# Tests for the load half of the pipeline (R/loadHLA.R).

wide_df <- data.frame(
  sample_id = c("P1", "P2"),
  A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*03:01", "A*02:01"),
  B_1 = c("B*07:02", "B*08:01"), B_2 = c("B*44:02", "B*15:01"),
  stringsAsFactors = FALSE
)

gl_vec <- c(
  P1 = "HLA-A*01:01+HLA-A*03:01^HLA-B*07:02+HLA-B*44:02",
  P2 = "HLA-A*02:01+HLA-A*02:01^HLA-B*08:01+HLA-B*15:01"
)

test_that("a data frame loads to one named calls table", {
  res <- loadHLA(wide_df, verbose = FALSE)
  expect_s3_class(res, "hla_calls_list")
  expect_length(res, 1L)
  expect_named(res, "input")
  expect_equal(colnames(res[[1]]), deepMatchR:::.CALLS_COLS)
  expect_equal(attr(res[[1]], "hla_format"), "wide")
  expect_true(is.na(attr(res[[1]], "hla_source")))
  expect_equal(unique(res[[1]]$sample_id), c("P1", "P2"))
})

test_that("GL Strings keep the names they arrive with", {
  calls <- loadHLA(gl_vec, verbose = FALSE)[[1]]
  expect_equal(unique(calls$sample_id), c("P1", "P2"))
  expect_equal(sort(unique(calls$locus)), c("A", "B"))
  expect_equal(nrow(calls), 8L)
})

test_that("a named list keeps its element names", {
  res <- loadHLA(list(cohortA = wide_df, cohortB = gl_vec), verbose = FALSE)
  expect_named(res, c("cohortA", "cohortB"))
  expect_equal(attr(res$cohortA, "hla_format"), "wide")
  expect_equal(attr(res$cohortB, "hla_format"), "glstring")
})

test_that("an unnamed list is numbered", {
  res <- loadHLA(list(wide_df, wide_df), verbose = FALSE)
  expect_named(res, c("input1", "input2"))
})

test_that("verbose naming reports the format per input", {
  expect_message(loadHLA(wide_df), "as format 'wide'")
  expect_message(loadHLA(gl_vec), "as format 'glstring'")
})

test_that("an explicit format skips detection", {
  # a serologic table read as wide finds no allele columns at all
  ser <- data.frame(A1 = "1", A2 = "3", stringsAsFactors = FALSE)
  expect_equal(nrow(loadHLA(ser, format = "wide", verbose = FALSE)[[1]]), 0L)
  expect_equal(nrow(loadHLA(ser, format = "serology", verbose = FALSE)[[1]]), 2L)
})

test_that("an unknown format is rejected before any reading happens", {
  expect_error(loadHLA(wide_df, format = "nope"), "Unknown format 'nope'")
  expect_error(loadHLA(wide_df, format = "nope"), "Registered formats")
  expect_error(loadHLA(wide_df, format = c("wide", "long")),
               "single format name")
})

test_that("the common long-format column aliases need no colmap", {
  aliased <- data.frame(
    subject_id = c("P1", "P1", "P2", "P2"),
    Gene = c("HLA-A", "HLA-A", "HLA-A", "HLA-A"),
    Typing = c("A*01:01", "A*03:01", "A*02:01", "A*02:01"),
    stringsAsFactors = FALSE
  )
  res <- loadHLA(aliased, verbose = FALSE)
  expect_equal(attr(res[[1]], "hla_format"), "long")
  expect_equal(unique(res[[1]]$sample_id), c("P1", "P2"))
  expect_equal(unique(res[[1]]$locus), "A")
})

test_that("colmap renames a long table whose columns match no alias", {
  odd <- data.frame(
    MRN = c("P1", "P1", "P2", "P2"),
    Lokus = c("HLA-A", "HLA-A", "HLA-A", "HLA-A"),
    Resultat = c("A*01:01", "A*03:01", "A*02:01", "A*02:01"),
    stringsAsFactors = FALSE
  )
  # nothing is recognizable without the map
  expect_error(loadHLA(odd, verbose = FALSE), "Could not determine")

  calls <- loadHLA(odd, format = "long",
                   colmap = list(sample_id = "MRN", locus = "Lokus",
                                 allele = "Resultat"),
                   verbose = FALSE)[[1]]
  expect_equal(unique(calls$sample_id), c("P1", "P2"))
  expect_equal(unique(calls$locus), "A")
  expect_equal(calls$copy, c(1L, 2L, 1L, 2L))
})

test_that("colmap pointing at a missing column is reported", {
  expect_error(
    loadHLA(wide_df, format = "long", colmap = list(locus = "nonesuch"),
            verbose = FALSE),
    "which is not a column of the input"
  )
})

test_that("colmap must be a list", {
  expect_error(loadHLA(wide_df, colmap = "sample_id"), "must be a named list")
})

test_that("a long table without locus and allele columns is reported", {
  df <- data.frame(locus = "A", stringsAsFactors = FALSE)
  expect_error(
    loadHLA(df, format = "long", verbose = FALSE),
    "needs a locus column and an allele column"
  )
})

test_that("a supplied copy column is honored, then renumbered within locus", {
  df <- data.frame(
    sample_id = c("P1", "P1"),
    locus = c("A", "A"),
    allele = c("A*03:01", "A*01:01"),
    copy = c(2L, 1L),
    stringsAsFactors = FALSE
  )
  calls <- loadHLA(df, format = "long", verbose = FALSE)[[1]]
  expect_equal(calls$copy, c(1L, 2L))
  expect_equal(calls$allele, c("A*01:01", "A*03:01"))
})

test_that("serologic copies are numbered per locus, not per column", {
  # DR1 and DR2 both map to DRB1 and must become copies 1 and 2 of it
  ser <- data.frame(DR1 = "17", DR2 = "4", stringsAsFactors = FALSE)
  calls <- loadHLA(ser, verbose = FALSE)[[1]]
  expect_equal(calls$locus, c("DRB1", "DRB1"))
  expect_equal(calls$copy, c(1L, 2L))
  expect_equal(calls$allele_raw, c("DR17", "DR4"))
  expect_equal(calls$locus_src, c("DR1", "DR2"))
})

test_that("a bare serologic number is prefixed, a prefixed one is left alone", {
  ser <- data.frame(A1 = "1", A2 = "A3", B1 = "Bw4", stringsAsFactors = FALSE)
  calls <- loadHLA(ser, verbose = FALSE)[[1]]
  raw <- stats::setNames(calls$allele_raw, calls$locus_src)
  expect_equal(unname(raw[["A1"]]), "A1")
  expect_equal(unname(raw[["A2"]]), "A3")
  expect_equal(unname(raw[["B1"]]), "Bw4")
})

test_that("empty and missing calls become untyped rows", {
  df <- data.frame(A_1 = "A*01:01", A_2 = NA_character_, B_1 = "",
                   stringsAsFactors = FALSE)
  calls <- loadHLA(df, verbose = FALSE)[[1]]
  expect_equal(sort(calls$call_type), c("allele", "untyped", "untyped"))
})

test_that("files are read and named after themselves", {
  dir <- withr::local_tempdir()
  csv <- file.path(dir, "cohort.csv")
  utils::write.csv(wide_df, csv, row.names = FALSE)

  res <- loadHLA(csv, verbose = FALSE)
  expect_named(res, "cohort")
  expect_equal(attr(res[[1]], "hla_source"), csv)
  expect_equal(unique(res[[1]]$sample_id), c("P1", "P2"))
})

test_that("a .gl file of '<id> <gl>' lines carries its identifiers", {
  dir <- withr::local_tempdir()
  gl_file <- file.path(dir, "typings.gl")
  writeLines(paste(names(gl_vec), unname(gl_vec)), gl_file)

  calls <- loadHLA(gl_file, verbose = FALSE)[[1]]
  expect_equal(unique(calls$sample_id), c("P1", "P2"))
})

test_that("a .gl file of bare GL Strings gets generated identifiers", {
  dir <- withr::local_tempdir()
  gl_file <- file.path(dir, "bare.gl")
  writeLines(unname(gl_vec), gl_file)

  calls <- loadHLA(gl_file, verbose = FALSE)[[1]]
  expect_equal(unique(calls$sample_id), c("sample1", "sample2"))
})

test_that("comments and blank lines in a .gl file are skipped", {
  dir <- withr::local_tempdir()
  gl_file <- file.path(dir, "commented.gl")
  writeLines(c("# header", "", unname(gl_vec)[1], ""), gl_file)

  calls <- loadHLA(gl_file, verbose = FALSE)[[1]]
  expect_equal(unique(calls$sample_id), "sample1")
})

test_that("a directory loads every readable file, each detected separately", {
  dir <- withr::local_tempdir()
  utils::write.csv(wide_df, file.path(dir, "wide.csv"), row.names = FALSE)
  writeLines(paste(names(gl_vec), unname(gl_vec)), file.path(dir, "gl.gl"))
  writeLines("ignore me", file.path(dir, "notes.md"))

  res <- loadHLA(dir, verbose = FALSE)
  expect_length(res, 2L)
  expect_setequal(names(res), c("wide", "gl"))
  expect_equal(attr(res$wide, "hla_format"), "wide")
  expect_equal(attr(res$gl, "hla_format"), "glstring")
})

test_that("a directory with nothing readable is reported", {
  dir <- withr::local_tempdir()
  writeLines("x", file.path(dir, "notes.md"))
  expect_error(loadHLA(dir, verbose = FALSE), "no files with a readable")
})

test_that("an unsupported extension is reported by name", {
  dir <- withr::local_tempdir()
  f <- file.path(dir, "typings.json")
  writeLines("{}", f)
  expect_error(loadHLA(f, verbose = FALSE), "unsupported extension 'json'")
})

test_that("bad input types are rejected", {
  expect_error(loadHLA(1:5), "must be a data frame")
  expect_error(loadHLA(character(0)), "resolved to nothing to read")
  expect_error(loadHLA(list()), "resolved to nothing to read")
})

test_that("printing a loaded list reports format, samples and loci", {
  res <- loadHLA(list(cohortA = wide_df), verbose = FALSE)
  out <- utils::capture.output(print(res))
  expect_true(any(grepl("HLA calls, as loaded", out)))
  expect_true(any(grepl("cohortA", out)))
  expect_true(any(grepl("format=wide", out)))
  expect_true(any(grepl("samples=2", out)))
  expect_true(any(grepl("combineHLA", out)))
})

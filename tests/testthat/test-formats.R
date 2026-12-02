# Tests for the format registry and scored detection (R/formats.R).

wide_df <- data.frame(
  sample_id = c("P1", "P2"),
  A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*03:01", "A*02:01"),
  B_1 = c("B*07:02", "B*08:01"), B_2 = c("B*44:02", "B*15:01"),
  stringsAsFactors = FALSE
)

long_df <- data.frame(
  sample_id = c("P1", "P1", "P2", "P2"),
  locus = c("A", "A", "A", "A"),
  allele = c("A*01:01", "A*03:01", "A*02:01", "A*02:01"),
  stringsAsFactors = FALSE
)

ser_df <- data.frame(
  sample_id = c("P1", "P2"),
  A1 = c("1", "2"), A2 = c("3", "2"),
  B1 = c("7", "8"), B2 = c("44", "62"),
  DR1 = c("17", "15"), DR2 = c("4", "7"),
  stringsAsFactors = FALSE
)

gl_vec <- c(
  P1 = "HLA-A*01:01+HLA-A*03:01^HLA-B*07:02+HLA-B*44:02",
  P2 = "HLA-A*02:01+HLA-A*02:01^HLA-B*08:01+HLA-B*15:01"
)

test_that("the four built-in formats are registered", {
  fmts <- hlaFormats()
  expect_s3_class(fmts, "data.frame")
  expect_true(all(c("wide", "long", "glstring", "serology") %in% fmts$format))
  expect_true(all(nzchar(fmts$description)))
})

test_that("each format wins detection on its own input", {
  expect_equal(detectHLAFormat(wide_df, verbose = FALSE)$format, "wide")
  expect_equal(detectHLAFormat(long_df, verbose = FALSE)$format, "long")
  expect_equal(detectHLAFormat(ser_df, verbose = FALSE)$format, "serology")
  expect_equal(detectHLAFormat(gl_vec, verbose = FALSE)$format, "glstring")
})

test_that("the competing formats score zero, not merely lower", {
  s <- detectHLAFormat(wide_df, verbose = FALSE)$scores
  expect_equal(unname(s[c("long", "serology", "glstring")]), c(0, 0, 0))

  s <- detectHLAFormat(ser_df, verbose = FALSE)$scores
  expect_equal(unname(s[["wide"]]), 0)
})

test_that("detection messages name the winning format", {
  expect_message(detectHLAFormat(wide_df), "wide")
})

test_that("a serologic value in an allele column is still the wide format", {
  df <- data.frame(A_1 = "1", A_2 = "2", stringsAsFactors = FALSE)
  expect_equal(detectHLAFormat(df, verbose = FALSE)$format, "wide")
  # and the call itself is classified as serology by the shared classifier
  calls <- loadHLA(df, verbose = FALSE)[[1]]
  expect_equal(unique(calls$call_type), "serology")
})

test_that("an allele in a serologic column disqualifies the serology format", {
  df <- data.frame(A1 = "A*01:01", A2 = "A*02:01", stringsAsFactors = FALSE)
  expect_equal(unname(detectHLAFormat(df, verbose = FALSE)$scores[["serology"]]), 0)
})

test_that("a single column of plain allele names is not a GL String", {
  df <- data.frame(typing = c("A*01:01", "A*02:01"), stringsAsFactors = FALSE)
  expect_equal(unname(detectHLAFormat(df, verbose = FALSE)$scores[["glstring"]]), 0)
})

test_that("a named GL String column is found", {
  df <- data.frame(sample_id = c("P1", "P2"), gl = unname(gl_vec),
                   stringsAsFactors = FALSE)
  expect_equal(detectHLAFormat(df, verbose = FALSE)$format, "glstring")
})

test_that("unrecognizable input errors with the registered format names", {
  df <- data.frame(x = 1:3, y = letters[1:3], stringsAsFactors = FALSE)
  det <- detectHLAFormat(df, verbose = FALSE)
  expect_true(is.na(det$format))
  expect_error(loadHLA(df, verbose = FALSE),
               "Could not determine the HLA input format")
  expect_error(loadHLA(df, verbose = FALSE), "glstring")
})

test_that("an ambiguous input errors with the ranked candidates", {
  registerHLAFormat("test_wide_clone", .detectWide, .parseWide,
                    description = "test only", overwrite = TRUE)
  on.exit(rm("test_wide_clone", envir = deepMatchR:::.hlaFormatRegistry),
          add = TRUE)

  det <- detectHLAFormat(wide_df, verbose = FALSE)
  expect_true(is.na(det$format))
  expect_error(loadHLA(wide_df, verbose = FALSE), "ambiguous between 2")
  # naming the format explicitly still works
  expect_silent(loadHLA(wide_df, format = "wide", verbose = FALSE))
})

test_that("registerHLAFormat validates its arguments", {
  expect_error(registerHLAFormat("", identity, identity), "non-empty string")
  expect_error(registerHLAFormat(c("a", "b"), identity, identity),
               "single non-empty string")
  expect_error(registerHLAFormat("x", "not a function", identity),
               "must both be functions")
  expect_error(registerHLAFormat("wide", .detectWide, .parseWide),
               "already registered")
  expect_silent(registerHLAFormat("wide", .detectWide, .parseWide,
                                  overwrite = TRUE))
})

test_that("a custom format need only return the minimum columns", {
  registerHLAFormat(
    "test_minimal",
    detect = function(x) if (is.data.frame(x) &&
                             identical(colnames(x), "mystery")) 1 else 0,
    parse = function(x, colmap = NULL) {
      data.frame(sample_id = "S1", locus = "A", copy = 1:2,
                 allele_raw = x$mystery, stringsAsFactors = FALSE)
    },
    description = "test only", overwrite = TRUE
  )
  on.exit(rm("test_minimal", envir = deepMatchR:::.hlaFormatRegistry),
          add = TRUE)

  calls <- loadHLA(data.frame(mystery = c("A*01:01", "A*02:01"),
                              stringsAsFactors = FALSE),
                   verbose = FALSE)[[1]]
  expect_equal(colnames(calls), deepMatchR:::.CALLS_COLS)
  expect_equal(calls$allele, c("A*01:01", "A*02:01"))
  expect_equal(calls$call_type, c("allele", "allele"))
  expect_equal(calls$resolution, c(2L, 2L))
  expect_equal(calls$copy, 1:2)
})

test_that("a parser missing a required column is reported, not propagated", {
  registerHLAFormat(
    "test_broken",
    detect = function(x) if (is.data.frame(x) &&
                             identical(colnames(x), "broken")) 1 else 0,
    parse = function(x, colmap = NULL) data.frame(allele_raw = "A*01:01"),
    description = "test only", overwrite = TRUE
  )
  on.exit(rm("test_broken", envir = deepMatchR:::.hlaFormatRegistry), add = TRUE)

  expect_error(loadHLA(data.frame(broken = 1), verbose = FALSE),
               "required column\\(s\\): sample_id, locus")
})

test_that("a parser returning a non-data-frame is reported", {
  registerHLAFormat(
    "test_notdf",
    detect = function(x) if (is.data.frame(x) &&
                             identical(colnames(x), "notdf")) 1 else 0,
    parse = function(x, colmap = NULL) "nope",
    description = "test only", overwrite = TRUE
  )
  on.exit(rm("test_notdf", envir = deepMatchR:::.hlaFormatRegistry), add = TRUE)

  expect_error(loadHLA(data.frame(notdf = 1), verbose = FALSE),
               "must return a data frame")
})

test_that("locus labels are normalized", {
  expect_equal(deepMatchR:::.normalizeLocus(c("HLA-DRB1", "DRB1*", "drb1",
                                              " A ", "HLA_B")),
               c("DRB1", "DRB1", "DRB1", "A", "B"))
})

test_that("serologic prefixes map to the locus they stand for", {
  m <- deepMatchR:::.SEROLOGY_PREFIX_LOCUS
  expect_equal(unname(m[["Cw"]]), "C")
  expect_equal(unname(m[["DR"]]), "DRB1")
  expect_equal(unname(m[["DQ"]]), "DQB1")
  expect_equal(unname(m[["DP"]]), "DPB1")
  # Bw is a public epitope of B, not a locus
  expect_equal(unname(m[["Bw"]]), "B")
})

test_that("an underscore separated column is never read as serologic", {
  expect_equal(deepMatchR:::.serologyCols(wide_df), character(0))
  expect_true(all(c("A1", "A2", "DR1") %in% deepMatchR:::.serologyCols(ser_df)))
})

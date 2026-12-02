# Tests for the normalized long-form calls schema and the wide<->long converters.
# All network-free.

test_that(".classifyCall distinguishes the call types", {
  ct <- function(x) .classifyCall(x)$call_type
  expect_equal(ct("A*01:01"), "allele")
  expect_equal(ct("A*01:01:01:01"), "allele")
  expect_equal(ct("A*01:01:01:02N"), "allele")      # expression suffix, still an allele
  expect_equal(ct("A*01:01P"), "p_group")
  expect_equal(ct("A*01:01:01G"), "g_group")
  expect_equal(ct("A*01:01/A*01:02"), "ambiguity_list")
  expect_equal(ct("A*01:AB"), "nmdp_code")
  expect_equal(ct("A1"), "serology")
  expect_equal(ct("Cw7"), "serology")
  expect_equal(ct("DRBX*NNNN"), "absent")
  expect_equal(ct("absent"), "absent")
  expect_equal(ct(NA_character_), "untyped")
  expect_equal(ct(""), "untyped")
  expect_equal(ct("   "), "untyped")
})

test_that(".classifyCall records resolution only for real alleles", {
  expect_equal(.classifyCall("A*01:01")$resolution, 2L)
  expect_equal(.classifyCall("A*01:01:01")$resolution, 3L)
  expect_equal(.classifyCall("A*01:01:01:01")$resolution, 4L)
  expect_true(is.na(.classifyCall("A1")$resolution))
  expect_true(is.na(.classifyCall(NA_character_)$resolution))
  expect_true(is.na(.classifyCall("A*01:AB")$resolution))
})

test_that(".classifyCall keeps the canonical allele only when unambiguous", {
  expect_equal(.classifyCall("A*01:01")$allele, "A*01:01")
  # anything not resolved to one allele has no canonical value
  expect_true(is.na(.classifyCall("A*01:01/A*01:02")$allele))
  expect_true(is.na(.classifyCall("A*01:AB")$allele))
  expect_true(is.na(.classifyCall("A1")$allele))
  expect_true(is.na(.classifyCall("DRBX*NNNN")$allele))
})

test_that(".expandAmbiguityString handles full and shorthand forms", {
  expect_equal(.expandAmbiguityString("A*01:01/A*01:02"),
               c("A*01:01", "A*01:02"))
  # shorthand: later alternatives omit locus and leading fields
  expect_equal(.expandAmbiguityString("A*01:01/02"),
               c("A*01:01", "A*01:02"))
  expect_equal(.expandAmbiguityString("A*01:01/02/03"),
               c("A*01:01", "A*01:02", "A*01:03"))
  expect_equal(.expandAmbiguityString("A*01:01"), "A*01:01")
})

test_that(".wideToCalls separates homozygosity from an unreported second allele", {
  df <- data.frame(sample_id = c("P1", "P2"),
                   A_1 = c("A*01:01", "A*02:01"),
                   A_2 = c("A*01:01", NA),
                   stringsAsFactors = FALSE)
  calls <- .wideToCalls(df)
  p1 <- calls[calls$sample_id == "P1" & calls$locus == "A"]
  p2 <- calls[calls$sample_id == "P2" & calls$locus == "A"]
  expect_equal(sort(p1$call_type), c("allele", "allele"))
  expect_equal(sort(p2$call_type), c("allele", "untyped"))
})

test_that(".wideToCalls distinguishes an absent gene from an untyped slot", {
  df <- data.frame(DRB3_1 = c("DRBX*NNNN", "DRB3*01:01", NA),
                   stringsAsFactors = FALSE)
  calls <- .wideToCalls(df)
  expect_equal(calls$call_type, c("absent", "allele", "untyped"))
})

test_that(".wideToCalls routes non-allele columns away from loci", {
  df <- data.frame(sample_id = "P1", A_1 = "A*01:01",
                   age = 50, outcome = "ok", stringsAsFactors = FALSE)
  calls <- .wideToCalls(df)
  expect_equal(unique(calls$locus), "A")
  expect_false(any(c("sample", "age", "outcome") %in% calls$locus))
})

test_that(".wideToCalls uses a sample id column when present, else generates ids", {
  with_id <- .wideToCalls(data.frame(sample_id = c("X", "Y"),
                                     A_1 = c("A*01:01", "A*02:01"),
                                     stringsAsFactors = FALSE))
  expect_equal(unique(with_id$sample_id), c("X", "Y"))

  without <- .wideToCalls(data.frame(A_1 = c("A*01:01", "A*02:01"),
                                     stringsAsFactors = FALSE))
  expect_equal(unique(without$sample_id), c("sample1", "sample2"))
})

test_that(".wideToCalls rejects duplicate sample ids", {
  df <- data.frame(sample_id = c("P1", "P1"),
                   A_1 = c("A*01:01", "A*02:01"), stringsAsFactors = FALSE)
  expect_error(.wideToCalls(df), "unique")
})

test_that(".wideToCalls returns an empty table when there are no allele columns", {
  calls <- .wideToCalls(data.frame(age = 1:2, outcome = c("a", "b")))
  expect_equal(nrow(calls), 0L)
  expect_true(all(.CALLS_COLS %in% colnames(calls)))
})

test_that(".wideToCalls has the documented schema", {
  calls <- .wideToCalls(data.frame(A_1 = "A*01:01"))
  expect_equal(colnames(calls), .CALLS_COLS)
  expect_type(calls$sample_id, "character")
  expect_type(calls$copy, "integer")
  expect_type(calls$resolution, "integer")
  expect_type(calls$candidates, "list")
  expect_true(all(calls$call_type %in% .CALL_TYPES))
})

test_that("wide -> long -> wide round trips the raw values", {
  df <- data.frame(
    A_1 = c("A*01:01", "A*02:01"),
    A_2 = c("A*01:01", NA),
    B_1 = c("B*07:02/B*07:03", "B*08:01"),
    DRB3_1 = c("DRBX*NNNN", "DRB3*01:01"),
    stringsAsFactors = FALSE
  )
  back <- .callsToWide(.wideToCalls(df), loci = c("A", "B", "DRB3"))
  expect_equal(colnames(back), c("A_1", "A_2", "B_1", "DRB3_1"))
  for (cn in colnames(back)) {
    expect_equal(back[[cn]], df[[cn]], info = cn)
  }
})

test_that("classifying distinct values once gives the same table as per cell", {
  # .wideToCalls classifies unique raw values and indexes back; this pins that
  # the dedup, including its NA handling, matches a straight per-cell pass.
  df <- data.frame(
    sample_id = paste0("s", 1:4),
    A_1 = c("A*01:01", "A*01:01", NA, "A1"),
    A_2 = c("A*02:01", "A*01:01", "A*02:01:01:01", ""),
    DRB3_1 = c("DRBX*NNNN", NA, "DRB3*01:01", "DRBX*NNNN"),
    stringsAsFactors = FALSE
  )
  got <- .wideToCalls(df)

  per_cell <- do.call(rbind, lapply(c("A_1", "A_2", "DRB3_1"), function(cn) {
    cls <- lapply(as.character(df[[cn]]), .classifyCall)
    data.frame(
      sample_id = df$sample_id,
      locus = .locusOf(cn),
      copy = as.integer(sub("^.*_([0-9]+)$", "\\1", cn)),
      allele = vapply(cls, function(z) z$allele, character(1)),
      call_type = vapply(cls, function(z) z$call_type, character(1)),
      stringsAsFactors = FALSE
    )
  }))
  per_cell <- per_cell[order(per_cell$sample_id, per_cell$locus,
                             per_cell$copy), ]

  expect_identical(got$allele, per_cell$allele)
  expect_identical(got$call_type, per_cell$call_type)
  # and the distinct call types are all represented, so this is a real check
  expect_setequal(unique(got$call_type),
                  c("allele", "serology", "absent", "untyped"))
})

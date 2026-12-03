# tests/testthat/test-mac.R
#
# The NMDP registry is a 50 MB download that is not redistributable, so every
# test here builds a small registry in the published layout and points the
# cache at it. The layouts are copied from the real files:
#
#   alpha.v3.txt  "LAST UPDATED: ..." / *<tab>CODE<tab>SUBTYPE / rows
#   numer.v3.txt  "LAST UPDATED: ..." / CODE<tab>SUBTYPE / rows
#
# The two codes used throughout are the two kinds that exist. AB's subtype
# list is second fields; BM's is complete designations, which is what makes a
# code able to span antigen groups.

.macAlphaText <- function() {
  c("\"LAST UPDATED: 01/02/26\"",
    "*\tCODE\tSUBTYPE",
    "",
    "\tAB\t01/02",
    "*\tBM\t13:05/13:06/14:05",
    "\tZZ\t9999")
}

.macNumerText <- function() {
  c("\"LAST UPDATED: 01/02/26\"",
    "CODE\tSUBTYPE",
    "",
    "AB\t01/02",
    "BM\t13:05/13:06/14:05",
    "ZZ\t9999")
}

.withMacCache <- function(code, lines = .macAlphaText()) {
  dir <- withr::local_tempdir(.local_envir = parent.frame())
  saveRDS(deepMatchR:::.parseMacTable(lines),
          file.path(dir, "mac_cache.rds"))
  deepMatchR:::.resetMacCache()
  withr::defer(deepMatchR:::.resetMacCache(), envir = parent.frame())
  testthat::with_mocked_bindings(
    .getWmdaCacheDir = function(...) dir,
    code
  )
}

# ---------------------------------------------------------------------------
# Reading the registry
# ---------------------------------------------------------------------------

test_that("the registry parser reads both published layouts", {
  a <- deepMatchR:::.parseMacTable(.macAlphaText())
  n <- deepMatchR:::.parseMacTable(.macNumerText())
  expect_identical(a$code, c("AB", "BM", "ZZ"))
  expect_identical(a$subtype, c("01/02", "13:05/13:06/14:05", "9999"))
  # The three-column and two-column spellings carry the same registry, so the
  # parsed tables must be identical apart from nothing at all.
  expect_identical(as.data.frame(a), as.data.frame(n))
  expect_identical(attr(a, "last_updated"), "01/02/26")
  expect_identical(data.table::key(a), "code")
})

test_that("the registry parser rejects a layout it does not know", {
  expect_error(deepMatchR:::.parseMacTable(c("header", "A,01/02")),
               "no 'CODE")
  expect_error(deepMatchR:::.parseMacTable("only one line"),
               "no data rows")
  expect_error(
    deepMatchR:::.parseMacTable(c("\"LAST UPDATED: 1\"", "CODE\tSUBTYPE",
                                  "\t")),
    "No usable code rows"
  )
})

test_that("the registry parser drops rows whose code is not alphabetic", {
  tab <- deepMatchR:::.parseMacTable(
    c("\"LAST UPDATED: 1\"", "CODE\tSUBTYPE", "AB\t01/02", "01\t02/03")
  )
  expect_identical(tab$code, "AB")
})

test_that("a zip archive is unpacked", {
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "numer.v3.txt")
  writeLines(.macNumerText(), txt)
  zip <- file.path(dir, "numer.v3.zip")
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  ok <- tryCatch({
    utils::zip(zip, "numer.v3.txt", flags = "-qj")
    file.exists(zip)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  skip_if_not(isTRUE(ok), "no zip utility available")
  expect_identical(deepMatchR:::.readMacArchive(zip), .macNumerText())
})

test_that("expandMAC says what to do when nothing is cached", {
  dir <- withr::local_tempdir()
  deepMatchR:::.resetMacCache()
  withr::defer(deepMatchR:::.resetMacCache())
  testthat::with_mocked_bindings(
    .getWmdaCacheDir = function(...) dir,
    expect_error(expandMAC("A*01:AB", verbose = FALSE), "updateMACData")
  )
})

test_that("updateMACData loads a local file and refuses a missing one", {
  dir <- withr::local_tempdir()
  txt <- file.path(dir, "mac.txt")
  writeLines(.macNumerText(), txt)
  cache <- withr::local_tempdir()
  expect_message(updateMACData(cache_dir = cache, url = txt),
                 "Cached 3 codes")
  expect_true(file.exists(file.path(cache, "mac_cache.rds")))
  # A second call is a no-op without force, so a user cannot lose a cache by
  # re-running it.
  expect_message(updateMACData(cache_dir = cache, url = txt),
                 "already present")
  expect_error(updateMACData(cache_dir = cache, url = file.path(dir, "nope"),
                             force = TRUE),
               "does not exist")
})

# ---------------------------------------------------------------------------
# What counts as a code
# ---------------------------------------------------------------------------

test_that("only a two-field name with an alphabetic second field is a code", {
  p <- deepMatchR:::.macParts(c("A*01:AB", "A*01:01", "A*01:01:AB",
                                "A*AB", "junk", NA, "HLA-A*01:AB"))
  expect_identical(p$is_mac, c(TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE))
  expect_identical(p$locus[1L], "A")
  expect_identical(p$field1[1L], "01")
  expect_identical(p$code[1L], "AB")
  # The GL String prefix is part of the locus, and expansion puts it back.
  expect_identical(p$locus[7L], "HLA-A")
})

test_that("a lowercase code is read as the registry writes it", {
  p <- deepMatchR:::.macParts("A*01:ab")
  expect_true(p$is_mac)
  expect_identical(p$code, "AB")
})

# ---------------------------------------------------------------------------
# Expansion
# ---------------------------------------------------------------------------

test_that("a second-field code fills the field it occupies", {
  .withMacCache({
    out <- expandMAC("A*01:AB", verbose = FALSE)
    expect_true(out$is_mac)
    expect_identical(out$code, "AB")
    expect_identical(out$expansion[[1L]], c("A*01:01", "A*01:02"))
    expect_identical(out$n_alleles, 2L)
    expect_identical(out$n_dropped, 0L)
  })
})

test_that("a complete-designation code replaces both fields", {
  .withMacCache({
    # This is the case that matters: BM spans DRB1*13 and DRB1*14, so an
    # expansion that forced the written first field back on would lose 14:05.
    out <- expandMAC("DRB1*13:BM", verbose = FALSE)
    expect_identical(out$expansion[[1L]],
                     c("DRB1*13:05", "DRB1*13:06", "DRB1*14:05"))
    expect_identical(out$n_alleles, 3L)
  })
})

test_that("expansion is filtered against the current allele list", {
  .withMacCache({
    # ZZ names the second field 9999, which no A allele has.
    out <- expandMAC("A*01:ZZ", verbose = FALSE)
    expect_identical(out$n_alleles, 0L)
    expect_identical(out$n_dropped, 1L)

    unfiltered <- expandMAC("A*01:ZZ", filter = FALSE, verbose = FALSE)
    expect_identical(unfiltered$expansion[[1L]], "A*01:9999")
    expect_identical(unfiltered$n_dropped, 0L)
  })
})

test_that("a code the registry does not hold expands to nothing", {
  .withMacCache({
    out <- expandMAC("A*01:QQ", verbose = FALSE)
    expect_true(out$is_mac)
    expect_identical(out$n_alleles, 0L)
    expect_identical(out$expansion[[1L]], character(0))
    expect_message(expandMAC("A*01:QQ"), "not in the registry")
  })
})

test_that("non-codes pass through untouched", {
  .withMacCache({
    out <- expandMAC(c("A*01:01", "A*01:AB", "junk"), verbose = FALSE)
    expect_identical(out$is_mac, c(FALSE, TRUE, FALSE))
    expect_identical(out$expansion[[1L]], character(0))
    expect_identical(out$expansion[[3L]], character(0))
    expect_true(is.na(out$n_alleles[1L]))
  })
})

test_that("expandMAC keeps input order and handles empty input", {
  .withMacCache({
    out <- expandMAC(c("A*01:AB", "A*01:01", "A*01:AB"), verbose = FALSE)
    expect_identical(out$allele, c("A*01:AB", "A*01:01", "A*01:AB"))
    expect_identical(out$expansion[[1L]], out$expansion[[3L]])
  })
  empty <- expandMAC(character(0), verbose = FALSE)
  expect_identical(nrow(empty), 0L)
  expect_true("expansion" %in% names(empty))
})

test_that("expandMAC short-circuits when there is nothing to expand", {
  # No registry cached at all: a vector with no codes in it must still work,
  # because loading the registry for nothing would make the common case need
  # a 50 MB download.
  dir <- withr::local_tempdir()
  deepMatchR:::.resetMacCache()
  withr::defer(deepMatchR:::.resetMacCache())
  testthat::with_mocked_bindings(
    .getWmdaCacheDir = function(...) dir,
    {
      out <- expandMAC(c("A*01:01", "B*07:02"), verbose = FALSE)
      expect_false(any(out$is_mac))
      expect_message(expandMAC("A*01:01"), "No multiple-allele codes")
    }
  )
})

test_that("expandMAC reports the registry date", {
  .withMacCache(expect_message(expandMAC("A*01:AB"), "01/02/26"))
})

# ---------------------------------------------------------------------------
# On an hla_genotype
# ---------------------------------------------------------------------------

test_that("expandMAC fills the candidates of nmdp_code calls", {
  .withMacCache({
    geno <- hlaGeno(data.frame(A_1 = "A*01:AB", A_2 = "A*02:01",
                               stringsAsFactors = FALSE))
    before <- hlaCalls(geno)
    expect_identical(before$call_type, c("nmdp_code", "allele"))
    expect_identical(lengths(before$candidates), c(0L, 1L))

    after <- expandMAC(geno, verbose = FALSE)
    calls <- hlaCalls(after)
    # An expanded code is an ambiguity list: the candidates are known, the
    # single allele still is not.
    expect_identical(calls$call_type, c("ambiguity_list", "allele"))
    expect_identical(calls$candidates[[1L]], c("A*01:01", "A*01:02"))
    expect_identical(calls$resolution[1L], 2L)
    expect_true(is.na(calls$allele[1L]))
    # The raw string is the record of what the laboratory sent.
    expect_identical(calls$allele_raw[1L], "A*01:AB")
  })
})

test_that("an unresolvable code stays typed as a code", {
  .withMacCache({
    geno <- hlaGeno(data.frame(A_1 = "A*01:QQ", A_2 = "A*02:01",
                               stringsAsFactors = FALSE))
    after <- expandMAC(geno, verbose = FALSE)
    # "we know it is a code and we could not expand it" is the honest label.
    expect_identical(hlaCalls(after)$call_type[1L], "nmdp_code")
  })
})

test_that("an object with no codes comes back unchanged", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                             stringsAsFactors = FALSE))
  expect_message(out <- expandMAC(geno), "No calls typed as")
  expect_identical(hlaCalls(out), hlaCalls(geno))
})

test_that("expandMAC survives a round trip through the object", {
  .withMacCache({
    geno <- hlaGeno(data.frame(
      sample_id = c("s1", "s2"),
      A_1 = c("A*01:AB", "A*01:01"),
      A_2 = c("A*02:01", "A*03:01"),
      stringsAsFactors = FALSE
    ))
    after <- expandMAC(geno, verbose = FALSE)
    expect_identical(hlaSamples(after), c("s1", "s2"))
    expect_identical(hlaLoci(after), "A")
    # isAmbiguous() reports per copy, so the column is the slot the code was
    # in, not the locus.
    amb <- isAmbiguous(after)
    expect_true(amb["s1", "A_1"])
    expect_false(amb["s2", "A_1"])
  })
})

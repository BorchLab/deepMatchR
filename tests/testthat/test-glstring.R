# GL String parsing and serialization. Network-free.

test_that("parseGLString handles a multi-locus genotype", {
  p <- parseGLString("HLA-A*01:01+HLA-A*02:01^HLA-B*07:02+HLA-B*08:01")
  expect_equal(nrow(p), 4L)
  expect_equal(unique(p$locus), c("A", "B"))
  expect_equal(p$allele, c("A*01:01", "A*02:01", "B*07:02", "B*08:01"))
  expect_equal(p$copy, c(1L, 2L, 1L, 2L))
  expect_true(all(p$call_type == "allele"))
})

test_that("parseGLString strips the HLA- prefix", {
  p <- parseGLString("HLA-A*01:01+HLA-A*02:01")
  expect_equal(p$locus, c("A", "A"))
  expect_false(any(grepl("^HLA-", p$allele)))
  # an unprefixed string parses identically
  expect_equal(parseGLString("A*01:01+A*02:01")$allele, p$allele)
})

test_that("parseGLString turns an allele list into candidates", {
  p <- parseGLString("HLA-A*01:01/HLA-A*01:02+HLA-A*02:01")
  expect_equal(p$call_type, c("ambiguity_list", "allele"))
  expect_true(is.na(p$allele[1]))
  expect_equal(p$allele_raw[1], "A*01:01/A*01:02")
  expect_equal(p$candidates[[1]], c("A*01:01", "A*01:02"))
})

test_that("parseGLString reports genotype-level ambiguity instead of dropping it silently", {
  p <- parseGLString("HLA-A*01:01+HLA-A*02:01|HLA-A*01:02+HLA-A*02:01")
  # a row-per-copy table cannot hold a disjunction of whole genotypes, so the
  # first alternative is kept and the count is surfaced
  expect_equal(attr(p, "n_genotypes"), c(sample1 = 2L))
  expect_equal(nrow(p), 2L)
  expect_equal(p$allele, c("A*01:01", "A*02:01"))
})

test_that("parseGLString keeps phase as an aligned attribute", {
  p <- parseGLString("HLA-A*01:01~HLA-B*07:02+HLA-A*02:01~HLA-B*08:01")
  # regression: the attribute was lifted before the rows were ordered, so it
  # described the wrong rows
  expect_equal(
    data.frame(locus = p$locus, copy = p$copy, phase = attr(p, "phase")),
    data.frame(locus = c("A", "A", "B", "B"), copy = c(1L, 2L, 1L, 2L),
               phase = c("h1", "h2", "h1", "h2"))
  )
  # an unphased genotype has no phase groups
  expect_true(all(is.na(attr(parseGLString("A*01:01+A*02:01"), "phase"))))
})

test_that("parseGLString numbers copies within each locus", {
  p <- parseGLString("HLA-A*01:01+HLA-A*02:01^HLA-DRB1*03:01+HLA-DRB1*04:01")
  expect_equal(p$copy[p$locus == "A"], c(1L, 2L))
  expect_equal(p$copy[p$locus == "DRB1"], c(1L, 2L))
})

test_that("parseGLString takes sample ids from names or the argument", {
  expect_equal(unique(parseGLString(c(P1 = "A*01:01+A*02:01"))$sample_id), "P1")
  expect_equal(
    unique(parseGLString("A*01:01+A*02:01", sample_id = "X9")$sample_id), "X9")
  expect_equal(unique(parseGLString("A*01:01+A*02:01")$sample_id), "sample1")
})

test_that("parseGLString handles several samples at once", {
  p <- parseGLString(c(P1 = "A*01:01+A*02:01", P2 = "A*03:01+A*11:01"))
  expect_equal(unique(p$sample_id), c("P1", "P2"))
  expect_equal(nrow(p), 4L)
})

test_that("parseGLString validates its inputs", {
  expect_error(parseGLString(123), "character vector")
  expect_error(parseGLString(c("A*01:01", "A*02:01"), sample_id = "only_one"),
               "same length")
  expect_error(parseGLString(c(P1 = "A*01:01", P1 = "A*02:01")), "unique")
})

test_that("parseGLString handles empty and blank input", {
  expect_equal(nrow(parseGLString(character(0))), 0L)
  expect_equal(nrow(parseGLString("")), 0L)
  expect_equal(nrow(parseGLString(NA_character_)), 0L)
})

test_that("asGLString renders a genotype", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                             B_1 = "B*07:02", B_2 = "B*08:01"))
  expect_equal(unname(asGLString(geno)),
               "HLA-A*01:01+HLA-A*02:01^HLA-B*07:02+HLA-B*08:01")
  expect_equal(unname(asGLString(geno, prefix = FALSE)),
               "A*01:01+A*02:01^B*07:02+B*08:01")
})

test_that("asGLString omits untyped and absent slots", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = NA_character_,
                             DRB3_1 = "DRBX*NNNN"))
  expect_equal(unname(asGLString(geno)), "HLA-A*01:01")
})

test_that("asGLString preserves ambiguity lists", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01/A*01:02", A_2 = "A*02:01"))
  expect_equal(unname(asGLString(geno)),
               "HLA-A*01:01/HLA-A*01:02+HLA-A*02:01")
})

test_that("asGLString is named by sample and can be restricted", {
  geno <- hlaGeno(data.frame(sample_id = c("P1", "P2"),
                             A_1 = c("A*01:01", "A*03:01"),
                             A_2 = c("A*02:01", "A*11:01"),
                             stringsAsFactors = FALSE))
  s <- asGLString(geno)
  expect_equal(names(s), c("P1", "P2"))
  expect_equal(names(asGLString(geno, sample = "P2")), "P2")
})

test_that("asGLString rejects input that is not calls-shaped", {
  expect_error(asGLString(data.frame(nope = 1)), "normalized calls table")
})

test_that("GL String round trips through the calls table", {
  geno <- hlaGeno(data.frame(
    A_1 = "A*01:01", A_2 = "A*02:01",
    B_1 = "B*07:02/B*07:03", B_2 = "B*08:01",
    DRB1_1 = "DRB1*03:01", DRB1_2 = "DRB1*04:01"
  ))
  back <- parseGLString(asGLString(geno))
  orig <- hlaCalls(geno)
  expect_equal(sort(back$allele_raw), sort(orig$allele_raw))
  expect_equal(sort(unique(back$locus)), sort(unique(orig$locus)))
  expect_equal(sort(back$call_type), sort(orig$call_type))
})

test_that("asGLString accepts a bare calls table as well as an object", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  expect_equal(asGLString(hlaCalls(geno)), asGLString(geno))
})

test_that("serologic calls are dropped from a GL String, with a warning", {
  ser <- data.frame(sample_id = "P1", A1 = "1", A2 = "3",
                    stringsAsFactors = FALSE)
  geno <- combineHLA(loadHLA(ser, verbose = FALSE), verbose = FALSE)

  expect_warning(gl <- asGLString(geno), "no GL String representation")
  expect_warning(asGLString(geno), "Dropped 2 serologic call")
  # nothing writable at all, so NA rather than an empty string that would
  # re-parse as a locus named "A1"
  expect_true(is.na(gl[["P1"]]))
})

test_that("a mixed object writes only its allele calls", {
  mixed <- data.frame(sample_id = "P1", A_1 = "A*01:01", A_2 = "A*02:01",
                      B1 = "7", stringsAsFactors = FALSE)
  calls <- rbind(
    loadHLA(mixed[, c("sample_id", "A_1", "A_2")], format = "wide",
            verbose = FALSE)[[1]],
    loadHLA(mixed[, c("sample_id", "B1")], format = "serology",
            verbose = FALSE)[[1]]
  )
  geno <- combineHLA(calls, verbose = FALSE)

  expect_warning(gl <- asGLString(geno), "serologic")
  expect_equal(unname(gl[["P1"]]), "HLA-A*01:01+HLA-A*02:01")
  expect_false(grepl("B7", gl[["P1"]], fixed = TRUE))
})

test_that("an entirely untyped sample yields NA, not an empty string", {
  geno <- hlaGeno(data.frame(A_1 = NA_character_, A_2 = "",
                             stringsAsFactors = FALSE))
  expect_true(is.na(asGLString(geno)[[1]]))
})

test_that("an allele-only object still round trips without warning", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                             B_1 = "B*07:02", B_2 = "B*08:01",
                             stringsAsFactors = FALSE))
  expect_silent(gl <- asGLString(geno))
  back <- parseGLString(gl)
  expect_equal(back$allele, c("A*01:01", "A*02:01", "B*07:02", "B*08:01"))
  expect_equal(sort(unique(back$locus)), c("A", "B"))
})

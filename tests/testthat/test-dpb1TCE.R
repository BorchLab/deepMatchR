# tests/testthat/test-dpb1TCE.R
#
# These run against the bundled IPD-IMGT/HLA assignment table, so they need no
# network and no mocked IMGT set. The specific alleles used below are the ones
# the TCE literature and the IPD worked examples use, so the expected groups
# are checkable against the published algorithm rather than against this
# implementation.

# ---------------------------------------------------------------------------
# The bundled table
# ---------------------------------------------------------------------------

test_that("the bundled TCE table has the shape dpb1TCE relies on", {
  tbl <- deepMatchR:::.loadDpb1Tce()
  expect_true(all(c("allele", "tce_group", "core") %in% colnames(tbl)))
  expect_true(all(tbl$tce_group %in% 1:3))
  expect_false(anyNA(tbl$tce_group))
  expect_false(anyDuplicated(tbl$allele) > 0L)
  expect_true(all(grepl("^DPB1\\*[0-9]+:[0-9]+$", tbl$allele)))
  # core / non-core is a group 3 annotation only.
  expect_true(all(is.na(tbl$core[tbl$tce_group != 3L])))
  expect_false(anyNA(tbl$core[tbl$tce_group == 3L]))
  expect_true(all(tbl$core[tbl$tce_group == 3L] %in% c("core", "non-core")))
  # The IPD release is recorded, so a result can say what it was built from.
  expect_true(nzchar(attr(tbl, "imgt_version")))
})

test_that("the table reproduces the published group assignments", {
  g <- dpb1TCE(c("DPB1*09:01", "DPB1*10:01", "DPB1*17:01",
                 "DPB1*03:01", "DPB1*14:01", "DPB1*45:01",
                 "DPB1*02:01", "DPB1*04:01", "DPB1*04:02", "DPB1*05:01"),
               verbose = FALSE)
  # Group 1 (most immunogenic), group 2, group 3 -- the canonical examples.
  expect_identical(g$tce_group, c(1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L, 3L, 3L))
})

# ---------------------------------------------------------------------------
# .alleleSuffix()
# ---------------------------------------------------------------------------

test_that(".alleleSuffix reads expression suffixes and not group letters", {
  expect_identical(
    deepMatchR:::.alleleSuffix(c("DPB1*04:01", "DPB1*04:01:01:24N",
                                 "A*01:01Q", "A*24:02:01:02L",
                                 "A*01:01P", "A*01:01:01G", NA)),
    c("", "N", "Q", "L", "", "", NA_character_)
  )
})

# ---------------------------------------------------------------------------
# The character method
# ---------------------------------------------------------------------------

test_that("dpb1TCE returns group and core annotation per allele", {
  out <- dpb1TCE(c("DPB1*09:01", "DPB1*04:01", "DPB1*03:01"), verbose = FALSE)
  expect_identical(colnames(out), c("allele", "tce_group", "core"))
  expect_identical(out$tce_group, c(1L, 3L, 2L))
  expect_true(out$core[2L] %in% c("core", "non-core"))
  expect_true(is.na(out$core[1L]))
  expect_true(nzchar(attr(out, "imgt_version")))
})

test_that("a null allele is not given the group of its truncation", {
  # DPB1*04:01:01:24N truncates to DPB1*04:01, which is a group 3 protein.
  # Reading the suffix before truncating is the only thing stopping a null
  # allele from inheriting it, and this is the one allele in the current
  # release where the collision actually happens.
  expect_identical(dpb1TCE("DPB1*04:01", verbose = FALSE)$tce_group, 3L)
  expect_true(is.na(dpb1TCE("DPB1*04:01:01:24N", verbose = FALSE)$tce_group))
  expect_message(dpb1TCE("DPB1*04:01:01:24N"), "express no protein")
})

test_that("dpb1TCE resolves longer allele names to their protein", {
  expect_identical(
    dpb1TCE(c("DPB1*04:01:01:01", "DPB1*04:01:01", "DPB1*04:01"),
            verbose = FALSE)$tce_group,
    c(3L, 3L, 3L)
  )
})

test_that("unassigned and non-DPB1 names are NA and reported", {
  expect_message(
    out <- dpb1TCE(c("DPB1*04:01", "DPB1*9999:01", "A*01:01")),
    "no TCE assignment"
  )
  expect_identical(out$tce_group, c(3L, NA_integer_, NA_integer_))
  expect_identical(nrow(dpb1TCE(character(0), verbose = FALSE)), 0L)
})

# ---------------------------------------------------------------------------
# The genotype method
# ---------------------------------------------------------------------------

test_that("dpb1TCE reduces a sample to its most immunogenic group", {
  geno <- hlaGeno(data.frame(
    DPB1_1 = c("DPB1*04:01", "DPB1*03:01", "DPB1*09:01"),
    DPB1_2 = c("DPB1*04:02", "DPB1*04:01", "DPB1*03:01")
  ))
  out <- dpb1TCE(geno, verbose = FALSE)
  expect_identical(
    colnames(out),
    c("sample_id", "allele_1", "allele_2", "group_1", "group_2",
      "core_1", "core_2", "tce_group")
  )
  expect_identical(out$group_1, c(3L, 2L, 1L))
  expect_identical(out$group_2, c(3L, 3L, 2L))
  # The lower number is the more immunogenic group and wins.
  expect_identical(out$tce_group, c(3L, 2L, 1L))
})

test_that("an unassigned allele drops out of the minimum, not the sample", {
  geno <- hlaGeno(data.frame(
    DPB1_1 = c("DPB1*03:01", "DPB1*9999:01"),
    DPB1_2 = c("DPB1*9999:01", "DPB1*9998:01")
  ))
  out <- dpb1TCE(geno, verbose = FALSE)
  expect_identical(out$tce_group, c(2L, NA_integer_))
})

test_that("a half-typed sample still gets the group of the allele it has", {
  geno <- hlaGeno(data.frame(DPB1_1 = "DPB1*09:01", DPB1_2 = NA))
  out <- dpb1TCE(geno, verbose = FALSE)
  expect_identical(out$group_1, 1L)
  expect_true(is.na(out$group_2))
  expect_identical(out$tce_group, 1L)
})

test_that("dpb1TCE errors when the object has no DPB1", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  expect_error(dpb1TCE(geno), "no DPB1 locus")
})

test_that("dpb1TCE honours at_resolution", {
  geno <- hlaGeno(data.frame(DPB1_1 = "DPB1*04:01:01:01",
                             DPB1_2 = "DPB1*03:01:01:01"))
  out <- dpb1TCE(geno, at_resolution = 2L, verbose = FALSE)
  expect_identical(out$allele_1, "DPB1*04:01")
  expect_identical(out$tce_group, 2L)
})

# ---------------------------------------------------------------------------
# The pairs method -- the actual clinical call
# ---------------------------------------------------------------------------

.tcePair <- function(rec1, rec2, don1, don2) {
  geno <- hlaGeno(data.frame(
    DPB1_1 = c(rec1, don1),
    DPB1_2 = c(rec2, don2)
  ))
  pairHLA(geno, recipient = "sample1", donor = "sample2", verbose = FALSE)
}

test_that("the IPD version 2.0 worked example classifies as non-permissive HvG", {
  # From the IPD-IMGT/HLA matching API documentation: patient DPB1*01:01 and
  # DPB1*02:01 (both group 3), donor DPB1*03:01 (group 2) and DPB1*04:01
  # (group 3) -- reported by the tool as Non-Permissive HvG. The donor carries
  # the more immunogenic group, so the recipient can respond to the graft.
  out <- dpb1TCE(.tcePair("DPB1*01:01", "DPB1*02:01",
                          "DPB1*03:01", "DPB1*04:01"), verbose = FALSE)
  expect_identical(out$rec_group, 3L)
  expect_identical(out$don_group, 2L)
  expect_true(out$mismatch)
  expect_identical(out$classification, "non-permissive HvG")
})

test_that("reversing the pair reverses the direction", {
  out <- dpb1TCE(.tcePair("DPB1*03:01", "DPB1*04:01",
                          "DPB1*01:01", "DPB1*02:01"), verbose = FALSE)
  expect_identical(out$rec_group, 2L)
  expect_identical(out$don_group, 3L)
  expect_identical(out$classification, "non-permissive GvH")
})

test_that("a within-group mismatch is permissive", {
  out <- dpb1TCE(.tcePair("DPB1*04:01", "DPB1*04:02",
                          "DPB1*02:01", "DPB1*05:01"), verbose = FALSE)
  expect_identical(out$rec_group, 3L)
  expect_identical(out$don_group, 3L)
  expect_true(out$mismatch)
  expect_identical(out$classification, "permissive")
})

test_that("an identical pair is matched rather than permissive", {
  out <- dpb1TCE(.tcePair("DPB1*04:01", "DPB1*04:02",
                          "DPB1*04:01", "DPB1*04:02"), verbose = FALSE)
  expect_false(out$mismatch)
  expect_identical(out$classification, "matched")
  # Slot order must not matter: the two sides are compared as sets.
  swapped <- dpb1TCE(.tcePair("DPB1*04:01", "DPB1*04:02",
                              "DPB1*04:02", "DPB1*04:01"), verbose = FALSE)
  expect_false(swapped$mismatch)
  expect_identical(swapped$classification, "matched")
})

test_that("an unassignable side leaves the classification NA", {
  out <- dpb1TCE(.tcePair("DPB1*9999:01", "DPB1*9998:01",
                          "DPB1*04:01", "DPB1*04:02"), verbose = FALSE)
  expect_true(is.na(out$rec_group))
  expect_true(is.na(out$classification))
})

test_that("the pairs result has the documented columns and version", {
  out <- dpb1TCE(.tcePair("DPB1*04:01", "DPB1*04:02",
                          "DPB1*03:01", "DPB1*04:01"), verbose = FALSE)
  expect_identical(
    colnames(out),
    c("pair_id", "recipient_id", "donor_id", "rec_group", "don_group",
      "mismatch", "classification")
  )
  expect_identical(nrow(out), 1L)
  expect_true(nzchar(attr(out, "imgt_version")))
})

test_that("dpb1TCE scores several pairs at once", {
  geno <- hlaGeno(data.frame(
    DPB1_1 = c("DPB1*04:01", "DPB1*03:01", "DPB1*09:01"),
    DPB1_2 = c("DPB1*04:02", "DPB1*04:01", "DPB1*04:01")
  ))
  pairs <- pairHLA(geno,
                   recipient = c("sample1", "sample1"),
                   donor = c("sample2", "sample3"),
                   verbose = FALSE)
  out <- dpb1TCE(pairs, verbose = FALSE)
  expect_identical(nrow(out), 2L)
  # Recipient is group 3 both times; donors are group 2 then group 1, so both
  # are non-permissive HvG, and the second is the more immunogenic donor.
  expect_identical(out$classification,
                   c("non-permissive HvG", "non-permissive HvG"))
  expect_identical(out$don_group, c(2L, 1L))
})

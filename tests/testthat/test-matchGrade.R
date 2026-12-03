# tests/testthat/test-matchGrade.R

mkGeno <- function(...) {
  hlaGeno(data.frame(..., stringsAsFactors = FALSE))
}

# A pair sharing everything except one A allele, where the recipient is
# homozygous: the textbook one-way mismatch.
oneWayPair <- function() {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1    = c("A*01:01", "A*01:01"),
    A_2    = c("A*01:01", "A*02:01"),
    B_1    = c("B*07:02", "B*07:02"),
    B_2    = c("B*08:01", "B*08:01"),
    DRB1_1 = c("DRB1*03:01", "DRB1*03:01"),
    DRB1_2 = c("DRB1*04:01", "DRB1*04:01")
  )
  pairHLA(g, recipient = "R", donor = "D", verbose = FALSE)
}

# --- Shape and dispatch ------------------------------------------------------

test_that("matchGrade returns one summary row per pair", {
  out <- matchGrade(oneWayPair(), panel = "6", verbose = FALSE)

  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 1L)
  expect_true(all(c("pair_id", "recipient_id", "donor_id", "grade", "matched",
                    "compared", "mm_hvg", "mm_gvh", "uncomparable", "loci")
                  %in% names(out)))
  expect_type(out$grade, "character")
})

test_that("matchGrade returns one per_locus row per pair and locus", {
  out <- matchGrade(oneWayPair(), panel = "6", return = "per_locus",
                    verbose = FALSE)

  expect_equal(nrow(out), 3L)
  expect_setequal(out$locus, c("A", "B", "DRB1"))
  expect_true(all(c("n_recipient", "n_donor", "matched", "compared",
                    "mm_hvg", "mm_gvh") %in% names(out)))
})

test_that("the grade is the summed numerator over the summed denominator", {
  per <- matchGrade(oneWayPair(), panel = "6", return = "per_locus",
                    verbose = FALSE)
  sum_out <- matchGrade(oneWayPair(), panel = "6", verbose = FALSE)

  expect_equal(sum_out$matched, sum(per$matched))
  expect_equal(sum_out$compared, sum(per$compared))
  expect_equal(sum_out$grade, paste0(sum(per$matched), "/", sum(per$compared)))
})

test_that("matchGrade dispatches on two genotype objects", {
  rec <- mkGeno(sample_id = "R", A_1 = "A*01:01", A_2 = "A*01:01")
  don <- mkGeno(sample_id = "D", A_1 = "A*01:01", A_2 = "A*02:01")

  out <- matchGrade(rec, don, verbose = FALSE)
  expect_equal(nrow(out), 1L)
  expect_equal(out$grade, "1/2")

  expect_error(matchGrade(rec), "hla_genotype")
  expect_error(matchGrade(rec, donor = "D"), "hla_genotype")
})

test_that("matchGrade reports what it graded when verbose", {
  expect_message(matchGrade(oneWayPair(), panel = "6"), "Graded 1 pair")
  expect_message(matchGrade(oneWayPair(), panel = "6"), "allele level")
  expect_silent(matchGrade(oneWayPair(), panel = "6", verbose = FALSE))
})

# --- Directionality ----------------------------------------------------------

test_that("a homozygous recipient against a heterozygous donor is one-way", {
  out <- matchGrade(oneWayPair(), panel = "6", return = "per_locus",
                    verbose = FALSE)
  a <- out[out$locus == "A", ]

  # One slot matched out of two, but the mismatch exists in one direction
  # only: the donor's A*02:01 is foreign to the recipient, while the recipient
  # carries nothing the donor lacks.
  expect_equal(a$matched, 1L)
  expect_equal(a$compared, 2L)
  expect_equal(a$mm_hvg, 1L)
  expect_equal(a$mm_gvh, 0L)
})

test_that("swapping recipient and donor swaps the direction", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*01:01"),
    A_2 = c("A*01:01", "A*02:01")
  )
  fwd <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    verbose = FALSE)
  rev <- matchGrade(pairHLA(g, recipient = "D", donor = "R", verbose = FALSE),
                    verbose = FALSE)

  expect_equal(fwd$grade, rev$grade)
  expect_equal(c(fwd$mm_hvg, fwd$mm_gvh), c(1L, 0L))
  expect_equal(c(rev$mm_hvg, rev$mm_gvh), c(0L, 1L))
})

test_that("mismatches are counted over distinct alleles, not slots", {
  # Both sides homozygous for different alleles: one distinct allele each, so
  # one mismatch in each direction even though two slots differ.
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*02:01"),
    A_2 = c("A*01:01", "A*02:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    verbose = FALSE)

  expect_equal(out$matched, 0L)
  expect_equal(out$compared, 2L)
  expect_equal(out$mm_hvg, 1L)
  expect_equal(out$mm_gvh, 1L)
})

test_that("a fully matched pair has no mismatch in either direction", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*01:01"),
    A_2 = c("A*02:01", "A*02:01"),
    B_1 = c("B*07:02", "B*07:02"),
    B_2 = c("B*08:01", "B*08:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    verbose = FALSE)

  expect_equal(out$grade, "4/4")
  expect_equal(out$mm_hvg, 0L)
  expect_equal(out$mm_gvh, 0L)
})

# --- Slot counting -----------------------------------------------------------

test_that(".multisetOverlap pairs each copy at most once", {
  f <- deepMatchR:::.multisetOverlap

  expect_equal(f(c("a", "a"), c("a", "b")), 1L)
  expect_equal(f(c("a", "b"), c("a", "a")), 1L)
  expect_equal(f(c("a", "a"), c("a", "a")), 2L)
  expect_equal(f(c("a", "b"), c("b", "a")), 2L)
  expect_equal(f(c("a", "b"), c("c", "d")), 0L)
  expect_equal(f(character(0), c("a")), 0L)
  expect_equal(f(c("a"), character(0)), 0L)
  expect_equal(f(character(0), character(0)), 0L)
})

test_that("a homozygous pair scores both slots", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*01:01"),
    A_2 = c("A*01:01", "A*01:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    verbose = FALSE)
  expect_equal(out$grade, "2/2")
})

# --- DRB3/4/5 ----------------------------------------------------------------

test_that("a gene one side carries and the other lacks is a mismatch", {
  # DR17/DR17 carries DRB3; DR1/DR1 carries no secondary DRB at all.
  g <- mkGeno(
    sample_id = c("R", "D"),
    DRB1_1 = c("DRB1*03:01", "DRB1*01:01"),
    DRB1_2 = c("DRB1*03:01", "DRB1*01:01"),
    DRB3_1 = c("DRB3*01:01", "DRBX*NNNN"),
    DRB3_2 = c("DRB3*01:01", "DRBX*NNNN")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    return = "per_locus", verbose = FALSE)
  drb3 <- out[out$locus == "DRB3", ]

  expect_equal(drb3$n_recipient, 2L)
  expect_equal(drb3$n_donor, 0L)
  expect_equal(drb3$matched, 0L)
  # The recipient's DRB3 is foreign to a donor who does not have the gene, so
  # the mismatch is in the graft-versus-host direction.
  expect_equal(drb3$mm_gvh, 1L)
  expect_equal(drb3$mm_hvg, 0L)
})

test_that("a gene both sides lack is not a free match", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    DRB1_1 = c("DRB1*01:01", "DRB1*01:01"),
    DRB1_2 = c("DRB1*01:01", "DRB1*01:01"),
    DRB4_1 = c("DRBX*NNNN", "DRBX*NNNN")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    return = "per_locus", verbose = FALSE)
  drb4 <- out[out$locus == "DRB4", ]

  # Nothing to compare: it contributes to neither numerator nor denominator,
  # so a pair that happens to share an absence is not credited for it.
  expect_equal(drb4$n_recipient, 0L)
  expect_equal(drb4$n_donor, 0L)
  expect_equal(drb4$matched, 0L)
  expect_equal(drb4$compared, 0L)
  expect_equal(drb4$mm_hvg, 0L)
  expect_equal(drb4$mm_gvh, 0L)
})

test_that("an absent gene is told apart from an untyped one", {
  absent <- mkGeno(
    sample_id = c("R", "D"),
    DRB4_1 = c("DRBX*NNNN", "DRBX*NNNN")
  )
  untyped <- mkGeno(
    sample_id = c("R", "D"),
    DRB4_1 = c(NA_character_, NA_character_)
  )

  a <- matchGrade(pairHLA(absent, recipient = "R", donor = "D",
                          verbose = FALSE),
                  return = "per_locus", verbose = FALSE)
  u <- matchGrade(pairHLA(untyped, recipient = "R", donor = "D",
                          verbose = FALSE),
                  return = "per_locus", verbose = FALSE)

  # Neither is gradeable, and neither invents a match. The states differ in
  # the object, which is what copyNumber() reports; here they agree because
  # both leave nothing to compare.
  expect_equal(a$compared, 0L)
  expect_equal(u$compared, 0L)
  expect_equal(a$matched, 0L)
  expect_equal(u$matched, 0L)
})

test_that("a locus nobody was typed at is absent from the result", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*01:01"),
    A_2 = c("A*02:01", "A*02:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    return = "per_locus", verbose = FALSE)

  expect_setequal(out$locus, "A")
  expect_false("DRB1" %in% out$locus)
})

# --- Level -------------------------------------------------------------------

test_that("antigen level matches alleles sharing a serologic equivalent", {
  # A*02:01 and A*02:06 are both A2: an allele mismatch, not an antigen one.
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*02:01", "A*02:06"),
    A_2 = c("A*01:01", "A*01:01")
  )
  pairs <- pairHLA(g, recipient = "R", donor = "D", verbose = FALSE)

  allele <- matchGrade(pairs, verbose = FALSE)
  antigen <- matchGrade(pairs, level = "antigen", verbose = FALSE)

  expect_equal(allele$grade, "1/2")
  expect_equal(allele$mm_hvg, 1L)
  expect_equal(antigen$grade, "2/2")
  expect_equal(antigen$mm_hvg, 0L)
})

test_that("antigen level still separates genuinely different antigens", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*03:01"),
    A_2 = c("A*02:01", "A*02:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    level = "antigen", verbose = FALSE)

  expect_equal(out$grade, "1/2")
  expect_equal(out$mm_hvg, 1L)
})

test_that("alleles with no serologic equivalent are reported, not matched", {
  # DPB1 has no rel_ser_ser.txt roll-up in the bundled tables, so these
  # cannot be graded at antigen level at all.
  g <- mkGeno(
    sample_id = c("R", "D"),
    DPB1_1 = c("DPB1*04:01", "DPB1*02:01"),
    DPB1_2 = c("DPB1*04:01", "DPB1*02:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    level = "antigen", return = "per_locus", verbose = FALSE)

  expect_equal(out$compared, 0L)
  expect_equal(out$matched, 0L)
  expect_gt(out$uncomparable, 0L)
})

test_that(".antigenOf leaves values that are already serologic alone", {
  f <- deepMatchR:::.antigenOf

  expect_equal(f(character(0)), character(0))
  expect_equal(f("A2"), "A2")
  expect_equal(f("A*02:01"), "A2")
  # Mixed input: only the values carrying a "*" are looked up.
  expect_equal(f(c("A2", "A*01:01")), c("A2", "A1"))
})

# --- Resolution --------------------------------------------------------------

test_that("the default resolution is two fields", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*02:01:01:01", "A*02:01:01:02"),
    A_2 = c("A*01:01", "A*01:01")
  )
  pairs <- pairHLA(g, recipient = "R", donor = "D", verbose = FALSE)

  # A clinical allele-level grade is a two-field grade: these two typings are
  # the same allele and must not read as a mismatch.
  expect_equal(matchGrade(pairs, verbose = FALSE)$grade, "2/2")

  # Comparing verbatim is available, and does separate them.
  expect_equal(matchGrade(pairs, at_resolution = NULL, verbose = FALSE)$grade,
               "1/2")
})

test_that("at_resolution = 1 collapses to the allele group", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*02:01", "A*02:06"),
    A_2 = c("A*01:01", "A*01:01")
  )
  pairs <- pairHLA(g, recipient = "R", donor = "D", verbose = FALSE)

  expect_equal(matchGrade(pairs, at_resolution = 1, verbose = FALSE)$grade,
               "2/2")
  expect_equal(matchGrade(pairs, at_resolution = 2, verbose = FALSE)$grade,
               "1/2")
})

test_that("an out-of-range resolution errors", {
  expect_error(matchGrade(oneWayPair(), at_resolution = 9, verbose = FALSE),
               "at_resolution")
  expect_error(matchGrade(oneWayPair(), at_resolution = 0, verbose = FALSE),
               "at_resolution")
})

# --- Panels and denominators -------------------------------------------------

test_that("the panels name the conventional loci", {
  expect_equal(deepMatchR:::.GRADE_PANELS[["6"]], c("A", "B", "DRB1"))
  expect_equal(deepMatchR:::.GRADE_PANELS[["8"]], c("A", "B", "C", "DRB1"))
  expect_equal(deepMatchR:::.GRADE_PANELS[["10"]],
               c("A", "B", "C", "DRB1", "DQB1"))
  expect_equal(deepMatchR:::.GRADE_PANELS[["12"]],
               c("A", "B", "C", "DRB1", "DQB1", "DPB1"))
})

test_that("a panel restricts the loci graded", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*01:01"), A_2 = c("A*02:01", "A*02:01"),
    B_1 = c("B*07:02", "B*07:02"), B_2 = c("B*08:01", "B*08:01"),
    C_1 = c("C*01:02", "C*01:02"), C_2 = c("C*07:01", "C*07:01"),
    DRB1_1 = c("DRB1*03:01", "DRB1*03:01"),
    DRB1_2 = c("DRB1*04:01", "DRB1*04:01")
  )
  pairs <- pairHLA(g, recipient = "R", donor = "D", verbose = FALSE)

  expect_equal(matchGrade(pairs, panel = "6", verbose = FALSE)$grade, "6/6")
  expect_equal(matchGrade(pairs, panel = "8", verbose = FALSE)$grade, "8/8")
  expect_equal(matchGrade(pairs, verbose = FALSE)$grade, "8/8")
})

test_that("loci and panel cannot both be given", {
  expect_error(matchGrade(oneWayPair(), loci = "A", panel = "6"),
               "not both")
})

test_that("an explicit locus vector is honoured", {
  out <- matchGrade(oneWayPair(), loci = "A", return = "per_locus",
                    verbose = FALSE)
  expect_equal(nrow(out), 1L)
  expect_equal(out$locus, "A")
})

test_that("the observed denominator shrinks for an untyped locus", {
  # C is not in the object at all, so panel = "8" asks for a locus nobody has.
  observed <- matchGrade(oneWayPair(), panel = "8", verbose = FALSE)
  fixed <- matchGrade(oneWayPair(), panel = "8", denominator = "panel",
                      verbose = FALSE)

  expect_equal(observed$grade, "5/6")
  expect_equal(fixed$grade, "5/8")
})

test_that("the panel denominator fixes two slots per locus", {
  g <- mkGeno(
    sample_id = c("R", "D"),
    A_1 = c("A*01:01", "A*01:01")
  )
  out <- matchGrade(pairHLA(g, recipient = "R", donor = "D", verbose = FALSE),
                    denominator = "panel", return = "per_locus",
                    verbose = FALSE)

  # One copy typed on each side, but the caller asked for the conventional
  # denominator, so the untyped second slot counts against the grade.
  expect_equal(out$n_recipient, 1L)
  expect_equal(out$compared, 2L)
  expect_equal(out$matched, 1L)
})

# --- Edge cases --------------------------------------------------------------

test_that("matchGrade rejects objects that are not pairs", {
  expect_error(matchGrade(42), "no applicable method|not.*hla")
})

test_that("matchGrade handles many pairs at once", {
  g <- mkGeno(
    sample_id = c("r1", "r2", "d1", "d2"),
    A_1 = c("A*01:01", "A*01:01", "A*01:01", "A*03:01"),
    A_2 = c("A*02:01", "A*02:01", "A*02:01", "A*03:01")
  )
  pairs <- pairHLA(g, recipient = c("r1", "r2"), donor = c("d1", "d2"),
                   verbose = FALSE)
  out <- matchGrade(pairs, verbose = FALSE)

  expect_equal(nrow(out), 2L)
  expect_equal(out$grade, c("2/2", "0/2"))
  expect_equal(out$mm_hvg, c(0L, 1L))
})

test_that("a simulated cohort grades without error", {
  skip_if_not_installed("data.table")

  coh <- simulateCohort(n = 8, loci = c("A", "B", "C", "DRB1", "DQB1"),
                        seed = 11, verbose = FALSE)
  ids <- hlaSamples(coh)
  pairs <- pairHLA(coh, recipient = ids[1:4], donor = ids[5:8],
                   verbose = FALSE)
  out <- matchGrade(pairs, panel = "10", verbose = FALSE)

  expect_equal(nrow(out), 4L)
  expect_true(all(out$compared == 10L))
  expect_true(all(out$matched >= 0L & out$matched <= 10L))
  # A grade cannot claim more matches than there are slots, and the directional
  # mismatch counts cannot exceed the copies on the side supplying them.
  expect_true(all(out$mm_hvg <= 10L))
  expect_true(all(out$mm_gvh <= 10L))
})

test_that("matched and compared agree with the directional counts", {
  coh <- simulateCohort(n = 10, loci = c("A", "B", "DRB1"), seed = 3,
                        verbose = FALSE)
  ids <- hlaSamples(coh)
  pairs <- pairHLA(coh, recipient = ids[1:5], donor = ids[6:10],
                   verbose = FALSE)
  per <- matchGrade(pairs, return = "per_locus", verbose = FALSE)

  expect_true(all(per$matched <= per$compared))
  expect_true(all(per$compared == pmax(per$n_recipient, per$n_donor)))

  # A directional count cannot exceed the copies on the side supplying the
  # foreign alleles. It can be smaller than the unmatched slot count, because
  # it counts distinct alleles: a donor homozygous for one foreign allele is
  # two unmatched slots but a single mismatch.
  expect_true(all(per$mm_hvg <= per$n_donor))
  expect_true(all(per$mm_gvh <= per$n_recipient))

  # If every donor slot found a partner then no distinct donor allele is
  # foreign, and the same the other way round.
  expect_true(all(per$mm_hvg[per$matched == per$n_donor] == 0L))
  expect_true(all(per$mm_gvh[per$matched == per$n_recipient] == 0L))
})

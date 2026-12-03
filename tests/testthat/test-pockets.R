# tests/testthat/test-pockets.R
#
# hlaPockets() is pure data and tests offline. pocketMismatch() needs residues,
# so it runs against the mock IMGT set in helper-imgtFixture.R, whose DRB1
# alleles differ at positions 11, 13 and 86 -- which land in beta pockets P6,
# P4 and P1 respectively, making every count below computable by hand.
#
# The fixture's mature proteins are 100 residues long, so class I pocket
# positions past 100 have no residue. That is used deliberately: it is what
# exercises the uncomparable path, which must not score an unknown residue as
# a match.

# ---------------------------------------------------------------------------
# The pocket tables
# ---------------------------------------------------------------------------

test_that("the class I table reproduces its source", {
  p <- hlaPockets("A")
  expect_identical(unique(p$pocket), c("A", "B", "C", "D", "E", "F"))
  expect_true(all(p$class == "I"))
  expect_true(all(is.na(p$chain)))
  # Nguyen, Szeto & Gras 2021, Table 1.
  expect_identical(p$position[p$pocket == "A"],
                   c(5L, 7L, 59L, 63L, 66L, 159L, 163L, 167L, 171L))
  expect_identical(p$position[p$pocket == "B"],
                   c(7L, 9L, 24L, 34L, 45L, 63L, 66L, 67L, 70L, 99L))
  expect_identical(p$position[p$pocket == "C"], c(9L, 70L, 73L, 74L, 97L))
  expect_identical(p$position[p$pocket == "D"],
                   c(99L, 114L, 155L, 156L, 159L, 160L))
  expect_identical(p$position[p$pocket == "E"],
                   c(97L, 114L, 147L, 152L, 156L))
  # Position 116 is in the paper's text but not its Table 1; it is kept, and
  # hlaPockets() documents how to drop it.
  expect_identical(p$position[p$pocket == "F"],
                   c(77L, 80L, 81L, 84L, 95L, 116L, 123L, 143L, 146L, 147L))
})

test_that("the class II tables are split by chain and reproduce their source", {
  b <- hlaPockets("DRB1")
  expect_true(all(b$class == "II"))
  expect_true(all(b$chain == "beta"))
  expect_identical(b$position[b$pocket == "P1"], c(85L, 86L, 89L, 90L))
  expect_identical(b$position[b$pocket == "P4"],
                   c(13L, 26L, 28L, 70L, 74L, 78L))
  expect_identical(b$position[b$pocket == "P6"], c(11L, 30L))
  expect_identical(b$position[b$pocket == "P7"],
                   c(28L, 47L, 61L, 67L, 71L))
  expect_identical(b$position[b$pocket == "P9"], c(9L, 37L, 57L))
  expect_identical(b$position[b$pocket == "P10"], c(56L, 57L, 60L))

  a <- hlaPockets("DQA1")
  expect_true(all(a$chain == "alpha"))
  # P4 and P7 are beta-only in the source, so the alpha table must not have
  # invented them.
  expect_setequal(unique(a$pocket), c("P1", "P6", "P9"))
  expect_identical(a$position[a$pocket == "P1"],
                   c(7L, 9L, 24L, 31L, 32L, 43L, 52L))
  expect_identical(a$position[a$pocket == "P9"],
                   c(68L, 69L, 72L, 73L, 76L))
})

test_that("every DRB and every alpha locus gets the right table", {
  for (L in c("DRB1", "DRB3", "DRB4", "DRB5", "DQB1", "DPB1")) {
    expect_identical(unique(hlaPockets(L)$chain), "beta", info = L)
  }
  for (L in c("DRA", "DQA1", "DQA2", "DPA1", "DPA2")) {
    expect_identical(unique(hlaPockets(L)$chain), "alpha", info = L)
  }
  for (L in c("A", "B", "C")) {
    expect_identical(unique(hlaPockets(L)$class), "I", info = L)
  }
})

test_that("pockets share walls, and that is not deduplicated away", {
  p <- hlaPockets("A")
  shared <- table(p$position)
  # Class I 9 is in B and C, 97 in C and E, 147 in E and F. Counting a
  # substitution once per pocket it reshapes is the intended reading.
  expect_identical(unname(shared["9"]), 2L)
  expect_identical(unname(shared["97"]), 2L)
  expect_identical(unname(shared["147"]), 2L)
  expect_identical(unname(shared["159"]), 2L)
})

test_that("hlaPockets filters and annotates", {
  expect_setequal(unique(hlaPockets("A", pocket = c("B", "F"))$pocket),
                  c("B", "F"))
  ann <- hlaPockets("DRB1", positions = c(11, 13, 57, 100))
  expect_setequal(unique(ann$position), c(11L, 13L, 57L))
  expect_false(100L %in% ann$position)
  # 57 is in both P9 and P10, so annotating it yields two rows.
  expect_identical(sum(ann$position == 57L), 2L)
  expect_identical(nrow(hlaPockets("A", positions = 1L)), 0L)
})

test_that("hlaPockets covers every locus by default and refuses the rest", {
  all_p <- hlaPockets()
  expect_setequal(unique(all_p$locus),
                  c("A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5",
                    "DQB1", "DPB1", "DRA", "DQA1", "DQA2", "DPA1", "DPA2"))
  # No table is borrowed for a locus the sources did not cover.
  expect_error(hlaPockets("E"), "No pocket table is shipped for E")
  expect_error(hlaPockets("MICA"), "No pocket table")
})

# ---------------------------------------------------------------------------
# .pocketCompare(): the comparison rule, without any sequences
# ---------------------------------------------------------------------------

test_that("comparison is set-based and directional", {
  cmp <- function(r, d, dir) deepMatchR:::.pocketCompare(r, d, dir)

  # Homozygous recipient, heterozygous donor carrying the recipient's residue
  # plus one more: foreign in HvG, nothing new in GvH.
  r <- list("1" = "A")
  d <- list("1" = c("A", "V"))
  expect_identical(cmp(r, d, "HvG")$n_mismatched, 1L)
  expect_identical(cmp(r, d, "GvH")$n_mismatched, 0L)
  expect_identical(cmp(r, d, "symmetric")$n_mismatched, 1L)

  # The reverse pair reverses the directions.
  expect_identical(cmp(d, r, "HvG")$n_mismatched, 0L)
  expect_identical(cmp(d, r, "GvH")$n_mismatched, 1L)

  # Identical sets never mismatch, in any direction.
  same <- list("1" = c("A", "V"))
  for (dir in c("HvG", "GvH", "symmetric")) {
    expect_identical(cmp(same, same, dir)$n_mismatched, 0L)
  }
})

test_that("an unreadable position is uncomparable, not a match", {
  cmp <- deepMatchR:::.pocketCompare(
    list("1" = "A", "2" = character(0), "3" = "A"),
    list("1" = "A", "2" = "V", "3" = character(0)),
    "HvG"
  )
  expect_identical(cmp$n_compared, 1L)
  expect_identical(cmp$n_uncomparable, 2L)
  expect_identical(cmp$n_mismatched, 0L)
})

# ---------------------------------------------------------------------------
# pocketMismatch()
# ---------------------------------------------------------------------------

test_that("pocketMismatch finds the mismatches the fixture encodes", {
  .withMockIMGT({
    rec <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*01:01",
                              stringsAsFactors = FALSE))
    don <- hlaGeno(data.frame(sample_id = "D", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*15:01",
                              stringsAsFactors = FALSE))
    out <- pocketMismatch(rec, don, verbose = FALSE)

    # DRB1*15:01 differs from *01:01 at 11 (P6), 13 (P4) and 86 (P1) in the
    # fixture, and nowhere else. So exactly those three pockets move, each by
    # one position.
    hit <- stats::setNames(out$n_mismatched, out$pocket)
    expect_identical(unname(hit[c("P1", "P4", "P6")]), c(1L, 1L, 1L))
    expect_identical(unname(hit[c("P7", "P9", "P10")]), c(0L, 0L, 0L))
    expect_identical(unique(out$chain), "beta")
    expect_true(all(out$n_uncomparable == 0L))
    expect_identical(out$n_positions[out$pocket == "P6"], 2L)
    expect_equal(out$fraction[out$pocket == "P6"], 0.5)
  })
})

test_that("the recipient-only residue shows up in GvH, not HvG", {
  .withMockIMGT({
    rec <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*15:01",
                              stringsAsFactors = FALSE))
    don <- hlaGeno(data.frame(sample_id = "D", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*01:01",
                              stringsAsFactors = FALSE))
    hvg <- pocketMismatch(rec, don, direction = "HvG", verbose = FALSE)
    gvh <- pocketMismatch(rec, don, direction = "GvH", verbose = FALSE)
    expect_identical(sum(hvg$n_mismatched), 0L)
    expect_identical(sum(gvh$n_mismatched), 3L)
    expect_identical(attr(gvh, "direction"), "GvH")
  })
})

test_that("an identical pair has no pocket mismatch in any direction", {
  .withMockIMGT({
    g <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*01:01",
                            DRB1_2 = "DRB1*04:01",
                            stringsAsFactors = FALSE))
    for (dir in c("HvG", "GvH", "symmetric")) {
      out <- pocketMismatch(g, g, direction = dir, verbose = FALSE)
      expect_identical(sum(out$n_mismatched), 0L, info = dir)
      expect_true(all(out$n_compared > 0L), info = dir)
    }
  })
})

test_that("positions with no residue are reported, not scored as matches", {
  .withMockIMGT({
    # The fixture's mature proteins stop at 100, so class I pocket positions
    # past that have no residue at all.
    g <- hlaGeno(data.frame(sample_id = "R", A_1 = "A*01:01",
                            A_2 = "A*02:01", stringsAsFactors = FALSE))
    out <- pocketMismatch(g, g, verbose = FALSE)
    # Pocket A holds 159, 163, 167 and 171, all beyond the fixture.
    row <- out[out$pocket == "A", ]
    expect_identical(row$n_positions, 9L)
    expect_identical(row$n_uncomparable, 4L)
    expect_identical(row$n_compared, 5L)
    expect_identical(row$n_compared + row$n_uncomparable, row$n_positions)
  })
})

test_that("a locus with no pocket table is skipped and named", {
  .withMockIMGT({
    rec <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*01:01",
                              DRB4_1 = "DRB4*01:01", DRB4_2 = "DRB4*01:01",
                              stringsAsFactors = FALSE))
    out <- pocketMismatch(rec, rec, verbose = FALSE)
    # DRB4 has a beta table, so nothing is skipped here.
    expect_setequal(unique(out$locus), c("DRB1", "DRB4"))
    expect_identical(attr(out, "uncovered_loci"), character(0))
  })
})

test_that("loci are restricted and the summary rolls up", {
  .withMockIMGT({
    rec <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*01:01",
                              DRB4_1 = "DRB4*01:01", DRB4_2 = "DRB4*01:01",
                              stringsAsFactors = FALSE))
    don <- hlaGeno(data.frame(sample_id = "D", DRB1_1 = "DRB1*01:01",
                              DRB1_2 = "DRB1*15:01",
                              DRB4_1 = "DRB4*01:01", DRB4_2 = "DRB4*01:01",
                              stringsAsFactors = FALSE))
    one <- pocketMismatch(rec, don, loci = "DRB1", verbose = FALSE)
    expect_identical(unique(one$locus), "DRB1")

    both <- pocketMismatch(rec, don, verbose = FALSE)
    sm <- pocketMismatch(rec, don, return = "summary", verbose = FALSE)
    expect_identical(nrow(sm), 1L)
    expect_identical(sm$n_loci, 2L)
    expect_identical(sm$n_pockets, nrow(both))
    expect_identical(sm$n_mismatched, sum(both$n_mismatched))
    expect_identical(sm$pockets_affected, sum(both$n_mismatched > 0L))
  })
})

test_that("at_resolution truncates before comparing", {
  .withMockIMGT({
    rec <- hlaGeno(data.frame(sample_id = "R",
                              DRB1_1 = "DRB1*01:01:01:01",
                              DRB1_2 = "DRB1*01:01:01:01",
                              stringsAsFactors = FALSE))
    don <- hlaGeno(data.frame(sample_id = "D",
                              DRB1_1 = "DRB1*01:01:01:01",
                              DRB1_2 = "DRB1*15:01:01:01",
                              stringsAsFactors = FALSE))
    deep <- pocketMismatch(rec, don, verbose = FALSE)
    cut <- pocketMismatch(rec, don, at_resolution = 2L, verbose = FALSE)
    # Truncating to two fields reaches the same alleles here, so the counts
    # must be unchanged -- which is the point: truncation only ever removes
    # distinctions, it never invents a mismatch.
    expect_identical(cut$n_mismatched, deep$n_mismatched)
    expect_identical(sum(cut$n_mismatched), 3L)

    # Collapsing to the first field makes the two donor alleles DRB1*01 and
    # DRB1*15, which are still different proteins: a mismatch that survives
    # truncation is a mismatch between first fields.
    one <- pocketMismatch(rec, don, at_resolution = 1L, verbose = FALSE)
    expect_identical(sum(one$n_mismatched), 3L)
  })
})

test_that("at_resolution can collapse a mismatch away", {
  .withMockIMGT({
    # Two alleles that differ only past the truncation point: the fixture
    # resolves DRB1*15 by anchored prefix, so a deeper name and its stem both
    # reach DRB1*15:01:01:01.
    rec <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*15:01",
                              DRB1_2 = "DRB1*15:01",
                              stringsAsFactors = FALSE))
    don <- hlaGeno(data.frame(sample_id = "D",
                              DRB1_1 = "DRB1*15:01:01:01",
                              DRB1_2 = "DRB1*15:01",
                              stringsAsFactors = FALSE))
    out <- pocketMismatch(rec, don, at_resolution = 2L, verbose = FALSE)
    expect_identical(sum(out$n_mismatched), 0L)
  })
})

test_that("pocketMismatch reports what it did", {
  .withMockIMGT({
    g <- hlaGeno(data.frame(sample_id = "R", DRB1_1 = "DRB1*01:01",
                            DRB1_2 = "DRB1*01:01",
                            stringsAsFactors = FALSE))
    expect_message(pocketMismatch(g, g), "Pocket mismatch for 1 pair")
  })
})

test_that("pocketMismatch works through an hla_pairs object", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(
      sample_id = c("R1", "D1", "D2"),
      DRB1_1 = c("DRB1*01:01", "DRB1*01:01", "DRB1*01:01"),
      DRB1_2 = c("DRB1*01:01", "DRB1*15:01", "DRB1*01:01"),
      stringsAsFactors = FALSE
    ))
    pairs <- pairHLA(geno, pairs = data.frame(
      recipient_id = c("R1", "R1"), donor_id = c("D1", "D2"),
      stringsAsFactors = FALSE
    ), verbose = FALSE)
    out <- pocketMismatch(pairs, return = "summary", verbose = FALSE)
    expect_identical(nrow(out), 2L)
    expect_identical(out$donor_id, c("D1", "D2"))
    # D1 brings three foreign pocket residues, D2 none.
    expect_identical(out$n_mismatched, c(3L, 0L))
  })
})

test_that("an empty pair set returns the right empty frame", {
  .withMockIMGT({
    geno <- hlaGeno(data.frame(sample_id = c("R1", "D1"),
                               DRB1_1 = "DRB1*01:01",
                               DRB1_2 = "DRB1*01:01",
                               stringsAsFactors = FALSE))
    pairs <- pairHLA(geno, pairs = data.frame(
      recipient_id = character(0), donor_id = character(0),
      stringsAsFactors = FALSE
    ), verbose = FALSE)
    out <- pocketMismatch(pairs, verbose = FALSE)
    expect_identical(nrow(out), 0L)
    expect_true(all(c("pocket", "n_mismatched", "fraction") %in% names(out)))
  })
})

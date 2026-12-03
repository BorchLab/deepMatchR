# tests/testthat/helper-imgtFixture.R
#
# A mock IMGT/HLA protein set, so the residue-numbering, dosage and
# variability tests run offline and every expected residue is computable by
# hand. Numbering is derived by aligning each allele to its locus's reference
# allele, so the fixture has to carry a credible reference: the recorded
# signal-peptide length and mature-start motif for the locus are both checked
# by .imgtReference() and would reject a made-up one.

# The real DRB1 signal peptide, so the recorded offset of 29 and the recorded
# mature-start motif "GDTRPRFL" both hold for the fixture.
.mockLeader <- "MVCLKLPGGSCMTALTVTLMVLSSPLALA"

# A 100-residue mature protein. Positions 1-13 and 86 are set deliberately --
# they are the DRB1 positions the tests assert on -- and the rest is a
# repeating but non-degenerate filler, so the alignment has an unambiguous
# best placement.
.mockMature <- function(subs = list(), motif = "GDTRPRFL") {
  m <- rep(NA_character_, 100L)
  m[1:8] <- strsplit(motif, "", fixed = TRUE)[[1]]
  m[9:13] <- c("E", "Q", "L", "K", "F")
  filler <- rep(c("T", "V", "S", "N", "Y", "I", "K", "D", "R", "Q"),
                length.out = 100L)
  m[14:100] <- filler[14:100]
  m[86] <- "G"
  for (nm in names(subs)) {
    m[as.integer(nm)] <- subs[[nm]]
  }
  paste(m, collapse = "")
}

.mockAllele <- function(subs = list(), motif = "GDTRPRFL") {
  paste0(.mockLeader, .mockMature(subs, motif = motif))
}

.mockIMGT <- function(gene, type, suppressMessages = TRUE, ...) {
  c(
    # The locus reference allele .IMGT_REF names for DRB1.
    "DRB1*01:01:01:01" = .mockAllele(),
    "DRB1*04:01:01:01" = .mockAllele(list("11" = "V", "13" = "H")),
    "DRB1*15:01:01:01" = .mockAllele(list("11" = "P", "13" = "R", "86" = "V")),
    # A partial entry: the translation starts at mature residue 2, which is
    # what IMGT publishes for exon-2-only class I typings. Position 1 must come
    # back NA rather than shifting every later position by one.
    "DRB1*08:01:01:01" = substr(.mockAllele(list("11" = "S")),
                                nchar(.mockLeader) + 2L,
                                nchar(.mockLeader) + 100L),
    # DRB4, which exercises the absent/untyped distinction. Its mature start
    # motif differs from DRB1's, and .imgtReference() checks it per locus.
    "DRB4*01:01:01:01" = .mockAllele(motif = "GDTQPRFL"),
    # A second locus, so the cross-locus guard has something to trip on. Its
    # own mature start and signal-peptide length are the class I ones, since
    # .imgtReference() checks both per locus.
    "A*01:01:01:01" = paste0(strrep("Q", 24L),
                             .mockMature(motif = "GSHSMRYF")),
    "A*02:01:01:01" = paste0(strrep("Q", 24L),
                             .mockMature(list("11" = "W"),
                                         motif = "GSHSMRYF"))
  )
}

# The session caches hold the reference sequence and the per-allele
# projections, so a mocked set must not be answered from a cache built under a
# different one.
.resetNumberingCaches <- function() {
  env_num <- deepMatchR:::.imgtNumEnv
  env_imgt <- deepMatchR:::.imgtEnv
  rm(list = ls(env_num), envir = env_num)
  rm(list = ls(env_imgt), envir = env_imgt)
  invisible(NULL)
}

# Run `code` against the mocked IMGT set with clean caches on both sides.
.withMockIMGT <- function(code) {
  .resetNumberingCaches()
  on.exit(.resetNumberingCaches(), add = TRUE)
  testthat::with_mocked_bindings(
    getIMGT = .mockIMGT,
    .package = "immReferent",
    code
  )
}

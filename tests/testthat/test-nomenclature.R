# tests/testthat/test-nomenclature.R
#
# The group-resolution tests assert properties of the shipped tables, not of
# hand-made fixtures, because the whole claim of toPGroup()/toGGroup() is about
# what the nomenclature does and does not determine. If a future IPD release
# makes a two-field stem span two P-groups, the test that says it does not is
# the thing that should fail.

# ---------------------------------------------------------------------------
# hlaResolution()
# ---------------------------------------------------------------------------

test_that("hlaResolution truncates to the requested depth", {
  x <- c("A*01:01:01:01", "B*07:02:01", "C*07:01", "DRB1*15")
  expect_identical(hlaResolution(x, 2L),
                   c("A*01:01", "B*07:02", "C*07:01", "DRB1*15"))
  expect_identical(hlaResolution(x, 1L),
                   c("A*01", "B*07", "C*07", "DRB1*15"))
  expect_identical(hlaResolution(x, 4L), x)
})

test_that("hlaResolution drops the suffix with the fields that carried it", {
  # The suffix qualifies the full name: A*01:01:01:02N is a null variant of a
  # protein whose two-field name is not itself null.
  expect_identical(hlaResolution("A*01:01:01:02N", 2L), "A*01:01")
  expect_identical(hlaResolution("A*01:01:01:02N", 3L), "A*01:01:01")
  # Already at or below the target: untouched, suffix kept.
  expect_identical(hlaResolution("A*01:01N", 3L), "A*01:01N")
  expect_identical(hlaResolution("A*01:01N", 2L), "A*01:01N")
})

test_that("hlaResolution passes through what it cannot parse", {
  expect_identical(hlaResolution(c(NA, "", "A2", "A*01:AB"), 2L),
                   c(NA, "", "A2", "A*01:AB"))
  expect_identical(hlaResolution(character(0), 2L), character(0))
})

test_that("hlaResolution validates fields", {
  expect_error(hlaResolution("A*01:01", 0L), "between 1 and 4")
  expect_error(hlaResolution("A*01:01", 5L), "between 1 and 4")
  expect_error(hlaResolution("A*01:01", c(2L, 3L)), "between 1 and 4")
  expect_error(hlaResolution("A*01:01", NA_integer_), "between 1 and 4")
  expect_error(hlaResolution("A*01:01", 2.5), "between 1 and 4")
})

test_that("hlaResolution on a genotype truncates calls and recomputes depth", {
  geno <- hlaGeno(data.frame(
    sample_id = c("s1", "s2"),
    A_1 = c("A*01:01:01:01", "A*02:01:01:01"),
    A_2 = c("A*03:01:01:01", "A*02:01:01:01"),
    B_1 = c("B*07:02:01", "B*08:01:01"),
    B_2 = c("B*44:02:01", "B*08:01:01"),
    stringsAsFactors = FALSE
  ))
  cut <- hlaResolution(geno, 2L)
  expect_s3_class(cut, "hla_genotype")
  expect_identical(hlaSamples(cut), hlaSamples(geno))
  expect_identical(hlaLoci(cut), hlaLoci(geno))
  expect_true(all(hlaAlleles(cut, unique = TRUE) %in%
                    c("A*01:01", "A*02:01", "A*03:01",
                      "B*07:02", "B*08:01", "B*44:02")))
  expect_true(all(hlaCalls(cut)$resolution == 2L))
  # The wide view has to follow the calls, or $data and $calls disagree.
  expect_true(any(grepl("A\\*01:01$", unlist(cut$data))))
})

test_that("hlaResolution collapses a heterozygote that is one allele at depth", {
  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*01:02",
                             stringsAsFactors = FALSE))
  expect_false(isHomozygous(geno)[1L, "A"])
  expect_true(isHomozygous(hlaResolution(geno, 1L))[1L, "A"])
})

# ---------------------------------------------------------------------------
# validateAllele()
# ---------------------------------------------------------------------------

test_that("validateAllele separates current, low-resolution and unknown", {
  out <- validateAllele(c("A*01:01:01:01", "A*01:01", "A*99:99:99:99"),
                        verbose = FALSE)
  expect_identical(out$allele,
                   c("A*01:01:01:01", "A*01:01", "A*99:99:99:99"))
  expect_identical(out$status, c("current", "low_resolution", "unknown"))
  expect_identical(out$n_alleles[1L], 1L)
  expect_true(out$n_alleles[2L] > 1L)
  expect_true(is.na(out$n_alleles[3L]))
  expect_true(nzchar(attr(out, "imgt_version")))
})

test_that("validateAllele reports a withdrawn name and its replacement", {
  # A*01:34N was withdrawn in 2011 as A*01:01:38L: shown to be expressed at
  # low levels rather than not at all, so the suffix and the name both changed.
  out <- validateAllele("A*01:34N", verbose = FALSE)
  expect_identical(out$status, "deleted")
  expect_identical(out$replaced_by, "01:01:38L")
  expect_match(out$reason, "low levels")
})

test_that("validateAllele distinguishes a never-assigned name", {
  tab <- deepMatchR:::.loadNomenclatureData()
  never <- tab$deleted[!is.na(tab$deleted$reason) &
                         tab$deleted$reason == "Never assigned"]
  skip_if(nrow(never) == 0L, "no 'Never assigned' rows in this release")
  nm <- paste0(never$locus[1L], "*", never$allele[1L])
  out <- validateAllele(nm, verbose = FALSE)
  expect_identical(out$status, "deleted")
  expect_true(is.na(out$replaced_by))
})

test_that("validateAllele classifies groups, codes and junk", {
  out <- validateAllele(c("A*01:01:01G", "A*01:01P", "A*01:AB",
                          "junk", "A2", "A*01:0x1"),
                        verbose = FALSE)
  expect_identical(out$status,
                   c("group", "group", "code",
                     "malformed", "malformed", "malformed"))
})

test_that("validateAllele requires a field-aligned prefix", {
  # "A*01:0" is a prefix of the string "A*01:01" but not of the name: field
  # two is 01, not 0. Treating it as low-resolution would validate typos.
  out <- validateAllele(c("A*01:0", "A*01"), verbose = FALSE)
  expect_identical(out$status[1L], "unknown")
  expect_identical(out$status[2L], "low_resolution")
})

test_that("validateAllele keeps input order and repeats duplicates", {
  out <- validateAllele(c("A*01:01", "A*99:99", "A*01:01"), verbose = FALSE)
  expect_identical(out$status,
                   c("low_resolution", "unknown", "low_resolution"))
  expect_identical(out$n_alleles[1L], out$n_alleles[3L])
})

test_that("validateAllele handles NA, empty input and a genotype", {
  out <- validateAllele(c("A*01:01", NA), verbose = FALSE)
  expect_true(is.na(out$status[2L]))

  empty <- validateAllele(character(0), verbose = FALSE)
  expect_identical(nrow(empty), 0L)
  expect_identical(names(empty), c("allele", "locus", "status",
                                   "replaced_by", "reason", "n_alleles"))

  geno <- hlaGeno(data.frame(A_1 = "A*01:01:01:01", A_2 = "A*02:01:01:01",
                             stringsAsFactors = FALSE))
  g_out <- validateAllele(geno, verbose = FALSE)
  expect_identical(nrow(g_out), 2L)
  expect_true(all(g_out$status == "current"))
})

test_that("validateAllele reports what it found", {
  expect_message(validateAllele(c("A*01:01:01:01", "A*01:34N")),
                 "Checked 2 names")
  expect_message(validateAllele("A*01:34N"), "withdrawn")
})

# ---------------------------------------------------------------------------
# toPGroup() / toGGroup()
# ---------------------------------------------------------------------------

test_that("toPGroup resolves from two fields", {
  out <- toPGroup(c("A*01:01", "A*02:01", "B*07:02"), verbose = FALSE)
  expect_identical(out$locus, c("A", "A", "B"))
  expect_true(all(!is.na(out$group)))
  expect_true(all(out$n_candidates == 1L))
  expect_true(all(grepl("P$", out$group)))
  expect_true(all(startsWith(out$group, paste0(out$locus, "*"))))
})

test_that("toPGroup agrees with itself across resolutions", {
  # A P-group is protein identity, so a four-field name and its two-field stem
  # must land in the same group.
  deep <- toPGroup("A*01:01:01:01", verbose = FALSE)
  shallow <- toPGroup("A*01:01", verbose = FALSE)
  expect_identical(deep$group, shallow$group)
})

test_that("no two-field stem spans two P-groups in the shipped table", {
  tab <- deepMatchR:::.loadNomenclatureData()
  p <- tab$groups[tab$groups$type == "P"]
  stem <- sub("^([^:]+:[^:]+).*", "\\1", p$allele)
  spans <- tapply(p$group, paste(p$locus, stem), function(g) length(unique(g)))
  expect_true(all(spans == 1L),
              info = paste(names(spans)[spans > 1L], collapse = ", "))
})

test_that("no three-field stem spans two G-groups in the shipped table", {
  tab <- deepMatchR:::.loadNomenclatureData()
  g <- tab$groups[tab$groups$type == "G"]
  stem <- sub("^([^:]+:[^:]+:[^:]+).*", "\\1", g$allele)
  spans <- tapply(g$group, paste(g$locus, stem), function(x) length(unique(x)))
  expect_true(all(spans == 1L),
              info = paste(names(spans)[spans > 1L], collapse = ", "))
})

test_that("toGGroup withholds a group when a name spans several", {
  # C*07:01 covers eight G-groups: synonymous variation splits one protein.
  out <- toGGroup("C*07:01", verbose = FALSE)
  expect_true(is.na(out$group))
  expect_true(out$n_candidates > 1L)

  # Three fields settle it.
  deep <- toGGroup("C*07:01:01", verbose = FALSE)
  expect_false(is.na(deep$group))
  expect_identical(deep$n_candidates, 1L)
})

test_that("toGGroup resolves a four-field name", {
  out <- toGGroup("A*01:01:01:01", verbose = FALSE)
  expect_identical(out$group, "A*01:01:01G")
  expect_identical(out$n_candidates, 1L)
})

test_that("a group designation passes through its own function", {
  expect_identical(toGGroup("A*01:01:01G", verbose = FALSE)$group,
                   "A*01:01:01G")
  expect_identical(toPGroup("A*01:01P", verbose = FALSE)$group, "A*01:01P")
  # ... and not through the other one: a P-group is not a G-group.
  expect_true(is.na(toGGroup("A*01:01P", verbose = FALSE)$group))
  expect_true(is.na(toPGroup("A*01:01:01G", verbose = FALSE)$group))
})

test_that("an allele in no group reports zero candidates, not an error", {
  tab <- deepMatchR:::.loadNomenclatureData()
  p <- tab$groups[tab$groups$type == "P"]
  current <- tab$alleles[tab$alleles$locus == "A"]
  in_p <- unique(sub("^([^:]+:[^:]+).*", "\\1", p$allele[p$locus == "A"]))
  stems <- unique(sub("^([^:]+:[^:]+).*", "\\1", current$allele))
  orphan <- setdiff(stems, in_p)
  skip_if(length(orphan) == 0L, "every A stem is in a P-group")
  out <- toPGroup(paste0("A*", orphan[1L]), verbose = FALSE)
  expect_true(is.na(out$group))
  expect_identical(out$n_candidates, 0L)
})

test_that("toPGroup handles junk, NA, empty input and a genotype", {
  out <- toPGroup(c("junk", NA, "A*01:AB"), verbose = FALSE)
  expect_true(all(is.na(out$group)))

  empty <- toGGroup(character(0), verbose = FALSE)
  expect_identical(nrow(empty), 0L)
  expect_identical(names(empty),
                   c("allele", "locus", "group", "n_candidates"))

  geno <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                             stringsAsFactors = FALSE))
  g_out <- toPGroup(geno, verbose = FALSE)
  expect_identical(nrow(g_out), 2L)
  expect_true(all(!is.na(g_out$group)))
})

test_that("toPGroup keeps input order and reports a summary", {
  out <- toPGroup(c("A*02:01", "A*01:01", "A*02:01"), verbose = FALSE)
  expect_identical(out$allele, c("A*02:01", "A*01:01", "A*02:01"))
  expect_identical(out$group[1L], out$group[3L])
  expect_false(identical(out$group[1L], out$group[2L]))
  expect_message(toPGroup("A*01:01"), "P-groups from IPD-IMGT/HLA")
})

# ---------------------------------------------------------------------------
# Table loading
# ---------------------------------------------------------------------------

test_that("the nomenclature tables are keyed, stamped and disjoint", {
  tab <- deepMatchR:::.loadNomenclatureData()
  expect_identical(data.table::key(tab$groups), c("locus", "allele", "type"))
  expect_identical(data.table::key(tab$alleles), c("locus", "allele"))
  expect_identical(data.table::key(tab$deleted), c("locus", "allele"))
  expect_true(nzchar(attr(tab$groups, "imgt_version")))
  expect_identical(attr(tab$groups, "imgt_version"),
                   attr(tab$alleles, "imgt_version"))
  # A name cannot be both current and withdrawn, or validateAllele() would
  # have two answers for it.
  expect_identical(
    length(intersect(paste(tab$deleted$locus, tab$deleted$allele),
                     paste(tab$alleles$locus, tab$alleles$allele))),
    0L
  )
  expect_setequal(unique(tab$groups$type), c("P", "G"))
})

test_that("a cache missing the nomenclature tables falls back to the bundle", {
  dir <- withr::local_tempdir()
  saveRDS(list(serology = data.table::data.table()),
          file.path(dir, "nomenclature_cache.rds"))
  deepMatchR:::.resetNomenclatureCache()
  withr::defer(deepMatchR:::.resetNomenclatureCache())
  testthat::with_mocked_bindings(
    .getWmdaCacheDir = function(...) dir,
    {
      tab <- deepMatchR:::.loadNomenclatureData()
      expect_true(nrow(tab$alleles) > 0L)
    }
  )
})

test_that("the nomenclature parsers read the file layouts", {
  g <- deepMatchR:::.parseNomGroups(c(
    "# comment",
    "A*;01:01:01:01/01:01:01:02N;01:01:01G",
    "A*;01:01:02;",
    ""
  ), "G")
  expect_identical(nrow(g), 2L)
  expect_identical(g$locus, c("A", "A"))
  expect_identical(g$allele, c("01:01:01:01", "01:01:01:02N"))
  expect_true(all(g$group == "01:01:01G"))
  expect_true(all(g$type == "G"))

  n <- deepMatchR:::.parseHlaNom(c(
    "# comment",
    "A;1;19680101;;;",
    "A*;01:34N;20090131;20110325;01:01:38L;Shown to be expressed at low levels",
    "A*;01:01:01:01;19890101;;;"
  ))
  # The serological row is dropped: it names an antigen, not an allele.
  expect_identical(nrow(n), 2L)
  expect_identical(n$allele, c("01:34N", "01:01:01:01"))
  expect_identical(n$replaced_by, c("01:01:38L", NA_character_))
  expect_true(is.na(n$deleted[2L]))
})

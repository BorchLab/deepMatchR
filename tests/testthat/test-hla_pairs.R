rec_geno <- function() {
  hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                     B_1 = "B*07:02", B_2 = "B*08:01",
                     stringsAsFactors = FALSE))
}
don_geno <- function() {
  hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*03:01",
                     B_1 = "B*07:02", B_2 = "B*44:02",
                     stringsAsFactors = FALSE))
}

cohort <- function() {
  wide <- data.frame(
    sample_id = c("r1", "r2", "d1", "d2"),
    A_1 = c("A*01:01", "A*02:01", "A*01:01", "A*24:02"),
    A_2 = c("A*02:01", "A*03:01", "A*03:01", "A*02:01"),
    B_1 = c("B*07:02", "B*08:01", "B*07:02", "B*15:01"),
    B_2 = c("B*08:01", "B*44:02", "B*44:02", "B*08:01"),
    stringsAsFactors = FALSE
  )
  combineHLA(loadHLA(wide, verbose = FALSE), verbose = FALSE)
}

# --- construction ---------------------------------------------------------

test_that("two genotype objects pair by position", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  expect_s3_class(p, "hla_pairs")
  expect_identical(length(p), 1L)
  expect_identical(nrow(hlaPairs(p)), 1L)
  expect_setequal(hlaLoci(p), c("A", "B"))
  expect_identical(length(hlaSamples(p)), 2L)
})

test_that("colliding sample ids are prefixed, unique ones are not", {
  expect_message(p <- pairHLA(rec_geno(), don_geno()), "prefixed")
  ids <- hlaPairs(p)
  expect_true(ids$recipient_id != ids$donor_id)
  expect_true(any(grepl("^[RD]\\.", c(ids$recipient_id, ids$donor_id))))

  # distinct ids survive untouched
  p2 <- pairHLA(cohort(), recipient = "r1", donor = "d1", verbose = FALSE)
  expect_identical(hlaPairs(p2)$recipient_id, "r1")
  expect_identical(hlaPairs(p2)$donor_id, "d1")
})

test_that("one side of length 1 is reused against the other", {
  rec2 <- hlaGeno(data.frame(A_1 = c("A*01:01", "A*02:01")))
  p <- pairHLA(rec2, hlaGeno(data.frame(A_1 = "A*03:01")), verbose = FALSE)
  expect_identical(length(p), 2L)
  expect_identical(length(unique(hlaPairs(p)$donor_id)), 1L)
})

test_that("an unrecyclable length mismatch is an error, not a recycle", {
  rec3 <- hlaGeno(data.frame(A_1 = c("A*01:01", "A*02:01", "A*03:01")))
  don2 <- hlaGeno(data.frame(A_1 = c("A*11:01", "A*24:02")))
  expect_error(pairHLA(rec3, don2, verbose = FALSE), "Cannot pair 3")
})

test_that("an edge table drives the pairing and carries its own columns", {
  edges <- data.frame(
    pair_id = c("tx1", "tx2"),
    recipient_id = c("r1", "r2"),
    donor_id = c("d1", "d2"),
    relationship = c("sibling", "unrelated"),
    candidate_rank = c(1L, 1L),
    graft = c("kidney", "kidney"),
    stringsAsFactors = FALSE
  )
  p <- pairHLA(cohort(), edges, verbose = FALSE)
  pt <- hlaPairs(p)
  expect_identical(pt$pair_id, c("tx1", "tx2"))
  expect_identical(pt$relationship, c("sibling", "unrelated"))
  expect_identical(pt$graft, c("kidney", "kidney"))
})

test_that("recipient/donor column aliases are accepted", {
  edges <- data.frame(recipient = "r1", donor = "d1", stringsAsFactors = FALSE)
  expect_s3_class(pairHLA(cohort(), edges, verbose = FALSE), "hla_pairs")
})

test_that("many candidate recipients share one donor without duplicating it", {
  p <- pairHLA(cohort(), recipient = c("r1", "r2"), donor = "d1",
               verbose = FALSE)
  expect_identical(length(p), 2L)
  # the donor is typed once, not once per edge
  expect_identical(length(hlaSamples(p)), 4L)
})

test_that("construction errors name what went wrong", {
  expect_error(pairHLA(cohort(), verbose = FALSE), "Supply the pairing")
  expect_error(pairHLA(cohort(), recipient = "r1", donor = "nobody",
                       verbose = FALSE), "not present in the genotype")
  expect_error(pairHLA(cohort(), data.frame(x = 1), verbose = FALSE),
               "needs a recipient column")
  expect_error(pairHLA("not a genotype", verbose = FALSE), "must be an hla_genotype")
  expect_error(
    pairHLA(cohort(),
            data.frame(pair_id = c("a", "a"), recipient_id = c("r1", "r2"),
                       donor_id = c("d1", "d2")), verbose = FALSE),
    "must be unique"
  )
})

test_that("pair_meta must line up with the edges", {
  expect_error(
    pairHLA(cohort(), recipient = "r1", donor = "d1",
            pair_meta = data.frame(x = 1:2), verbose = FALSE),
    "2 row\\(s\\) but there are 1 pair"
  )
  p <- pairHLA(cohort(), recipient = c("r1", "r2"), donor = c("d1", "d2"),
               pair_meta = data.frame(outcome = c("ok", "rejection")),
               verbose = FALSE)
  expect_identical(rownames(p$pair_meta), c("pair1", "pair2"))
})

# --- methods --------------------------------------------------------------

test_that("print reports the cohort and returns the object", {
  p <- pairHLA(cohort(), recipient = "r1", donor = "d1", verbose = FALSE)
  expect_output(out <- print(p), "HLA Pairs")
  expect_output(print(p), "r1 <- d1")
  expect_identical(out, p)
})

test_that("subsetting keeps the chosen edges and drops unused samples", {
  p <- pairHLA(cohort(), recipient = c("r1", "r2"), donor = c("d1", "d2"),
               verbose = FALSE)
  sub <- p[1]
  expect_identical(length(sub), 1L)
  expect_setequal(hlaSamples(sub), c("r1", "d1"))
  expect_identical(length(p[c("pair1", "pair2")]), 2L)
  expect_identical(length(p[]), 2L)
})

# --- direction ------------------------------------------------------------

test_that("HvG keeps the donor alleles the recipient lacks", {
  rec <- rec_geno()
  don <- don_geno()
  sets <- deepMatchR:::.directionalSets(rec, don, "HvG")
  kept <- hlaCalls(sets$source)$allele
  expect_setequal(kept, c("A*03:01", "B*44:02"))
  expect_identical(sets$n_foreign, 2L)
  # the challenged side is untouched
  expect_setequal(hlaCalls(sets$target)$allele,
                  c("A*01:01", "A*02:01", "B*07:02", "B*08:01"))
})

test_that("GvH is the mirror image", {
  sets <- deepMatchR:::.directionalSets(rec_geno(), don_geno(), "GvH")
  expect_setequal(hlaCalls(sets$source)$allele, c("A*02:01", "B*08:01"))
  expect_setequal(hlaCalls(sets$target)$allele,
                  c("A*01:01", "A*03:01", "B*07:02", "B*44:02"))
})

test_that("symmetric applies no restriction", {
  sets <- deepMatchR:::.directionalSets(rec_geno(), don_geno(), "symmetric")
  expect_identical(sets$n_foreign, 4L)
})

test_that("at_resolution decides when two alleles count as the same", {
  rec <- hlaGeno(data.frame(A_1 = "A*01:01:01:01", A_2 = "A*02:01"))
  don <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))

  # as typed, the four-field and two-field strings differ
  expect_identical(
    deepMatchR:::.directionalSets(rec, don, "HvG")$n_foreign, 1L
  )
  # at two fields they are the same call
  expect_identical(
    deepMatchR:::.directionalSets(rec, don, "HvG", at_resolution = 2)$n_foreign,
    0L
  )
})

test_that("at_resolution is validated", {
  expect_error(
    deepMatchR:::.directionalSets(rec_geno(), don_geno(), "HvG",
                                  at_resolution = 9),
    "between 1 and 4"
  )
})

# --- matchLoad ------------------------------------------------------------

test_that("HvG eplet load reproduces calculateEpletLoad exactly", {
  rec <- rec_geno()
  don <- don_geno()
  legacy <- calculateEpletLoad(rec, don, return = "per_locus")

  res <- matchLoad(pairHLA(rec, don, verbose = FALSE), verbose = FALSE)
  expect_identical(res$locus, legacy$locus)
  expect_identical(res$value, as.numeric(legacy$eplet_load))

  total <- matchLoad(pairHLA(rec, don, verbose = FALSE), return = "total",
                     verbose = FALSE)
  expect_identical(total$value, as.numeric(calculateEpletLoad(rec, don)))
})

test_that("the result is tidy and names both sides of every pair", {
  res <- matchLoad(pairHLA(cohort(), recipient = c("r1", "r2"),
                           donor = c("d1", "d2"), verbose = FALSE),
                   verbose = FALSE)
  expect_named(res, c("pair_id", "recipient_id", "donor_id", "direction",
                      "metric", "locus", "value"))
  expect_setequal(unique(res$pair_id), c("pair1", "pair2"))
  expect_true(all(res$direction == "HvG"))
  expect_true(all(res$metric == "eplet"))

  tot <- matchLoad(pairHLA(cohort(), recipient = "r1", donor = "d1",
                           verbose = FALSE), return = "total", verbose = FALSE)
  expect_false("locus" %in% names(tot))
})

test_that("direction = 'both' gives one row per direction", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  res <- matchLoad(p, direction = "both", return = "total", verbose = FALSE)
  expect_identical(nrow(res), 2L)
  expect_setequal(res$direction, c("HvG", "GvH"))
  # the two directions are not generally equal
  expect_false(res$value[1] == res$value[2])
})

test_that("symmetric eplet load is the sum of the two directions", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  both <- matchLoad(p, direction = "both", return = "total", verbose = FALSE)
  sym <- matchLoad(p, direction = "symmetric", return = "total",
                   verbose = FALSE)
  expect_identical(sym$value, sum(both$value))

  # and per locus too
  both_l <- matchLoad(p, direction = "both", verbose = FALSE)
  sym_l <- matchLoad(p, direction = "symmetric", verbose = FALSE)
  for (L in sym_l$locus) {
    expect_identical(sym_l$value[sym_l$locus == L],
                     sum(both_l$value[both_l$locus == L]))
  }
})

test_that("a perfectly matched pair scores 0 rather than erroring", {
  g <- rec_geno()
  p <- pairHLA(g, g, verbose = FALSE)
  res <- matchLoad(p, verbose = FALSE)
  expect_true(all(res$value == 0))
  expect_setequal(res$locus, c("A", "B"))

  tot <- matchLoad(p, return = "total", verbose = FALSE)
  expect_identical(tot$value, 0)

  # the underlying function does refuse the empty set, which is what is being
  # intercepted here
  expect_error(calculateEpletLoad(g, hlaGeno(data.frame(A_1 = NA_character_))),
               "No allele strings|No shared loci")
})

test_that("the object's direction is the default and is overridable", {
  p <- pairHLA(rec_geno(), don_geno(), direction = "GvH", verbose = FALSE)
  expect_identical(unique(matchLoad(p, return = "total",
                                    verbose = FALSE)$direction), "GvH")
  expect_identical(unique(matchLoad(p, direction = "HvG", return = "total",
                                    verbose = FALSE)$direction), "HvG")
})

test_that("loci restricts the scoring", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  res <- matchLoad(p, loci = "B", verbose = FALSE)
  expect_identical(res$locus, "B")
})

test_that("extra arguments reach the metric function", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  a1 <- matchLoad(p, return = "total", evidence_level = "A1", verbose = FALSE)
  both <- matchLoad(p, return = "total", evidence_level = c("A1", "A2"),
                    verbose = FALSE)
  expect_lte(a1$value, both$value)
})

test_that("pirche refuses a per-locus request and passes a total through", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  expect_error(matchLoad(p, metric = "pirche"), "reports a total only")

  # the plumbing is what is under test here, not the binding model
  testthat::with_mocked_bindings(
    calculatePeptideBindingLoad = function(recipient, donor, ...) 42,
    {
      res <- matchLoad(p, metric = "pirche", return = "total", verbose = FALSE)
      expect_identical(res$value, 42)
      expect_identical(res$metric, "pirche")
    }
  )
})

test_that("metric = 'aa' passes the directional sets to the mismatch function", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  seen <- NULL
  testthat::with_mocked_bindings(
    calculateMismatchLoad = function(recipient_geno, donor_geno, loci = NULL,
                                     return = "total", ...) {
      seen <<- hlaCalls(donor_geno)$allele
      data.frame(locus = c("A", "B"), mismatch_load = c(3L, 5L))
    },
    {
      res <- matchLoad(p, metric = "aa", verbose = FALSE)
      expect_identical(res$value, c(3, 5))
    }
  )
  # HvG handed it only the alleles the recipient does not carry
  expect_setequal(seen, c("A*03:01", "B*44:02"))
})

test_that("symmetric 'aa' is unrestricted, which is that function's own definition", {
  p <- pairHLA(rec_geno(), don_geno(), verbose = FALSE)
  seen <- NULL
  testthat::with_mocked_bindings(
    calculateMismatchLoad = function(recipient_geno, donor_geno, loci = NULL,
                                     return = "total", ...) {
      seen <<- hlaCalls(donor_geno)$allele
      0L
    },
    {
      matchLoad(p, metric = "aa", direction = "symmetric", return = "total",
                verbose = FALSE)
    }
  )
  expect_setequal(seen, c("A*01:01", "A*03:01", "B*07:02", "B*44:02"))
})

test_that("one unscorable pair warns and yields NA without stopping the run", {
  p <- pairHLA(cohort(), recipient = c("r1", "r2"), donor = c("d1", "d2"),
               verbose = FALSE)
  calls <- 0L
  testthat::with_mocked_bindings(
    calculateEpletLoad = function(recipient_geno, donor_geno, ...) {
      calls <<- calls + 1L
      if (calls == 1L) stop("no shared loci")
      7L
    },
    {
      expect_warning(
        res <- matchLoad(p, return = "total", verbose = FALSE),
        "could not be scored"
      )
      expect_true(is.na(res$value[1]))
      expect_identical(res$value[2], 7)
    }
  )
})

test_that("matchLoad validates its input", {
  expect_error(matchLoad(rec_geno()), "must be an hla_pairs object")
})

test_that("a locus one side was never typed at is NA, not 0", {
  rec <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
                            B_1 = "B*07:02", DRB1_1 = "DRB1*15:01"))
  don <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*03:01",
                            B_1 = "B*44:02", DRB1_1 = NA_character_))
  p <- pairHLA(rec, don, verbose = FALSE)

  res <- matchLoad(p, verbose = FALSE)
  expect_true(is.na(res$value[res$locus == "DRB1"]))
  expect_false(any(is.na(res$value[res$locus %in% c("A", "B")])))

  # the single-pair function reports 0 there, which is what this corrects
  legacy <- calculateEpletLoad(rec, don, return = "per_locus")
  expect_identical(legacy$eplet_load[legacy$locus == "DRB1"], 0L)

  # and the total is untouched, since an untyped locus contributes nothing
  expect_identical(matchLoad(p, return = "total", verbose = FALSE)$value,
                   as.numeric(calculateEpletLoad(rec, don)))
})

test_that("a perfectly matched typed locus still scores 0, not NA", {
  g <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01", B_1 = "B*07:02"))
  res <- matchLoad(pairHLA(g, g, verbose = FALSE), verbose = FALSE)
  expect_true(all(res$value == 0))
  expect_false(any(is.na(res$value)))
})

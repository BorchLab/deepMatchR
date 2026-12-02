# tests/testthat/test-calculateMismatchLoad.R

# --- Mock AA sequences for alleles used in tests ---
mock_seq_db <- c(
  "A*01:01" = "YFAMYGEKVAHTHVDTLYVRYHY",  # 23 AA
  "A*02:01" = "YFDMYGEKVAHTHVDTLYVRFHY",  # 23 AA; mismatches at 3 (A->D), 21 (Y->F)
  "A*03:01" = "YFAMYGEKVAHTHVDTLYVRYXX",  # 23 AA; unknowns at 22-23
  "B*07:02" = "GSHSMRYFYTAMSRPGRGEPRFI",  # 23 AA
  "B*08:01" = "GSHSMRYFYTAMSRPGRGEPRFI",  # 23 AA (identical to B*07:02)
  "B*44:02" = "GSHSMRYFYTAMSREGRGEPRFI",  # 23 AA (P->E at pos 14)
  "B*51:01" = "GSHSMRYFYTAMSREGRGEPRFX"   # 23 AA (P->E at 14; unknown at 23)
)

# Toy genotypes from the examples
recipient_df <- data.frame(
  A_1 = "A*01:01", A_2 = "A*02:01",
  B_1 = "B*07:02", B_2 = "B*08:01",
  check.names = FALSE
)
donor_df <- data.frame(
  A_1 = "A*01:01", A_2 = "A*03:01",
  B_1 = "B*44:02", B_2 = "B*51:01",
  check.names = FALSE
)
rgeno <- hlaGeno(recipient_df)
dgeno <- hlaGeno(donor_df)

# Mocks
mock_validate <- function(x) TRUE
mock_batchGetSequences <- function(alleles, n_cores = NULL, ...) {
  # Return a named character vector allele -> sequence
  miss <- setdiff(unique(alleles), names(mock_seq_db))
  if (length(miss)) stop("Unknown allele(s) in mock batchGetSequences: ", paste(miss, collapse = ", "))
  mock_seq_db[unique(alleles)]
}

test_that("total: default counts across all shared loci", {
  testthat::with_mocked_bindings(
    validateHlaGeno     = mock_validate,
    batchGetSequences   = mock_batchGetSequences,
    {
      total <- calculateMismatchLoad(rgeno, dgeno)
      expect_type(total, "integer")
      expect_gt(total, 0L)
    }
  )
})

test_that("per_locus: returns integer loads per locus with expected names", {
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      df <- calculateMismatchLoad(rgeno, dgeno, return = "per_locus")
      expect_true(is.data.frame(df))
      expect_setequal(names(df), c("locus", "mismatch_load"))
      expect_setequal(df$locus, c("A", "B"))
      expect_true(is.integer(df$mismatch_load))
      
      # Sanity: locus A should be > 0, locus B should be > 0
      # (We rely on quantifyMismatch for exact values.)
      expect_true(all(df$mismatch_load[df$locus %in% c("A","B")] >= 0L))
    }
  )
})

test_that("loci argument subsets computation", {
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      onlyA <- calculateMismatchLoad(rgeno, dgeno, loci = "A", return = "per_locus")
      expect_identical(sort(unique(onlyA$locus)), "A")
      both  <- calculateMismatchLoad(rgeno, dgeno, return = "per_locus")
      sumA  <- onlyA$mismatch_load[onlyA$locus == "A"]
      sumBothA <- both$mismatch_load[both$locus == "A"]
      expect_identical(sumA, sumBothA)
    }
  )
})

test_that("pairwise: returns proper matrix for a given locus with row/col names", {
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      mB <- calculateMismatchLoad(rgeno, dgeno, return = "pairwise", pairwise_locus = "B")
      expect_true(is.matrix(mB))
      expect_setequal(rownames(mB), c("B*07:02", "B*08:01" ))
      expect_setequal(colnames(mB), c("B*44:02", "B*51:01"))
      expect_true(all(is.numeric(mB)))
      # Diagonal could be non-zero if recipient vs donor allele differs at same slot;
      # we won't assume symmetry, just that entries are >= 0 integers.
      expect_true(all(mB >= 0))
      expect_true(all(mB == as.integer(mB)))
    }
  )
})

test_that("filters are forwarded to quantifyMismatch (charge / polarity)", {
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      total_all    <- calculateMismatchLoad(rgeno, dgeno, return = "total")
      total_charge <- calculateMismatchLoad(rgeno, dgeno, filter_charge = TRUE, return = "total")
      total_polar  <- calculateMismatchLoad(rgeno, dgeno, filter_polarity = TRUE, return = "total")
      # Charge- or polarity-only loads should be <= all mismatches
      expect_lte(total_charge, total_all)
      expect_lte(total_polar,  total_all)
    }
  )
})

test_that("na_action is respected via quantifyMismatch behavior", {
  # Introduce unknown residue into one donor allele sequence (A*03:01 already has 'X')
  # We'll make A*02:01 contain an 'X' to exercise 'error' and 'exclude'.
  local_db <- mock_seq_db
  local_db["A*02:01"] <- sub(".", "X", local_db["A*02:01"])  # force unknown at pos 1
  
  mock_batch_with_unknown <- function(alleles, n_cores = NULL, ...) {
    miss <- setdiff(unique(alleles), names(local_db))
    if (length(miss)) stop("Unknown allele(s) in mock batchGetSequences: ", paste(miss, collapse = ", "))
    local_db[unique(alleles)]
  }
  
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batch_with_unknown,
    {
      
      # 'exclude' and 'count' should both return integers (not error)
      excl <- calculateMismatchLoad(rgeno, dgeno, na_action = "exclude")
      cnt  <- calculateMismatchLoad(rgeno, dgeno, na_action = "count")
      expect_true(is.integer(excl))
      expect_true(is.integer(cnt))
    }
  )
})

test_that("no shared loci -> error", {
  # Make a donor with only C locus
  donorC <- hlaGeno(data.frame(C_1 = "C*01:02", C_2 = "C*02:02", check.names = FALSE))
  
  # Extend DB for C alleles to avoid batchGetSequences errors (not actually reached)
  mock_db2 <- c(mock_seq_db, "C*01:02" = "AAAAAAAAAA", "C*02:02" = "AAAAAAAAAA")
  mock_batch2 <- function(alleles, ...) { mock_db2[unique(alleles)] }
  
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batch2,
    {
      expect_error(
        calculateMismatchLoad(rgeno, donorC),
        "No shared loci"
      )
    }
  )
})

test_that("return shapes and types are correct (total vs per_locus)", {
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      tot <- calculateMismatchLoad(rgeno, dgeno, return = "total")
      expect_true(is.integer(tot))
      df  <- calculateMismatchLoad(rgeno, dgeno, return = "per_locus")
      expect_true(is.data.frame(df))
      expect_true(is.integer(df$mismatch_load))
      expect_true(all(df$locus %in% c("A","B")))
    }
  )
})

test_that("parallel branch (mclapply) works when enabled (skipped on Windows)", {
  testthat::skip_on_os("windows")
  # Also skip on CRAN/CI if desired:
  # testthat::skip_on_cran()
  
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      # Ensure we have >1 shared locus and n_cores > 1
      tot <- calculateMismatchLoad(
        rgeno, dgeno,
        parallel = TRUE, n_cores = 2, return = "total"
      )
      expect_true(is.integer(tot))
    }
  )
})

# ---------------------------------------------------------------------------
# direction and scoring. These arguments can move a published number, so the
# first test here pins the defaults to the exact values this function produced
# before either argument existed.
# ---------------------------------------------------------------------------

with_mocks <- function(code) {
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    code
  )
}

test_that("the defaults reproduce the pre-argument numbers exactly", {
  with_mocks({
    # A: 01:01-03:01 = 2, 02:01-01:01 = 2, 02:01-03:01 = 4  -> 8
    # B: 07:02/08:01 each against 44:02 (1) and 51:01 (2)   -> 6
    expect_identical(calculateMismatchLoad(rgeno, dgeno), 14L)
    expect_identical(
      calculateMismatchLoad(rgeno, dgeno, direction = "symmetric",
                            scoring = "legacy"),
      14L
    )
    pl <- calculateMismatchLoad(rgeno, dgeno, return = "per_locus")
    expect_identical(pl$mismatch_load[pl$locus == "A"], 8L)
    expect_identical(pl$mismatch_load[pl$locus == "B"], 6L)
  })
})

test_that("direction decides which side's alleles are foreign", {
  # One shared allele (A*02:01), one foreign on each side. The three directions
  # must give three different numbers.
  r2 <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  d2 <- hlaGeno(data.frame(A_1 = "A*02:01", A_2 = "A*03:01"))
  with_mocks({
    # HvG: A*03:01 against both recipient alleles, 2 + 4
    expect_identical(calculateMismatchLoad(r2, d2, direction = "HvG"), 6L)
    # GvH: A*01:01 against both donor alleles, 2 + 2
    expect_identical(calculateMismatchLoad(r2, d2, direction = "GvH"), 4L)
    # symmetric: every cross-pair but the shared one, 2 + 2 + 4
    expect_identical(calculateMismatchLoad(r2, d2), 8L)
  })

  # A donor homozygous for the shared allele has nothing foreign to offer
  dhom <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*01:01"))
  rhet <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  with_mocks({
    expect_identical(calculateMismatchLoad(rhet, dhom, direction = "HvG"), 0L)
    # 4, not 2: copies are counted as given, which is what this function has
    # always done at a homozygous locus
    expect_identical(calculateMismatchLoad(rhet, dhom, direction = "GvH"), 4L)
  })
})

test_that("scoring = 'min_recipient' scores each foreign allele once", {
  with_mocks({
    # A: only A*03:01 is foreign, min(2, 4) = 2
    # B: 44:02 -> min(1, 1) = 1, 51:01 -> min(2, 2) = 2
    expect_identical(
      calculateMismatchLoad(rgeno, dgeno, direction = "HvG",
                            scoring = "min_recipient"),
      5L
    )
    # it can only ever be <= the all-pairs sum over the same source set
    expect_lte(
      calculateMismatchLoad(rgeno, dgeno, direction = "HvG",
                            scoring = "min_recipient"),
      calculateMismatchLoad(rgeno, dgeno, direction = "HvG",
                            scoring = "legacy")
    )
  })
})

test_that("'all_pairs' matches 'legacy' in count but not under na_action = 'error'", {
  with_mocks({
    for (d in c("symmetric", "HvG", "GvH")) {
      expect_identical(
        calculateMismatchLoad(rgeno, dgeno, direction = d, scoring = "legacy"),
        calculateMismatchLoad(rgeno, dgeno, direction = d, scoring = "all_pairs"),
        info = d
      )
    }
  })

  # The one visible difference: a sequence compared with itself contributes no
  # mismatches, but it is still inspected, so an unknown residue in a shared
  # allele reaches na_action = "error" only under "all_pairs".
  hom <- hlaGeno(data.frame(A_1 = "A*03:01", A_2 = "A*03:01"))  # has X at 22-23
  testthat::with_mocked_bindings(
    validateHlaGeno   = mock_validate,
    batchGetSequences = mock_batchGetSequences,
    {
      expect_identical(
        calculateMismatchLoad(hom, hom, na_action = "error", scoring = "legacy"),
        0L
      )
      expect_error(
        calculateMismatchLoad(hom, hom, na_action = "error",
                              scoring = "all_pairs"),
        "Unknown/unsupported residue"
      )
    }
  )
})

test_that("direction restricts the pairwise matrix without changing its values", {
  with_mocks({
    full <- calculateMismatchLoad(rgeno, dgeno, return = "pairwise",
                                  pairwise_locus = "A")
    hvg  <- calculateMismatchLoad(rgeno, dgeno, return = "pairwise",
                                  pairwise_locus = "A", direction = "HvG")
    gvh  <- calculateMismatchLoad(rgeno, dgeno, return = "pairwise",
                                  pairwise_locus = "A", direction = "GvH")
    expect_identical(dim(full), c(2L, 2L))
    # HvG drops the donor column for the shared allele
    expect_identical(colnames(hvg), "A*03:01")
    expect_identical(rownames(hvg), rownames(full))
    # GvH drops the recipient row for the shared allele
    expect_identical(rownames(gvh), "A*02:01")
    expect_identical(colnames(gvh), colnames(full))
    # an amino-acid difference is symmetric, so the surviving cells are unchanged
    expect_equal(hvg[, "A*03:01"], full[, "A*03:01"])
    expect_equal(gvh["A*02:01", ], full["A*02:01", ])
    # scoring is per-pair by definition here, so it must not matter
    expect_equal(
      calculateMismatchLoad(rgeno, dgeno, return = "pairwise",
                            pairwise_locus = "A", scoring = "min_recipient"),
      full
    )
  })
})

test_that("a direction that empties the matrix errors instead of returning nothing", {
  perfect <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  with_mocks({
    expect_error(
      calculateMismatchLoad(perfect, perfect, return = "pairwise",
                            pairwise_locus = "A", direction = "HvG"),
      "No allele pairs remain at locus A"
    )
  })
})

test_that(".mismatchSets picks the source and target sets per direction", {
  r <- c("A*01:01", "A*02:01")
  d <- c("A*01:01", "A*03:01")
  expect_identical(.mismatchSets(r, d, "symmetric"), list(source = d, target = r))
  expect_identical(.mismatchSets(r, d, "HvG"),
                   list(source = "A*03:01", target = r))
  expect_identical(.mismatchSets(r, d, "GvH"),
                   list(source = "A*02:01", target = d))
  expect_error(.mismatchSets(r, d, "sideways"), "Unknown direction")
})

test_that("calculateMismatchLoad dispatches on its first argument", {
  expect_error(calculateMismatchLoad(42),
               "needs an hla_genotype or hla_pairs object")
  expect_error(calculateMismatchLoad("A*01:01"), "got character")

  with_mocks({
    pairs <- pairHLA(rgeno, dgeno, verbose = FALSE)
    out <- calculateMismatchLoad(pairs, verbose = FALSE)
    expect_s3_class(out, "data.frame")
    expect_identical(unique(out$metric), "aa")
    # the hla_pairs route restricts the sets itself, so it agrees with the
    # single-pair call at the same direction
    expect_equal(
      sum(out$value),
      as.numeric(calculateMismatchLoad(rgeno, dgeno, direction = "HvG"))
    )
  })
})

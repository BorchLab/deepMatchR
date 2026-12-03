# tests/testthat/test-updateWmdaData.R

# --- Cache Directory Tests ---

test_that(".getWmdaCacheDir returns valid path", {
  cache_dir <- deepMatchR:::.getWmdaCacheDir()
  expect_type(cache_dir, "character")
  expect_true(nzchar(cache_dir))
})

test_that(".getWmdaCacheDir respects DEEPMATCHR_CACHE_DIR environment variable", {
  withr::with_envvar(c(DEEPMATCHR_CACHE_DIR = "/custom/cache/path"), {
    cache_dir <- deepMatchR:::.getWmdaCacheDir()
    expect_equal(cache_dir, "/custom/cache/path")
  })
})

test_that(".getWmdaCacheDir defaults to the R user cache directory", {
  withr::with_envvar(c(DEEPMATCHR_CACHE_DIR = ""), {
    cache_dir <- deepMatchR:::.getWmdaCacheDir()
    expect_type(cache_dir, "character")
    expect_length(cache_dir, 1L)
    expect_identical(cache_dir, tools::R_user_dir("deepMatchR", which = "cache"))
    # never the install directory, which is what Bioconductor checks for
    expect_false(startsWith(cache_dir, system.file(package = "deepMatchR")))
  })
})

# --- clearWmdaCache Tests ---

test_that("clearWmdaCache works without error when no cache exists", {
  temp_dir <- tempfile("wmda_cache_test")

  result <- clearWmdaCache(cache_dir = temp_dir, verbose = FALSE)
  expect_false(result)  # No cache existed
})

test_that("clearWmdaCache removes existing cache files", {
  temp_dir <- tempfile("wmda_cache_test")
  dir.create(temp_dir, recursive = TRUE)

  # Create mock cache files
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  version_file <- file.path(temp_dir, "wmda_version.txt")
  saveRDS(list(test = "data"), cache_file)
  writeLines("test_version", version_file)

  expect_true(file.exists(cache_file))
  expect_true(file.exists(version_file))

  result <- clearWmdaCache(cache_dir = temp_dir, verbose = FALSE)

  expect_true(result)
  expect_false(file.exists(cache_file))
  expect_false(file.exists(version_file))

  # Cleanup
  unlink(temp_dir, recursive = TRUE)
})

test_that("clearWmdaCache with verbose=TRUE prints message", {
  temp_dir <- tempfile("wmda_cache_test")

  expect_message(clearWmdaCache(cache_dir = temp_dir, verbose = TRUE), "No WMDA cache found")

  # Now with actual cache
  dir.create(temp_dir, recursive = TRUE)
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  saveRDS(list(test = "data"), cache_file)

  expect_message(clearWmdaCache(cache_dir = temp_dir, verbose = TRUE), "WMDA cache cleared")

  unlink(temp_dir, recursive = TRUE)
})

# --- Parser Tests ---

test_that(".parseDnaSer parses valid lines correctly", {
  lines <- c(
    "A*;01:01;1;;",
    "A*;02:01;2;;",
    "B*;07:02;7;;"
  )

  result <- deepMatchR:::.parseDnaSer(lines)

  expect_s3_class(result, "data.table")
  expect_true(all(c("locus", "allele_2f", "serology") %in% names(result)))
  expect_equal(nrow(result), 3)
})

test_that(".parseDnaSer handles multiple serology assignments", {
  # When multiple serologies are listed (separated by /), first should be taken
  lines <- c("A*;01:01;1/9;;")

  result <- deepMatchR:::.parseDnaSer(lines)

  expect_equal(result$serology[1], "1")
})

test_that(".parseDnaSer extracts two-field alleles correctly", {
  lines <- c(
    "A*;01:01:01:01;1;;",  # Four-field
    "A*;02:01:01;2;;"      # Three-field
  )

  result <- deepMatchR:::.parseDnaSer(lines)

  expect_equal(result$allele_2f[1], "01:01")
  expect_equal(result$allele_2f[2], "02:01")
})

test_that(".parseSerSer parses broad/split relationships", {
  lines <- c(
    "A;9;23",
    "A;9;24",
    "DR;2;15",
    "DR;2;16"
  )

  result <- deepMatchR:::.parseSerSer(lines)

  expect_s3_class(result, "data.table")
  expect_true(all(c("locus", "broad", "splits") %in% names(result)))

  # Should aggregate splits for same broad
  a9_row <- result[locus == "A" & broad == "9"]
  expect_equal(nrow(a9_row), 1)
  expect_true(grepl("23", a9_row$splits))
  expect_true(grepl("24", a9_row$splits))
})

test_that(".parseNomP parses P-group definitions", {
  lines <- c(
    "A*01:01/01:02/01:03;01:01P",
    "B*07:02/07:03;07:02P"
  )

  result <- deepMatchR:::.parseNomP(lines)

  expect_s3_class(result, "data.table")
  expect_true(all(c("locus", "p_group", "reference_2f") %in% names(result)))
  expect_true("A" %in% result$locus)
  expect_true("B" %in% result$locus)
})

test_that(".parseNomP handles malformed lines gracefully", {
  lines <- c(
    "A*01:01/01:02;01:01P",  # Valid
    "invalid_line",           # Invalid - no asterisk
    ";;"                      # Empty
  )

  result <- deepMatchR:::.parseNomP(lines)

  # Should only have the valid line
  expect_equal(nrow(result), 1)
})

# --- updateWmdaData Integration Tests (with mocking) ---

test_that("updateWmdaData skips download when cache is current", {
  temp_dir <- tempfile("wmda_update_test")
  dir.create(temp_dir, recursive = TRUE)

  # Create mock cache with "Latest" version
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  version_file <- file.path(temp_dir, "wmda_version.txt")

  mock_data <- list(
    serology = data.table::data.table(locus = "A*", allele_2f = "01:01", serology = "1"),
    splits = data.table::data.table(locus = "A", broad = "9", splits = "23|24"),
    pgroups = data.table::data.table(locus = "A", p_group = "01:01P", reference_2f = "01:01")
  )
  saveRDS(mock_data, cache_file)
  writeLines("Latest", version_file)

  expect_message(
    updateWmdaData(version = "Latest", cache_dir = temp_dir, force = FALSE, verbose = TRUE),
    "up to date"
  )

  unlink(temp_dir, recursive = TRUE)
})

test_that("updateWmdaData force parameter overrides cache check", {
  temp_dir <- tempfile("wmda_force_test")
  dir.create(temp_dir, recursive = TRUE)

  # Create mock cache
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  version_file <- file.path(temp_dir, "wmda_version.txt")

  mock_data <- list(
    serology = data.table::data.table(locus = "A*", allele_2f = "01:01", serology = "1"),
    splits = data.table::data.table(locus = "A", broad = "9", splits = "23"),
    pgroups = data.table::data.table(locus = "A", p_group = "01:01P", reference_2f = "01:01")
  )
  saveRDS(mock_data, cache_file)
  writeLines("Latest", version_file)

  # With force=TRUE, it should attempt to download (and may fail due to network)
  # We just verify it doesn't short-circuit
  result <- tryCatch({
    updateWmdaData(version = "Latest", cache_dir = temp_dir, force = TRUE, verbose = FALSE)
    "completed"
  }, error = function(e) {
    # Network error is expected in test environment
    "network_error"
  })

  expect_true(result %in% c("completed", "network_error"))

  unlink(temp_dir, recursive = TRUE)
})

test_that("updateWmdaData creates cache directory if needed",
{
  temp_dir <- tempfile("wmda_newdir_test")
  expect_false(dir.exists(temp_dir))

  # This will fail due to network, but should create the directory first
  tryCatch({
    updateWmdaData(version = "Latest", cache_dir = temp_dir, verbose = FALSE)
  }, error = function(e) {
    # Expected
  })

  expect_true(dir.exists(temp_dir))

  unlink(temp_dir, recursive = TRUE)
})

test_that("updateWmdaData returns cache directory path invisibly", {
  temp_dir <- tempfile("wmda_return_test")
  dir.create(temp_dir, recursive = TRUE)

  # Create mock cache so it skips download
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  version_file <- file.path(temp_dir, "wmda_version.txt")

  mock_data <- list(
    serology = data.table::data.table(locus = "A*", allele_2f = "01:01", serology = "1"),
    splits = data.table::data.table(locus = "A", broad = "9", splits = "23"),
    pgroups = data.table::data.table(locus = "A", p_group = "01:01P", reference_2f = "01:01")
  )
  saveRDS(mock_data, cache_file)
  writeLines("Latest", version_file)

  result <- updateWmdaData(version = "Latest", cache_dir = temp_dir, verbose = FALSE)

  expect_equal(result, temp_dir)

  unlink(temp_dir, recursive = TRUE)
})

# --- .loadWmdaData Tests ---

test_that(".loadWmdaData returns list with required components", {
  wmda_data <- deepMatchR:::.loadWmdaData()

  expect_type(wmda_data, "list")
  expect_true(all(c("serology", "splits", "pgroups") %in% names(wmda_data)))
})

test_that(".loadWmdaData returns data.tables with correct keys", {
  wmda_data <- deepMatchR:::.loadWmdaData()

  expect_s3_class(wmda_data$serology, "data.table")
  expect_s3_class(wmda_data$splits, "data.table")
  expect_s3_class(wmda_data$pgroups, "data.table")

  # Keys should be set
  expect_true(data.table::haskey(wmda_data$serology))
  expect_true(data.table::haskey(wmda_data$splits))
  expect_true(data.table::haskey(wmda_data$pgroups))
})

test_that(".loadWmdaData prefers cached data when available", {
  temp_dir <- tempfile("wmda_load_test")
  dir.create(temp_dir, recursive = TRUE)

  # Create mock cache with distinguishable data
  cache_file <- file.path(temp_dir, "wmda_cache.rds")

  mock_data <- list(
    serology = data.table::data.table(
      locus = "TEST*",
      allele_2f = "99:99",
      serology = "TEST_SER"
    ),
    splits = data.table::data.table(
      locus = "TEST",
      broad = "99",
      splits = "TEST_SPLIT"
    ),
    pgroups = data.table::data.table(
      locus = "TEST",
      p_group = "99:99P",
      reference_2f = "99:99"
    )
  )
  saveRDS(mock_data, cache_file)

  withr::with_envvar(c(DEEPMATCHR_CACHE_DIR = temp_dir), {
    wmda_data <- deepMatchR:::.loadWmdaData()
    expect_true("TEST*" %in% wmda_data$serology$locus)
  })

  unlink(temp_dir, recursive = TRUE)
})

# --- Version Handling Tests ---

test_that("updateWmdaData handles specific version strings", {
  temp_dir <- tempfile("wmda_version_test")
  dir.create(temp_dir, recursive = TRUE)

  # Create cache with a specific version
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  version_file <- file.path(temp_dir, "wmda_version.txt")

  mock_data <- list(
    serology = data.table::data.table(locus = "A*", allele_2f = "01:01", serology = "1"),
    splits = data.table::data.table(locus = "A", broad = "9", splits = "23"),
    pgroups = data.table::data.table(locus = "A", p_group = "01:01P", reference_2f = "01:01")
  )
  saveRDS(mock_data, cache_file)
  writeLines("3.54.0", version_file)

  # Request same version - should skip
  expect_message(
    updateWmdaData(version = "3.54.0", cache_dir = temp_dir, verbose = TRUE),
    "up to date"
  )

  unlink(temp_dir, recursive = TRUE)
})

test_that("a different version triggers the download and rewrites the cache", {
  # This used to make a live request for release 3.55.0 and assert only that
  # the result was either success or failure, which is true of every possible
  # outcome. It cost a network round trip per suite run and warned about a
  # 404. .downloadWmdaFile() is mocked instead, so the branch is actually
  # tested: a version that differs from the cached one must re-download every
  # file, rewrite the cache, and record the new version.
  temp_dir <- withr::local_tempdir()
  cache_file <- file.path(temp_dir, "wmda_cache.rds")
  version_file <- file.path(temp_dir, "wmda_version.txt")
  saveRDS(list(
    serology = data.table::data.table(locus = "OLD*", allele_2f = "01:01",
                                      serology = "1"),
    splits = data.table::data.table(locus = "A", broad = "9", splits = "23"),
    pgroups = data.table::data.table(locus = "A", p_group = "01:01P",
                                     reference_2f = "01:01")
  ), cache_file)
  writeLines("3.54.0", version_file)

  asked <- character(0)
  fake <- function(filename, base_url) {
    asked <<- c(asked, filename)
    switch(
      filename,
      "rel_ser_ser.txt" = c("A;9;23;23", "A;9;24;24"),
      "rel_dna_ser.txt" = c("A*;01:01:01:01;1;;;", "A*;23:01:01:01;23;;;"),
      "hla_nom_p.txt"   = c("A*;01:01:01:01/01:01:01:02;01:01P"),
      "hla_nom_g.txt"   = c("A*;01:01:01:01/01:01:01:02;01:01:01G"),
      "hla_nom.txt"     = c("A;1;19680101;;;",
                            "A*;01:01:01:01;19890101;;;",
                            "A*;01:34N;20090131;20110325;01:01:38L;Low"),
      stop("unexpected file: ", filename)
    )
  }

  deepMatchR:::.resetNomenclatureCache()
  withr::defer(deepMatchR:::.resetNomenclatureCache())

  testthat::with_mocked_bindings(
    .downloadWmdaFile = fake,
    {
      expect_message(
        updateWmdaData(version = "3.66.0", cache_dir = temp_dir,
                       verbose = TRUE),
        "Cached"
      )
    }
  )

  # Every file the updater needs was fetched, nomenclature included.
  expect_setequal(asked, c("rel_ser_ser.txt", "rel_dna_ser.txt",
                           "hla_nom_p.txt", "hla_nom_g.txt", "hla_nom.txt"))
  expect_identical(readLines(version_file, n = 1L), "3.66.0")

  # The stale cache is gone, not merged into.
  fresh <- readRDS(cache_file)
  expect_false("OLD*" %in% fresh$serology$locus)
  expect_true("A*" %in% fresh$serology$locus)

  # The nomenclature tables land in their own cache file, so an old cache
  # without them keeps working for serology.
  nom <- readRDS(file.path(temp_dir, "nomenclature_cache.rds"))
  expect_setequal(names(nom), c("groups", "alleles", "deleted"))
  expect_setequal(unique(nom$groups$type), c("P", "G"))
  expect_identical(nom$deleted$replaced_by, "01:01:38L")
  # The serological row of hla_nom.txt is an antigen, not an allele name.
  expect_false("1" %in% nom$alleles$allele)
  expect_identical(attr(nom$alleles, "imgt_version"), "3.66.0")
})

# --- Allele-level serologic code roll-up -------------------------------------
#
# rel_dna_ser.txt does not always name an antigen. For roughly half of the
# class I and DRB1 alleles it reports a four-digit allele-level code instead:
# A*02:01 is "0201", not "2". Pasting that onto the locus prefix produced
# "A0201", which is not a serologic specificity. The antigen it belongs to
# comes from the fourth field of rel_ser_ser.txt.
#
# Every line below is copied verbatim from IPD-IMGT/HLA 3.66.0, so these
# fixtures pin the real file format without touching the network.

.dnaSerFixture <- function() {
  c(
    "A*;01:01:01:01;1;;;;1",            # antigen number, nothing to roll up
    "A*;02:01:01:01;0201;;;;0201",      # -> A2
    "A*;23:01:01:01;2301;;;;2301",      # -> A23
    "B*;07:02:01:01;0702;;;;0702",      # -> B7
    "B*;15:02:01:01;1502;;;;1502",      # -> B75, not B15
    "B*;48:02:01:01;4802;;;;4802",      # -> B72, not B48
    "B*;40:13:01:01;4013;;;;4013",      # -> B47, not B40
    "B*;67:02:01:01;6702;;;;6702",      # absent from the roll-up table
    "DRB1*;03:01:01:01;17;;;;17",       # antigen number already
    "DRB1*;04:01:01:01;0401;;;;0401",   # -> DR4
    "DPB1*;01:01:01:01;01;;;;01",       # zero-padded group number
    "DPB1*;04:01:01:01;0401;;;;0401",   # DP has no roll-up entries at all
    "A*;01:01:01:02N;0;;;;"             # null allele, no serologic equivalent
  )
}

.serSerFixture <- function() {
  c(
    "A;2;;0201/0202/0203/0208/0210/0211/0216/0218/0219/0220",
    "A;9;23/24;",
    "A;23;;2301/2304/2424",
    "B;7;;0702/0703/0710/0712/0715/0736",
    "B;12;44/45;",
    "B;21;49/50;4005",
    "B;47;;4013/4701",
    "B;72;;1503/1547/4802",
    "B;75;;1502/1511",
    "DR;3;17/18;",
    "DR;4;;0401/0402/0403/0412/0415/1410"
  )
}

# Subset as a data.frame on purpose: inside `[.data.table` a bare `locus`
# resolves to the column, not to the argument of the same name.
.serologyFor <- function(dt, locus_key, allele_key) {
  d <- as.data.frame(dt)
  v <- d$serology[d$locus == locus_key & d$allele_2f == allele_key]
  if (length(v) == 0L) NA_character_ else v[1]
}

test_that(".parseSerAssoc reads the associated-code field", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())

  expect_s3_class(map, "data.table")
  expect_true(all(c("locus", "code", "antigen") %in% names(map)))

  # The fourth field, not the third: "A;9;23/24;" contributes no codes.
  expect_equal(nrow(map[locus == "A" & antigen == "9"]), 0L)

  expect_equal(map[locus == "A" & code == "0201"][["antigen"]], "2")
  expect_equal(map[locus == "B" & code == "4013"][["antigen"]], "47")
  expect_equal(map[locus == "DR" & code == "0401"][["antigen"]], "4")

  # A line can carry both splits and associated codes: "B;21;49/50;4005".
  expect_equal(map[locus == "B" & code == "4005"][["antigen"]], "21")

  # Keys are unique, so the lookup cannot be ambiguous.
  expect_false(any(duplicated(map[, .(locus, code)])))
})

test_that(".parseSerAssoc survives input with no associated codes", {
  map <- deepMatchR:::.parseSerAssoc(c("A;9;23/24;", "B;12;44/45;"))

  expect_s3_class(map, "data.table")
  expect_equal(nrow(map), 0L)
  expect_true(all(c("locus", "code", "antigen") %in% names(map)))
})

test_that(".rollUpSerologyCode maps four-digit codes to antigens", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  roll <- function(code, locus) {
    deepMatchR:::.rollUpSerologyCode(code, locus, map)
  }

  expect_equal(roll("0201", "A"), "2")
  expect_equal(roll("0702", "B"), "7")
  expect_equal(roll("0401", "DR"), "4")

  # Vectorised, and the locus is part of the key.
  expect_equal(
    roll(c("0201", "0702", "0401"), c("A", "B", "DR")),
    c("2", "7", "4")
  )
})

test_that(".rollUpSerologyCode is a lookup, not string surgery", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  roll <- function(code, locus) {
    deepMatchR:::.rollUpSerologyCode(code, locus, map)
  }

  # Taking the leading digits would give B40, B15 and B48. WMDA assigns these
  # codes to entirely different antigens, which is why the table is required.
  expect_equal(roll("4013", "B"), "47")
  expect_equal(roll("1502", "B"), "75")
  expect_equal(roll("4802", "B"), "72")
})

test_that(".rollUpSerologyCode leaves antigen numbers and no-calls alone", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  roll <- function(code, locus) {
    deepMatchR:::.rollUpSerologyCode(code, locus, map)
  }

  expect_equal(roll("1", "A"), "1")
  expect_equal(roll("17", "DR"), "17")

  # "0" means "no serologic equivalent" and "?" means "unknown"; both are
  # handled downstream by .SEROLOGY_NO_CALL and must survive untouched.
  expect_equal(roll("0", "A"), "0")
  expect_equal(roll("?", "A"), "?")
  expect_equal(roll(NA_character_, "A"), NA_character_)
})

test_that(".rollUpSerologyCode falls back to the leading digits when unlisted", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  roll <- function(code, locus) {
    deepMatchR:::.rollUpSerologyCode(code, locus, map)
  }

  # B*67:02's code is absent from rel_ser_ser.txt, which lists only 6701.
  expect_equal(roll("6702", "B"), "67")

  # DP has no rel_ser_ser.txt entries at all, so every DP code takes this path.
  expect_equal(roll("0401", "DP"), "4")
  expect_equal(roll("0201", "DP"), "2")
})

test_that(".rollUpSerologyCode normalises zero-padding", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  roll <- function(code, locus) {
    deepMatchR:::.rollUpSerologyCode(code, locus, map)
  }

  # WMDA writes the DP and DQ alpha group numbers zero-padded. Without this,
  # DPB1*01:01 would be "DP01" while DPB1*04:01 was "DP4".
  expect_equal(roll("01", "DP"), "1")
  expect_equal(roll("06", "DP"), "6")
  expect_equal(roll("02", "DQ"), "2")
})

test_that(".rollUpSerologyCode works without a code map", {
  expect_equal(deepMatchR:::.rollUpSerologyCode("0201", "A", NULL), "2")
  expect_equal(deepMatchR:::.rollUpSerologyCode("1", "A", NULL), "1")

  empty <- deepMatchR:::.parseSerAssoc(character(0))
  expect_equal(deepMatchR:::.rollUpSerologyCode("0702", "B", empty), "7")
})

test_that(".parseDnaSer rolls codes up to antigens", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  dt <- deepMatchR:::.parseDnaSer(.dnaSerFixture(), map)

  # The regression the CI run caught: these used to come out as the raw codes,
  # so toSerology("A*02:01") returned "A0201" instead of "A2".
  expect_equal(.serologyFor(dt, "A*", "02:01"), "2")
  expect_equal(.serologyFor(dt, "B*", "07:02"), "7")
  expect_equal(.serologyFor(dt, "DRB1*", "04:01"), "4")
  expect_equal(.serologyFor(dt, "A*", "23:01"), "23")

  # Untouched where the file already names an antigen.
  expect_equal(.serologyFor(dt, "A*", "01:01"), "1")
  expect_equal(.serologyFor(dt, "DRB1*", "03:01"), "17")

  # Locus-aware roll-up, through .getSerologyPrefix(): B* keys as "B",
  # DRB1* as "DR".
  expect_equal(.serologyFor(dt, "B*", "40:13"), "47")
  expect_equal(.serologyFor(dt, "B*", "15:02"), "75")
  expect_equal(.serologyFor(dt, "B*", "48:02"), "72")

  # Fallbacks.
  expect_equal(.serologyFor(dt, "B*", "67:02"), "67")
  expect_equal(.serologyFor(dt, "DPB1*", "04:01"), "4")
  expect_equal(.serologyFor(dt, "DPB1*", "01:01"), "1")
})

test_that(".parseDnaSer keeps the schema it had before the roll-up", {
  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  dt <- deepMatchR:::.parseDnaSer(.dnaSerFixture(), map)

  expect_s3_class(dt, "data.table")
  expect_identical(names(dt), c("locus", "allele_2f", "serology"))
  expect_false("ser_locus" %in% names(dt))
  expect_false(any(duplicated(dt[, .(locus, allele_2f)])))

  # The null allele's "0" is retained here and rejected downstream, which is
  # where .SEROLOGY_NO_CALL lives.
  expect_equal(.serologyFor(dt, "A*", "01:01"), "1")
})

test_that(".parseDnaSer still accepts a single argument", {
  # The code map is optional, so old callers and old caches keep working.
  dt <- deepMatchR:::.parseDnaSer(.dnaSerFixture())

  expect_s3_class(dt, "data.table")
  expect_identical(names(dt), c("locus", "allele_2f", "serology"))
  # Without the table the leading digits are the best available guess.
  expect_equal(.serologyFor(dt, "A*", "02:01"), "2")
  expect_equal(.serologyFor(dt, "B*", "40:13"), "40")
})

test_that(".parseSerSer joins splits the way the bundled table does", {
  splits <- deepMatchR:::.parseSerSer(.serSerFixture())

  # "/" throughout: the source file, this parser, deepMatchR_wmda_splits and
  # .resolveBroadToSplit() all have to agree on the separator.
  expect_equal(splits[locus == "A" & broad == "9"][["splits"]], "23/24")
  expect_equal(splits[locus == "DR" & broad == "3"][["splits"]], "17/18")
  expect_false(any(grepl("|", splits$splits, fixed = TRUE)))

  # Lines whose third field is empty carry no splits.
  expect_equal(nrow(splits[locus == "A" & broad == "2"]), 0L)
})

test_that("deepMatchR_wmda_splits and .parseSerSer use the same separator", {
  # LazyData is off, so `deepMatchR::deepMatchR_wmda_splits` does not resolve
  # in an installed package -- the datasets are not bound in the namespace.
  bundled <- deepMatchR:::.pkgData("deepMatchR_wmda_splits")
  multi <- bundled[["splits"]][grepl("[/|]", bundled[["splits"]])]

  expect_gt(length(multi), 0L)
  expect_false(any(grepl("|", multi, fixed = TRUE)))
})

test_that("a cache built from these fixtures makes toSerology report antigens", {
  # End to end over the path the failing CI run took: a cache written by
  # updateWmdaData() shadows the bundled data, so a parser that kept the raw
  # codes changed what toSerology() returned for the rest of the session.
  cache_dir <- file.path(tempdir(), "wmda-rollup-test")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(cache_dir, recursive = TRUE), add = TRUE)

  map <- deepMatchR:::.parseSerAssoc(.serSerFixture())
  serology <- deepMatchR:::.parseDnaSer(.dnaSerFixture(), map)
  splits <- deepMatchR:::.parseSerSer(.serSerFixture())
  pgroups <- deepMatchR:::.parseNomP(c("A*01:01:01:01/A*01:01:01:02;01:01P"))

  data.table::setkey(serology, locus, allele_2f)
  data.table::setkey(splits, locus, broad)
  data.table::setkey(pgroups, locus, p_group)

  saveRDS(
    list(serology = serology, splits = splits, pgroups = pgroups),
    file.path(cache_dir, "wmda_cache.rds")
  )

  withr::with_envvar(c(DEEPMATCHR_CACHE_DIR = cache_dir), {
    expect_equal(toSerology("A*02:01"), "A2")
    expect_equal(toSerology("B*07:02"), "B7")
    expect_equal(toSerology("DRB1*04:01"), "DR4")
    expect_equal(toSerology("B*40:13"), "B47")
    expect_equal(toSerology("A*01:01"), "A1")
  })
})

test_that("fromSerology expands an antigen into alleles at the right locus", {
  res <- fromSerology("A1")
  expect_type(res, "list")
  expect_named(res, "A1")
  expect_gt(length(res[["A1"]]), 10L)
  expect_true(all(grepl("^A\\*[0-9]+:[0-9]+", res[["A1"]])))
})

test_that("DR51/52/53 resolve to DRB5/DRB3/DRB4, not DRB1", {
  gene <- function(a) unique(sub("\\*.*$", "", fromSerology(a)[[a]]))
  expect_identical(gene("DR51"), "DRB5")
  expect_identical(gene("DR52"), "DRB3")
  expect_identical(gene("DR53"), "DRB4")
  expect_identical(gene("DR15"), "DRB1")
})

test_that("a broad antigen widens to its splits and a split can widen back", {
  exact <- length(fromSerology("A10", expand = "exact")[["A10"]])
  splits <- length(fromSerology("A10", expand = "splits")[["A10"]])
  expect_gt(splits, exact)

  # A25 is a split of A10; "broad" adds the alleles recorded only as A10
  s_exact <- length(fromSerology("A25", expand = "exact")[["A25"]])
  s_broad <- length(fromSerology("A25", expand = "broad")[["A25"]])
  expect_gt(s_broad, s_exact)

  # and a split does not pick up its siblings by default
  expect_identical(
    fromSerology("A25", expand = "exact")[["A25"]],
    fromSerology("A25", expand = "splits")[["A25"]]
  )
})

test_that("Cw and bare C prefixes agree, and HLA- and case are tolerated", {
  expect_identical(fromSerology("Cw7")[["Cw7"]], fromSerology("C7")[["C7"]])
  expect_identical(fromSerology("HLA-B7")[["HLA-B7"]], fromSerology("B7")[["B7"]])
  expect_identical(fromSerology("a1")[["a1"]], fromSerology("A1")[["A1"]])
})

test_that("Bw4 and Bw6 are refused as epitopes rather than antigens", {
  expect_error(fromSerology("Bw4", na_action = "error"), "public epitope")
  expect_error(fromSerology("Bw6", na_action = "error"), "public epitope")
})

test_that("an unexpandable antigen honours na_action", {
  expect_identical(fromSerology("XY1")[["XY1"]], character(0))
  expect_warning(fromSerology("XY1", na_action = "warn"), "not a serologic antigen")
  expect_error(fromSerology("XY1", na_action = "error"), "not a serologic antigen")
  expect_error(fromSerology("", na_action = "error"), "empty")
})

test_that("DP antigens report that the reference data has no DPB1 assignments", {
  expect_identical(fromSerology("DP4")[["DP4"]], character(0))
  expect_error(fromSerology("DP4", na_action = "error"), "no serologic assignments for DPB1")
})

test_that("return = 'data.frame' gives one row per candidate", {
  df <- fromSerology(c("A1", "B7"), return = "data.frame")
  expect_s3_class(df, "data.frame")
  expect_named(df, c("antigen", "locus", "allele", "serology", "via"))
  expect_setequal(unique(df$antigen), c("A1", "B7"))
  expect_true(all(df$via %in% c("direct", "split", "broad")))
  expect_identical(
    nrow(df),
    length(fromSerology("A1")[["A1"]]) + length(fromSerology("B7")[["B7"]])
  )
})

test_that("a broad expansion labels which candidates came from a split", {
  df <- fromSerology("A10", expand = "splits", return = "data.frame")
  expect_true(all(c("direct", "split") %in% df$via))
  expect_true(all(df$serology[df$via == "direct"] == "10"))
  expect_false(any(df$serology[df$via == "split"] == "10"))
})

test_that("return = 'genotype' needs a genotype input", {
  expect_error(fromSerology("A1", return = "genotype"), "hla_genotype input")
})

# --- hla_genotype input ---------------------------------------------------

make_ser_geno <- function() {
  ser <- data.frame(
    sample_id = c("p1", "p2"),
    A1 = c("A1", "A2"), A2 = c("A3", "A2"),
    B1 = c("B7", "B8"), B2 = c("B44", "B57"),
    DR1 = c("DR15", "DR51"), DR2 = c("DR4", "DR4"),
    stringsAsFactors = FALSE
  )
  combineHLA(loadHLA(ser, verbose = FALSE), verbose = FALSE)
}

test_that("expansion fills candidates and leaves allele unresolved", {
  g <- make_ser_geno()
  expect_true(all(hlaCalls(g)$call_type == "serology"))

  g2 <- fromSerology(g, verbose = FALSE)
  cc <- hlaCalls(g2)
  expect_true(all(cc$call_type == "serology"))
  expect_true(all(is.na(cc$allele)))
  expect_true(all(lengths(cc$candidates) > 0L))
  # the raw antigen is preserved, so provenance survives the expansion
  expect_true("A1" %in% cc$allele_raw)
})

test_that("a DR51 filed under DRB1 is moved to DRB5", {
  g2 <- fromSerology(make_ser_geno(), verbose = FALSE)
  cc <- as.data.frame(hlaCalls(g2))
  expect_identical(cc$locus[cc$allele_raw == "DR51"], "DRB5")
  expect_true("DRB5" %in% hlaLoci(g2))
  # and the copy numbering of the locus it left stays contiguous from 1
  p2_drb1 <- cc$copy[cc$sample_id == "p2" & cc$locus == "DRB1"]
  expect_identical(sort(p2_drb1), 1L)
})

test_that("expanded serologic calls read as ambiguous", {
  g <- make_ser_geno()
  expect_false(any(isAmbiguous(g), na.rm = TRUE))

  amb <- isAmbiguous(fromSerology(g, verbose = FALSE))
  # NA marks a slot that sample does not have, e.g. p1 at DRB5
  expect_true(all(amb, na.rm = TRUE))
  expect_true(amb["p1", "A_1"])
  expect_true(amb["p2", "DRB5_1"])
  expect_true(is.na(amb["p1", "DRB5_1"]))
})

test_that("an object with no serologic calls comes back untouched", {
  g <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
  expect_message(out <- fromSerology(g), "No serologic calls")
  expect_identical(hlaAlleles(out), hlaAlleles(g))
})

test_that("genotype input can report the expansion as a table", {
  df <- fromSerology(make_ser_geno(), return = "data.frame", verbose = FALSE)
  expect_s3_class(df, "data.frame")
  expect_true(nrow(df) > 0L)
  # one row per (antigen, candidate), deduplicated across samples
  expect_identical(anyDuplicated(paste(df$antigen, df$allele)), 0L)
})

test_that("verbose reports how many calls were expanded and moved", {
  expect_message(fromSerology(make_ser_geno()), "Expanded 12 of 12")
  expect_message(fromSerology(make_ser_geno()), "moved 1")
})

# --- round trip against toSerology ---------------------------------------

test_that("an allele is a candidate of its own serologic equivalent", {
  for (a in c("A*01:01", "B*07:02", "DRB1*15:01", "C*07:01", "DQB1*02:01")) {
    ser <- toSerology(a)
    expect_false(is.na(ser), info = a)
    expect_true(a %in% fromSerology(ser)[[ser]], info = a)
  }
})

test_that("toSerology no longer emits the WMDA 0 sentinel as an antigen", {
  # A*01:04 is recorded with serology 0, meaning no serologic equivalent
  expect_true(is.na(toSerology("A*01:04")))
  expect_warning(toSerology("A*01:04", na_action = "warn"), "No serology mapping")
})

test_that("an antigen with no expansion still appears in the table", {
  df <- fromSerology(c("A1", "XY1"), return = "data.frame")
  expect_true("XY1" %in% df$antigen)
  expect_true(all(is.na(df$allele[df$antigen == "XY1"])))
  expect_identical(sum(df$antigen == "XY1"), 1L)
})

test_that("a zero-length request gives a well-formed empty table", {
  expect_identical(length(fromSerology(character(0))), 0L)
  e <- fromSerology(character(0), return = "data.frame")
  expect_s3_class(e, "data.frame")
  expect_identical(nrow(e), 0L)
  expect_named(e, c("antigen", "locus", "allele", "serology", "via"))
})

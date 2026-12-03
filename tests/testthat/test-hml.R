# tests/testthat/test-hml.R
#
# The documents here are cut down from the NMDP's own published examples
# (spec/hml/1.0.1 in nmdp-bioinformatics/hml), so the element names, the
# namespace and the two allele-assignment spellings are the real ones.

.hmlDoc <- function(body, version = "1.0.1") {
  c("<?xml version=\"1.0\" encoding=\"utf-8\"?>",
    paste0("<hml xmlns=\"http://schemas.nmdp.org/spec/hml/", version, "\"",
           " project-name=\"LAB\" version=\"", version, "\">"),
    body,
    "</hml>")
}

.hmlGlString <- function() {
  .hmlDoc(c(
    "  <sample center-code=\"321\" id=\"123456789\">",
    "    <typing gene-family=\"HLA\" date=\"2013-12-31\">",
    "      <allele-assignment allele-db=\"IMGT/HLA\" allele-version=\"3.14.0\">",
    "        <glstring>HLA-A*02:01+HLA-A*03:01^HLA-B*08:01+HLA-B*44:02</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
}

.hmlHaploid <- function() {
  .hmlDoc(c(
    "  <sample center-code=\"123\" id=\"123000789\">",
    "    <typing gene-family=\"HLA\" date=\"2014-03-30\">",
    "      <allele-assignment allele-db=\"IMGT/HLA\" allele-version=\"3.14.0\">",
    "        <haploid locus=\"HLA-DRB1\" method=\"DNA\" type=\"16:02:01\"/>",
    "        <haploid locus=\"HLA-DRB1\" method=\"DNA\" type=\"04:HTWY\"/>",
    "        <haploid locus=\"HLA-DQB1\" method=\"DNA\" type=\"03:01\"/>",
    "        <haploid locus=\"HLA-DQB1\" method=\"DNA\" type=\"03:02\"/>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
}

skip_without_xml2 <- function() {
  skip_if_not_installed("xml2")
}

# ---------------------------------------------------------------------------
# Detection
# ---------------------------------------------------------------------------

test_that("HML is detected by its namespace, not just its root element", {
  expect_identical(deepMatchR:::.detectHML(.hmlGlString()), 1)
  # An <hml> root with no NMDP namespace could be anything, so it scores
  # lower rather than claiming certainty.
  other <- c("<?xml version=\"1.0\"?>", "<hml><thing/></hml>")
  expect_equal(deepMatchR:::.detectHML(other), 0.6)
  expect_identical(deepMatchR:::.detectHML("A*01:01+A*02:01"), 0)
  expect_identical(deepMatchR:::.detectHML(character(0)), 0)
  expect_identical(deepMatchR:::.detectHML(data.frame(a = 1)), 0)
})

test_that("the GL String detector does not claim an HML document", {
  expect_lt(deepMatchR:::.detectGLString(.hmlGlString()),
            deepMatchR:::.detectHML(.hmlGlString()))
})

# ---------------------------------------------------------------------------
# The two allele-assignment spellings
# ---------------------------------------------------------------------------

test_that("an inline GL String is read", {
  skip_without_xml2()
  calls <- deepMatchR:::.parseHML(.hmlGlString())
  expect_identical(nrow(calls), 4L)
  expect_identical(unique(calls$sample_id), "123456789")
  expect_identical(calls$locus, c("A", "A", "B", "B"))
  expect_identical(calls$allele,
                   c("A*02:01", "A*03:01", "B*08:01", "B*44:02"))
  expect_true(all(calls$call_type == "allele"))
})

test_that("haploid elements become the GL String they stand for", {
  skip_without_xml2()
  calls <- deepMatchR:::.parseHML(.hmlHaploid())
  expect_identical(nrow(calls), 4L)
  expect_setequal(unique(calls$locus), c("DRB1", "DQB1"))
  drb <- calls[calls$locus == "DRB1"]
  expect_identical(drb$copy, 1:2)
  expect_identical(drb$allele_raw, c("DRB1*16:02:01", "DRB1*04:HTWY"))
  # The second DRB1 is an NMDP code, which is where expandMAC() comes in.
  expect_identical(drb$call_type, c("allele", "nmdp_code"))
})

test_that("ambiguity in a GL String becomes candidates", {
  skip_without_xml2()
  doc <- .hmlDoc(c(
    "  <sample id=\"s1\">",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring>HLA-A*01:01/HLA-A*01:02+HLA-A*02:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
  calls <- deepMatchR:::.parseHML(doc)
  expect_identical(calls$call_type, c("ambiguity_list", "allele"))
  expect_identical(calls$candidates[[1L]], c("A*01:01", "A*01:02"))
})

test_that("separate typing blocks join into one multilocus genotype", {
  skip_without_xml2()
  doc <- .hmlDoc(c(
    "  <sample id=\"s1\">",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring>HLA-A*01:01+HLA-A*02:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring>HLA-B*07:02+HLA-B*08:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
  calls <- deepMatchR:::.parseHML(doc)
  expect_setequal(unique(calls$locus), c("A", "B"))
  expect_identical(nrow(calls), 4L)
  expect_identical(length(unique(calls$sample_id)), 1L)
})

# ---------------------------------------------------------------------------
# What the reader refuses to do
# ---------------------------------------------------------------------------

test_that("a GL Service URI is reported and skipped, not fetched", {
  skip_without_xml2()
  doc <- .hmlDoc(c(
    "  <sample id=\"s1\">",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring uri=\"http://gl.immunogenomics.org/x/1\"/>",
    "        <glstring>HLA-A*01:01+HLA-A*02:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
  expect_message(calls <- deepMatchR:::.parseHML(doc), "GL Service URI")
  # The inline string next to it is still read.
  expect_identical(nrow(calls), 2L)
})

test_that("a document with only a URI assignment errors rather than guessing", {
  skip_without_xml2()
  doc <- .hmlDoc(c(
    "  <sample id=\"s1\">",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring uri=\"http://gl.immunogenomics.org/x/1\"/>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
  expect_error(suppressMessages(deepMatchR:::.parseHML(doc)),
               "only GL Service URIs")
})

test_that("two inline GL Strings in one assignment take the first, loudly", {
  skip_without_xml2()
  doc <- .hmlDoc(c(
    "  <sample id=\"s1\">",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring>HLA-A*01:01+HLA-A*02:01</glstring>",
    "        <glstring>HLA-A*01:01+HLA-A*03:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
  expect_message(calls <- deepMatchR:::.parseHML(doc),
                 "carries 2 GL Strings")
  expect_identical(calls$allele, c("A*01:01", "A*02:01"))
})

test_that("a document with no samples errors", {
  skip_without_xml2()
  expect_error(deepMatchR:::.parseHML(.hmlDoc("  <reporting-center/>")),
               "No <sample> elements")
})

test_that("a sample with no id is numbered by position", {
  skip_without_xml2()
  doc <- .hmlDoc(c(
    "  <sample>",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring>HLA-A*01:01+HLA-A*02:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ))
  calls <- deepMatchR:::.parseHML(doc)
  expect_identical(unique(calls$sample_id), "sample1")
})

test_that("older namespace versions parse the same way", {
  skip_without_xml2()
  # Namespaces are stripped before the paths run, so 0.9.x and 1.0.x read
  # alike. A reader keyed on one namespace would silently return nothing.
  doc <- .hmlDoc(c(
    "  <sample id=\"s1\">",
    "    <typing gene-family=\"HLA\">",
    "      <allele-assignment>",
    "        <glstring>HLA-A*01:01+HLA-A*02:01</glstring>",
    "      </allele-assignment>",
    "    </typing>",
    "  </sample>"
  ), version = "0.9.7")
  expect_identical(nrow(deepMatchR:::.parseHML(doc)), 2L)
})

# ---------------------------------------------------------------------------
# Through loadHLA()
# ---------------------------------------------------------------------------

test_that("loadHLA reads an .hml file end to end", {
  skip_without_xml2()
  dir <- withr::local_tempdir()
  path <- file.path(dir, "cohort.hml")
  writeLines(.hmlGlString(), path)

  expect_message(out <- loadHLA(path), "format 'hml'")
  geno <- combineHLA(out, verbose = FALSE)
  expect_s3_class(geno, "hla_genotype")
  expect_identical(hlaSamples(geno), "123456789")
  expect_identical(hlaLoci(geno), c("A", "B"))
  expect_identical(copyNumber(geno)[1L, "A"], 2L)
})

test_that("hml is in the format registry and the readable extensions", {
  expect_true("hml" %in% hlaFormats()$format)
  expect_true(all(c("hml", "xml") %in% deepMatchR:::.HLA_FILE_EXT))
})

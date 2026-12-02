# tests/testthat/test-deepmatchrEnv.R

# Adjust if your package name differs:
.pkg <- "deepMatchR"

# basilisk is a Suggests package: it exists only for the mhcnuggets backend,
# so everything in this file is conditional on having it installed.
skip_if_not_installed("basilisk")

# Helper to reach the internal specification builder
env_spec <- function(platform) {
  getFromNamespace(".deepmatchrEnvSpec", .pkg)(platform)
}

sysname <- tryCatch({
  info <- Sys.info()
  if (!is.null(info) && length(info) && !is.null(info[["sysname"]])) {
    tolower(info[["sysname"]])
  } else {
    tolower(.Platform$OS.type)
  }
}, error = function(e) {
  tolower(.Platform$OS.type)
})

test_that("explicit platform selection returns expected BasiliskEnvironment S4 objects", {
  out_lin <- deepmatchrEnv("linux")
  out_mac <- deepmatchrEnv("macos")

  # S4 class checks
  expect_s4_class(out_lin, "BasiliskEnvironment")
  expect_s4_class(out_mac, "BasiliskEnvironment")

  # envname slot is the one you defined in your code ("deepmatchrEnv")

  expect_identical(out_lin@envname, "deepmatchrEnv_v2")
  expect_identical(out_mac@envname, "deepmatchrEnv_v2")
})

test_that("match.arg validates unsupported platform", {
  expect_error(deepmatchrEnv("windows"), "arg")
})

# --- Auto Platform Detection Tests ---

test_that("auto platform detection returns valid BasiliskEnvironment", {
  out_auto <- deepmatchrEnv("auto")
  expect_s4_class(out_auto, "BasiliskEnvironment")
  expect_identical(out_auto@envname, "deepmatchrEnv_v2")
})

test_that("auto platform matches explicit selection for current OS", {
  out_auto <- deepmatchrEnv("auto")

  if (grepl("darwin|mac", sysname)) {
    out_explicit <- deepmatchrEnv("macos")
  } else {
    out_explicit <- deepmatchrEnv("linux")
  }

  expect_identical(out_auto@envname, out_explicit@envname)
  expect_identical(out_auto@pkgname, out_explicit@pkgname)
})

# --- Environment Configuration Tests ---

test_that("linux environment has correct package configuration", {
  out_lin <- deepmatchrEnv("linux")

  expect_identical(out_lin@pkgname, "deepMatchR")
  # Check pip packages are specified (the slots vary by basilisk version)
  # At minimum, envname and pkgname should be correct
})

test_that("macos environment has correct package configuration", {
  out_mac <- deepmatchrEnv("macos")

  expect_identical(out_mac@pkgname, "deepMatchR")
})

# --- Default Argument Tests ---

test_that("deepmatchrEnv with no arguments uses auto", {
  out_default <- deepmatchrEnv()
  out_auto <- deepmatchrEnv("auto")

  expect_identical(out_default@envname, out_auto@envname)
})

# --- Internal Environment Object Tests ---

# The specifications are built on demand rather than held at namespace level,
# so that the package loads with basilisk absent.
test_that(".deepmatchrEnvSpec builds a valid specification per platform", {
  for (p in c("linux", "macos")) {
    spec <- env_spec(p)
    expect_s4_class(spec, "BasiliskEnvironment")
    expect_identical(spec@envname, "deepmatchrEnv_v2")
    expect_identical(spec@pkgname, "deepMatchR")
  }
})

test_that("the two platforms differ only in their TensorFlow build", {
  # basilisk folds the pip argument into the packages slot
  lin <- env_spec("linux")@packages
  mac <- env_spec("macos")@packages
  expect_true(any(grepl("^tensorflow==", lin)))
  expect_true(any(grepl("^tensorflow-macos==", mac)))
  expect_identical(grep("^mhcnuggets==", lin, value = TRUE),
                   grep("^mhcnuggets==", mac, value = TRUE))
  expect_identical(grep("^python=", lin, value = TRUE),
                   grep("^python=", mac, value = TRUE))
})

test_that(".requireBasilisk names every missing package and the alternatives", {
  req <- getFromNamespace(".requireBasilisk", .pkg)
  # present: passes silently
  expect_true(req("a test"))

  # absent: the message has to say what to install and what needs no Python
  testthat::with_mocked_bindings(
    requireNamespace = function(package, ...) FALSE,
    .package = "base",
    {
      expect_error(req("a test"), "'basilisk' and 'reticulate'")
      expect_error(req("a test"), "required for a test")
      expect_error(req("a test"), "need no Python")
    }
  )
})

# --- Idempotency Tests ---

test_that("repeated calls return identical environments", {
  out1 <- deepmatchrEnv("linux")
  out2 <- deepmatchrEnv("linux")

  expect_identical(out1@envname, out2@envname)
  expect_identical(out1@pkgname, out2@pkgname)
})

test_that("environment names are consistent across platforms", {
  out_lin <- deepmatchrEnv("linux")
  out_mac <- deepmatchrEnv("macos")

  # Both should have the same environment name for consistency
  expect_identical(out_lin@envname, out_mac@envname)
})

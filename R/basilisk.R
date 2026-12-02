#' Require basilisk, with a message that says what to install
#'
#' @description
#' `basilisk` and `reticulate` are optional: they exist only for the
#' `mhcnuggets` backend, and pulling a managed Python environment onto every
#' user's machine to serve one backend is not a trade this package makes. Every
#' entry point that needs them checks here first.
#'
#' @param what A short phrase naming what needed the package, used in the
#'   error message.
#' @return `TRUE`, invisibly, or an error.
#' @keywords internal
#' @noRd
.requireBasilisk <- function(what = "the mhcnuggets backend") {
  missing <- c("basilisk", "reticulate")[
    !vapply(c("basilisk", "reticulate"),
            requireNamespace, logical(1), quietly = TRUE)
  ]
  if (length(missing)) {
    many <- length(missing) > 1L
    stop("Package", if (many) "s " else " ",
         paste0("'", missing, "'", collapse = " and "),
         " ", if (many) "are" else "is",
         " required for ", what, ". Install ",
         if (many) "them" else "it",
         " with: BiocManager::install(c(",
         paste(sprintf('"%s"', missing), collapse = ", "),
         ")). The 'pwm' and 'netmhcpan' backends need no Python.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# The environment specifications. Built on demand rather than at namespace
# level, so that the package loads without basilisk installed. Constructing a
# BasiliskEnvironment is cheap -- it records a specification and creates
# nothing; the conda environment itself is created by basilisk on first
# basiliskStart().
.deepmatchrEnvSpec <- function(platform) {
  pip <- if (identical(platform, "macos")) {
    c("mhcnuggets==2.4.1", "tensorflow-macos==2.16.1")
  } else {
    c("mhcnuggets==2.4.1", "tensorflow==2.19.1")   # Linux CPU build
  }
  basilisk::BasiliskEnvironment(
    envname = "deepmatchrEnv_v2",   # bump name to force a fresh env on CI
    pkgname = "deepMatchR",
    packages = c("python=3.10"),
    pip = pip
  )
}

#' Return a Basilisk environment tailored to the current platform
#'
#' @description
#' Returns the appropriate Basilisk environment for MHCnuggets based on
#' the current operating system. This environment is used internally by
#' \code{\link{predictMHCnuggets}} for Python integration.
#'
#' Requires the optional \pkg{basilisk} and \pkg{reticulate} packages; see
#' \code{\link{predictMHCnuggets}} for the backends that need no Python.
#'
#' @param platform Character. One of "auto" (default), "linux", or "macos".
#'   When "auto", the platform is detected automatically.
#'
#' @return A \code{BasiliskEnvironment} object configured for the current platform.
#'
#' @examplesIf requireNamespace("basilisk", quietly = TRUE)
#' # Get the environment for the current platform
#' env <- deepmatchrEnv()
#' print(class(env))
#'
#' # Explicitly request Linux environment
#' env_linux <- deepmatchrEnv(platform = "linux")
#'
#' @seealso \code{\link{predictMHCnuggets}}
#' @export
deepmatchrEnv <- function(platform = c("auto","linux","macos")) {
  platform <- match.arg(platform)
  .requireBasilisk("deepmatchrEnv()")
  if (platform == "auto") {
    os <- tolower(Sys.info()[["sysname"]] %||% .Platform$OS.type)
    platform <- if (grepl("darwin|mac", os)) "macos" else "linux"
  }
  .deepmatchrEnvSpec(platform)
}

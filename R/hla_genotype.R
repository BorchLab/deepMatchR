#' Create an hla_genotype object
#'
#' @description
#' Creates a new `hla_genotype` object from a data frame of HLA calls. The
#' object is a list containing the genotype data and a record of the loci
#' present.
#'
#' @param df A data frame where rows are individuals and columns represent
#'   HLA alleles (e.g., A_1, A_2, B_1, B_2, ...). Columns that are not allele
#'   slots are kept as per-sample metadata rather than read as loci.
#'
#' @return An object of class `hla_genotype`.
#'
#' @details
#' Loci are read with [.isLocusColumn()], not by cutting each column name at
#' its first underscore. The older inference turned a `sample_id` column into a
#' locus called `sample` and an `age` column into one called `age`, and the
#' downstream functions then treated those values as alleles.
#'
#' `df` is stored verbatim, and a normalized long form of the calls is derived
#' from it. Use the accessors -- [hlaLoci()], [hlaAlleles()], [hlaMeta()],
#' [hlaCalls()] -- rather than reaching into the object.
#'
#' @seealso [loadHLA()] and [combineHLA()] for reading typing data from files,
#'   GL Strings or serologic archives.
#'
#' @examples
#' # Create a genotype from a data frame
#' recipient <- data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02", B_2 = "B*08:01"
#' )
#' geno <- hlaGeno(recipient)
#' print(geno)
#'
#' # Read it back through the accessors
#' hlaLoci(geno)
#' hlaAlleles(geno)
#'
#' # Covariates ride along as metadata; they are not loci
#' with_age <- hlaGeno(data.frame(A_1 = "A*01:01", age = 50))
#' hlaLoci(with_age)
#' hlaMeta(with_age)
#'
#' @export
hlaGeno <- function(df) {
  if (!is.data.frame(df)) {
    stop("'df' must be a data frame of allele columns; got ",
         class(df)[1], ".", call. = FALSE)
  }
  .newHlaGenotype(data = df)
}

#' Validate an hla_genotype object
#'
#' @param x An object to validate.
#'
#' @return `TRUE` if the object is a valid `hla_genotype` object, otherwise
#'   throws an error.
#'
#' @keywords internal
validateHlaGeno <- function(x) {
  if (!inherits(x, "hla_genotype")) {
    stop("Object is not of class 'hla_genotype'")
  }
  if (!is.list(x) || !all(c("data", "locus_present") %in% names(x))) {
    stop("hla_genotype object must be a list with 'data' and 'locus_present' elements")
  }
  if (!is.data.frame(x$data)) {
    stop("'data' element must be a data frame")
  }
  if (!is.character(x$locus_present)) {
    stop("'locus_present' element must be a character vector")
  }

  TRUE
}

#' Print an hla_genotype object
#'
#' @param x An object of class `hla_genotype`.
#' @param ... Additional arguments (not used).
#'
#' @return Invisibly returns the original object.
#'
#' @examples
#' df <- data.frame(A_1 = "A*01:01", B_1 = "B*07:02")
#' geno <- hlaGeno(df)
#' print(geno)
#'
#' @export
print.hla_genotype <- function(x, ...) {
  validateHlaGeno(x)
  cat("HLA Genotype Data\n")
  cat("-----------------\n")
  cat("Loci present:", paste(hlaLoci(x), collapse = ", "), "\n")
  cat("Number of samples:", nrow(x$data), "\n\n")
  print(utils::head(x$data))
  invisible(x)
}

# ---------------------------------------------------------------------------
# The single private constructor.
#
# Every code path that builds an hla_genotype goes through here, so a field
# added to the class is added in one place and cannot be silently dropped by a
# function that happens to call structure() itself.
#
# `data` and `locus_present` stay materialized members permanently. They are no
# longer the documented interface - the accessors in R/accessors.R are - but
# existing call sites index them directly, and keeping them real costs nothing.
# ---------------------------------------------------------------------------

#' Build an hla_genotype object
#'
#' @description
#' The only constructor for the class. Accepts either the normalized long calls
#' table or a wide data frame, and derives whichever was not supplied.
#'
#' @details
#' When `data` is supplied it is stored verbatim; `hlaGeno()` relies on that, as
#' does the contract that a round trip through the class does not reformat a
#' user's input. When only `calls` is supplied the wide view is derived from it
#' and deliberately carries allele columns only, with no `sample_id` column,
#' because consumers that predate the accessors treat every column of `$data`
#' as an allele.
#'
#' @param calls Normalized calls table, or `NULL` to derive from `data`.
#' @param data Wide data frame, or `NULL` to derive from `calls`.
#' @param metadata Per-sample covariates, one row per sample.
#' @param loci Ordered locus panel. `NULL` derives a canonical order.
#' @param typing List describing how the samples were typed.
#' @param imgt_version IMGT/HLA release the calls refer to.
#' @param gl Verbatim GL String per sample, named by sample id.
#' @param provenance List recording how the object was built.
#'
#' @return An object of class `hla_genotype`.
#' @keywords internal
#' @noRd
.newHlaGenotype <- function(calls = NULL, data = NULL, metadata = NULL,
                            loci = NULL, typing = NULL, imgt_version = NULL,
                            gl = NULL, provenance = NULL) {
  if (is.null(calls) && is.null(data)) {
    stop("One of 'calls' or 'data' must be supplied.", call. = FALSE)
  }

  if (is.null(calls)) {
    calls <- .wideToCalls(data)
  } else {
    calls <- data.table::as.data.table(calls)
  }
  if (is.null(loci)) {
    loci <- if (!is.null(data)) .lociFromWide(data) else .orderLoci(unique(calls$locus))
  }
  if (is.null(data)) {
    data <- .callsToWide(calls, loci = loci, sample_id_col = FALSE)
  }

  structure(
    list(
      calls         = calls,
      metadata      = metadata,
      loci          = as.character(loci),
      typing        = typing,
      imgt_version  = imgt_version,
      gl            = gl,
      provenance    = provenance,
      data          = data,
      locus_present = as.character(loci)
    ),
    class = "hla_genotype"
  )
}

#' Put loci into a canonical order
#'
#' @description
#' Orders by the position in [.HLA_LOCI] - class I before class II, classical
#' before non-classical - and appends anything unrecognized, sorted, at the end
#' rather than dropping it.
#'
#' @param loci Character vector of locus names.
#' @return `loci`, reordered and deduplicated.
#' @keywords internal
#' @noRd
.orderLoci <- function(loci) {
  loci <- unique(as.character(loci))
  loci <- loci[!is.na(loci)]
  known <- loci[loci %in% .HLA_LOCI]
  other <- loci[!loci %in% .HLA_LOCI]
  c(known[order(match(known, .HLA_LOCI))], .alphanumericalSort(other))
}

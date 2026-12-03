#' Convert HLA Alleles to Serological Equivalents
#'
#' Converts HLA alleles in IMGT/HLA nomenclature (e.g., "A*01:01") to their
#' serological equivalents (e.g., "A1") using WMDA standard nomenclature.
#'
#' @param x Character vector of HLA alleles OR an \code{hla_genotype} object.
#' @param locus Optional character. Override locus detection for ambiguous cases.
#' @param resolve_splits Deprecated and ignored. It never had an effect: the
#'   WMDA assignment is already the split antigen wherever WMDA determines one.
#'   See Details. Passing it warns once.
#' @param return Character. Output format:
#'   \itemize{
#'     \item \code{"serology"} (default): Returns character vector of serology strings
#'     \item \code{"genotype"}: Returns hla_genotype with \code{*_ser_*} columns added
#'     \item \code{"data.frame"}: Returns data.frame with allele, locus, serology columns
#'   }
#' @param na_action Character. How to handle alleles without serology mapping:
#'   \itemize{
#'     \item \code{"NA"} (default): Return NA for unknown alleles
#'     \item \code{"warn"}: Return NA and issue a warning
#'     \item \code{"error"}: Stop with an error
#'   }
#' @param level Character. Which level of the serological hierarchy to report:
#'   \itemize{
#'     \item \code{"as_assigned"} (default): WMDA's own assignment, which is
#'       the split antigen wherever WMDA determines one
#'     \item \code{"broad"}: roll a split up to its broad antigen
#'       (e.g. DR15 -> DR2, B51 -> B5), leaving antigens that are not splits
#'       of anything untouched
#'   }
#'
#' @return Depends on \code{return} parameter. See above.
#'
#' @details
#' This function uses the WMDA (World Marrow Donor Association) nomenclature files
#' to map HLA alleles to their serological equivalents. The mapping considers:
#' \itemize{
#'   \item Unambiguous assignments (highest priority)
#'   \item Possible assignments
#'   \item Assumed assignments
#'   \item Expert assignments
#' }
#'
#' \strong{Splits and broads.} \code{rel_dna_ser.txt} already assigns the
#' split antigen wherever WMDA determines one: \code{DRB1*15:01} maps to DR15,
#' not to DR2. So there is nothing for a broad-to-split step to do, which is
#' why \code{resolve_splits} is deprecated -- in the shipped tables it was
#' provably a no-op, because the lookup it searched is unique by allele and
#' already held the split.
#'
#' About 10\% of alleles do come back with a broad-level antigen -- A9, A10,
#' A19, A28, B5, B12, B14, B15, B16, B17, B21, B22, B40, B70, Cw3, DQ1, DQ3,
#' DR2, DR3 and DR6 all appear. That is WMDA declining to commit to a split
#' for that allele, not a gap this package can fill: inferring one from the
#' allele family number would be a guess dressed as a lookup. Such an antigen
#' is reported as WMDA states it.
#'
#' \code{level = "broad"} goes the other way, which the data does support:
#' every split has exactly one broad, so DR15 rolls up to DR2 and B51 to B5.
#' That is the level historical PRA records and older archives are written at.
#'
#' P-group notation (e.g., "A*01:01P") is automatically resolved to the reference allele.
#'
#' @examples
#' # Single allele conversion
#' toSerology("A*01:01")
#'
#' # Vector of alleles
#' toSerology(c("A*01:01", "B*07:02", "DRB1*03:01"))
#'
#' # Get detailed data.frame
#' toSerology(c("A*01:01", "B*07:02"), return = "data.frame")
#'
#' # With hla_genotype object
#' geno <- hlaGeno(data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02", B_2 = "B*08:01",
#'   stringsAsFactors = FALSE
#' ))
#' toSerology(geno, return = "serology")
#' toSerology(geno, return = "genotype")
#'
#' @export
toSerology <- function(x,
                       locus = NULL,
                       resolve_splits = TRUE,
                       return = c("serology", "genotype", "data.frame"),
                       na_action = c("NA", "warn", "error"),
                       level = c("as_assigned", "broad")) {

  return <- match.arg(return)
  na_action <- match.arg(na_action)
  level <- match.arg(level)
  if (!missing(resolve_splits)) {
    warning("'resolve_splits' is deprecated and ignored: the WMDA assignment ",
            "is already the split antigen wherever WMDA determines one. Use ",
            "level = \"broad\" to roll a split up to its broad instead.",
            call. = FALSE)
  }

  # Handle hla_genotype input
  if (inherits(x, "hla_genotype")) {
    return(.toSerologyGenotype(x, locus, level, return, na_action))
  }

  # Validate character input
  if (!is.character(x)) {
    stop("'x' must be a character vector or hla_genotype object")
  }

  # Load WMDA data
  wmda_data <- .loadWmdaData()

  # Process each allele
  results <- lapply(x, function(allele) {
    .convertSingleAllele(allele, locus, level, na_action, wmda_data)
  })

  results_df <- data.table::rbindlist(results)

  # Return based on format
  switch(return,
         "serology" = results_df$serology_full,
         "data.frame" = as.data.frame(results_df),
         stop("Invalid return type"))
}

#' @noRd
.toSerologyGenotype <- function(geno, locus, level, return, na_action) {
  validateHlaGeno(geno)

  # Get all allele columns. Uses the shared helper rather than a third,
  # slightly different regex: the old one accepted any upper-case token and
  # stopped at copy 2, so a DRB1_3 slot was invisible here while the mismatch
  # and eplet functions saw it.
  df <- geno$data
  allele_cols <- .alleleCols(df, value = TRUE)

  # Extract all alleles
  all_alleles <- unlist(df[, allele_cols, drop = FALSE], use.names = FALSE)
  all_alleles <- all_alleles[!is.na(all_alleles) & nzchar(all_alleles)]
  unique_alleles <- unique(all_alleles)

  # Convert all unique alleles
  wmda_data <- .loadWmdaData()
  conversion_list <- lapply(unique_alleles, function(allele) {
    .convertSingleAllele(allele, locus, level, na_action, wmda_data)
  })
  conversion_df <- data.table::rbindlist(conversion_list)

  # Create lookup
  serology_lookup <- stats::setNames(conversion_df$serology_full, conversion_df$allele)

  if (return == "serology") {
    # Return just the serology values for all alleles in the genotype
    return(serology_lookup[all_alleles])
  }

  if (return == "data.frame") {
    return(as.data.frame(conversion_df))
  }

  if (return == "genotype") {
    # Add *_ser_* columns to the data. The copy index is any run of digits, not
    # just 1 or 2: anchoring on [12] left a DRB1_3 column mapping to itself,
    # which overwrote the allele with its serologic equivalent.
    new_df <- df
    for (col in allele_cols) {
      ser_col <- sub("_([0-9]+)$", "_ser_\\1", col)
      if (identical(ser_col, col)) {
        next
      }
      new_df[[ser_col]] <- unname(serology_lookup[df[[col]]])
    }

    # Built through the one private constructor, so a field added to the class
    # cannot be dropped here. The serologic columns are not allele slots, so
    # .isLocusColumn() leaves them out of the derived calls table.
    return(.newHlaGenotype(
      data = new_df,
      loci = geno$locus_present,
      metadata = geno$metadata,
      typing = geno$typing,
      imgt_version = geno$imgt_version,
      gl = geno$gl,
      provenance = geno$provenance
    ))
  }
}

#' @noRd
.convertSingleAllele <- function(allele, locus_override, level, na_action, wmda_data) {
  # Handle NA/empty
  if (is.na(allele) || !nzchar(trimws(allele))) {
    return(data.table::data.table(
      allele = allele,
      locus = NA_character_,
      allele_2f = NA_character_,
      serology = NA_character_,
      serology_full = NA_character_
    ))
  }

  # Parse the allele
  parsed <- .parseAllele(allele)
  if (is.null(parsed)) {
    return(.handleUnknown(allele, na_action, "Could not parse allele format"))
  }

  allele_locus <- parsed$locus
  allele_2f <- parsed$allele_2f

  # Override locus if specified
  if (!is.null(locus_override)) {
    allele_locus <- locus_override
  }

  # Resolve P-group if present
  if (grepl("P$", allele_2f)) {
    resolved <- .resolvePGroup(allele_locus, allele_2f, wmda_data$pgroups)
    if (!is.null(resolved)) {
      allele_2f <- resolved
    }
  }

  # Look up serology
  serology <- .lookupSerology(allele_locus, allele_2f, wmda_data$serology)

  # WMDA stores "no serologic equivalent" as 0 and "unknown" as ?, in the same
  # column as the antigen numbers. Pasting either onto the locus prefix yields
  # the non-antigens "A0" and "A?", so both are an absent mapping.
  if (is.na(serology) || serology %in% .SEROLOGY_NO_CALL) {
    return(.handleUnknown(allele, na_action, paste0("No serology mapping for ", allele_locus, "*", allele_2f)))
  }

  # Roll a split up to its broad if that is the level asked for. There is no
  # step in the other direction: see the Details of toSerology().
  if (identical(level, "broad")) {
    serology <- .rollUpToBroad(allele_locus, serology, wmda_data)
  }

  # Get serology prefix for full name
  prefix <- .getSerologyPrefix(allele_locus)
  serology_full <- paste0(prefix, serology)

  data.table::data.table(
    allele = allele,
    locus = allele_locus,
    allele_2f = allele_2f,
    serology = serology,
    serology_full = serology_full
  )
}

# .parseAllele() lives in R/utils.R: it is the package-wide allele parser,
# not a serology helper, and callsSchema.R and glstring.R rely on it too.


#' @noRd
.getSerologyPrefix <- function(locus) {
  # Map HLA loci to their serological prefixes
  prefix_map <- c(
    "A" = "A",
    "B" = "B",
    "C" = "Cw",
    "DRA" = "DR",
    "DRB1" = "DR",
    "DRB3" = "DR",
    "DRB4" = "DR",
    "DRB5" = "DR",
    "DQA1" = "DQ",
    "DQB1" = "DQ",
    "DPA1" = "DP",
    "DPB1" = "DP"
  )

  if (locus %in% names(prefix_map)) {
    return(prefix_map[locus])
  }

  # Default: use locus as-is
  locus
}

#' @noRd
.lookupSerology <- function(locus, allele_2f_input, serology_db) {
  # WMDA data has locus with asterisk (e.g., "A*", "DRB1*")
  locus_key <- paste0(locus, "*")

  # Direct lookup using data.table's native column reference in i
  # Need to avoid variable name conflicts with column names
  matches <- serology_db[locus == locus_key & allele_2f == allele_2f_input, ]

  if (nrow(matches) > 0 && !is.na(matches[["serology"]][1])) {
    return(matches[["serology"]][1])
  }

  # Try without leading zeros (e.g., "1:01" instead of "01:01")
  allele_2f_no_lead <- sub("^0+", "", allele_2f_input)
  matches <- serology_db[locus == locus_key & allele_2f == allele_2f_no_lead, ]

  if (nrow(matches) == 0) return(NA_character_)
  matches[["serology"]][1]
}

#' @noRd
.resolvePGroup <- function(locus_input, allele_2f_input, pgroups_db) {
  # P-groups data has locus WITHOUT asterisk (e.g., "A" not "A*")
  locus_key <- locus_input

  # Remove trailing P for lookup
  p_group_key <- sub("P$", "", allele_2f_input)

  # Use data.table's native column reference in i
  matches <- pgroups_db[locus == locus_key & p_group == p_group_key, ]

  if (nrow(matches) == 0 || is.na(matches[["reference_2f"]][1])) {
    # Try with P suffix in lookup
    matches <- pgroups_db[locus == locus_key & p_group == allele_2f_input, ]
  }

  if (nrow(matches) == 0 || is.na(matches[["reference_2f"]][1])) {
    return(NULL)
  }

  matches[["reference_2f"]][1]
}

#' @noRd
.rollUpToBroad <- function(input_locus, serology_input, wmda_data) {
  ser_locus <- .getSerologyPrefix(input_locus)
  splits_db <- wmda_data$splits
  # splits_db is one row per broad, with the broad's splits joined by "/".
  # Going split -> broad means scanning that column, which is a few hundred
  # rows and the only direction the table supports: a split belongs to
  # exactly one broad, while a broad has several splits.
  rows <- splits_db[splits_db[["locus"]] == ser_locus &
                      !is.na(splits_db[["splits"]]), ]
  if (nrow(rows) == 0L) {
    return(serology_input)
  }
  for (i in seq_len(nrow(rows))) {
    members <- trimws(strsplit(rows[["splits"]][i], "/", fixed = TRUE)[[1L]])
    if (serology_input %in% members[nzchar(members)]) {
      return(rows[["broad"]][i])
    }
  }
  # Not a split of anything: an antigen that stands on its own, or already a
  # broad. Either way it is already at the level asked for.
  serology_input
}

#' @noRd
.handleUnknown <- function(allele, na_action, message) {
  if (na_action == "error") {
    stop(message)
  }

  if (na_action == "warn") {
    warning(message)
  }

  data.table::data.table(
    allele = allele,
    locus = NA_character_,
    allele_2f = NA_character_,
    serology = NA_character_,
    serology_full = NA_character_
  )
}

#' @noRd
.loadWmdaData <- function() {
  # Check for cached/updated data first
  cache_dir <- .getWmdaCacheDir()
  cache_file <- file.path(cache_dir, "wmda_cache.rds")

  if (file.exists(cache_file)) {
    tryCatch({
      cached <- readRDS(cache_file)
      # Ensure keys are set (may be lost after loading)
      data.table::setkey(cached$serology, locus, allele_2f)
      data.table::setkey(cached$splits, locus, broad)
      data.table::setkey(cached$pgroups, locus, p_group)
      return(cached)
    }, error = function(e) {
      # Cache corrupted, fall through to bundled data
    })
  }

  # Access bundled package data - try multiple methods
  serology <- NULL
  splits <- NULL
  pgroups <- NULL

  # Method 1: Try from package namespace (when package is loaded)
  tryCatch({
    ns <- asNamespace("deepMatchR")
    serology <- get0("deepMatchR_wmda_serology", envir = ns, ifnotfound = NULL)
    splits <- get0("deepMatchR_wmda_splits", envir = ns, ifnotfound = NULL)
    pgroups <- get0("deepMatchR_wmda_pgroups", envir = ns, ifnotfound = NULL)
  }, error = function(e) NULL)

  # Method 2: Try using utils::data() to load from package
  if (is.null(serology) || is.null(splits) || is.null(pgroups)) {
    tryCatch({
      env <- new.env()
      data("deepMatchR_wmda_serology", package = "deepMatchR", envir = env)
      data("deepMatchR_wmda_splits", package = "deepMatchR", envir = env)
      data("deepMatchR_wmda_pgroups", package = "deepMatchR", envir = env)
      serology <- env$deepMatchR_wmda_serology
      splits <- env$deepMatchR_wmda_splits
      pgroups <- env$deepMatchR_wmda_pgroups
    }, error = function(e) NULL)
  }

  if (is.null(serology) || is.null(splits) || is.null(pgroups)) {
    stop("WMDA data not found. Package data may not be properly installed.")
  }

  # Make copies and set keys (keys are lost during lazy loading)
  serology <- data.table::copy(serology)
  splits <- data.table::copy(splits)
  pgroups <- data.table::copy(pgroups)

  data.table::setkey(serology, locus, allele_2f)
  data.table::setkey(splits, locus, broad)
  data.table::setkey(pgroups, locus, p_group)

  list(
    serology = serology,
    splits = splits,
    pgroups = pgroups
  )
}

#' Where the WMDA reference tables are cached
#'
#' @description
#' `DEEPMATCHR_CACHE_DIR` wins when it is set. Otherwise this is
#' [tools::R_user_dir()], the location Bioconductor expects a package to use
#' and the only one guaranteed to be writable and to survive reinstallation --
#' never the install directory. `tools` is base R, so this needs no package
#' beyond what R ships with.
#'
#' @return A single path. The directory is not created here.
#' @keywords internal
#' @noRd
.getWmdaCacheDir <- function() {
  cache_base <- Sys.getenv("DEEPMATCHR_CACHE_DIR", "")
  if (nzchar(cache_base)) {
    return(cache_base)
  }
  tools::R_user_dir("deepMatchR", which = "cache")
}

#' Update WMDA Nomenclature Data
#'
#' Downloads fresh WMDA nomenclature data from the IMGT/HLA GitHub repository
#' and caches it locally for use by \code{\link{toSerology}}.
#'
#' @param version Character. The IMGT/HLA version to download. Default is "Latest"
#'   for the most recent release. Can also be a specific version tag (e.g., "3.54.0").
#' @param cache_dir Character. Directory to store cached data. If NULL (default),
#'   uses the package's default cache location.
#' @param force Logical. If TRUE, re-download even if cached data exists.
#' @param verbose Logical. If TRUE (default), print progress messages.
#'
#' @return Invisibly returns the path to the cache directory.
#'
#' @details
#' The WMDA nomenclature files are downloaded from:
#' \url{https://github.com/ANHIG/IMGTHLA}
#'
#' Downloaded files:
#' \itemize{
#'   \item \code{rel_dna_ser.txt}: DNA to serology mappings
#'   \item \code{rel_ser_ser.txt}: Broad to split relationships
#'   \item \code{hla_nom_p.txt}: P-group definitions
#' }
#'
#' The cache is stored as a single RDS file for fast loading. To clear the cache
#' and revert to bundled data, delete the cache directory or set the environment
#' variable \code{DEEPMATCHR_CACHE_DIR} to a new location.
#'
#' @examples
#' # Where the cache that toSerology() reads would live. Nothing is
#' # downloaded and nothing is written.
#' print(tools::R_user_dir("deepMatchR", which = "cache"))
#'
#' \dontrun{
#' # Update to the latest WMDA data (requires internet). This writes to the
#' # user cache above, so it is never run by R CMD check -- an example that
#' # populated that cache would change what toSerology() returns for the rest
#' # of the session.
#' updateWmdaData()
#'
#' # Force re-download even if cache exists
#' updateWmdaData(force = TRUE)
#'
#' # Download somewhere throwaway instead, leaving the real cache alone
#' updateWmdaData(cache_dir = file.path(tempdir(), "wmda-scratch"))
#' }
#'
#' @seealso \code{\link{toSerology}}
#' @export
updateWmdaData <- function(version = "Latest",
                           cache_dir = NULL,
                           force = FALSE,
                           verbose = TRUE) {

  # Determine cache directory
  if (is.null(cache_dir)) {
    cache_dir <- .getWmdaCacheDir()
  }

  # Create cache directory if needed
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE)
  }

  cache_file <- file.path(cache_dir, "wmda_cache.rds")
  version_file <- file.path(cache_dir, "wmda_version.txt")

  # Check if update needed
  if (!force && file.exists(cache_file) && file.exists(version_file)) {
    cached_version <- readLines(version_file, n = 1, warn = FALSE)
    if (cached_version == version) {
      if (verbose) message("Cache is up to date (version: ", version, ")")
      return(invisible(cache_dir))
    }
  }

  # Build URL base
  base_url <- paste0("https://raw.githubusercontent.com/ANHIG/IMGTHLA/", version, "/wmda/")

  if (verbose) message("Downloading WMDA data (version: ", version, ")...")

  # Download and parse files. rel_ser_ser.txt comes first because it carries
  # the allele-level-code to antigen mapping that rel_dna_ser.txt needs.
  tryCatch({
    # Download rel_ser_ser.txt
    if (verbose) message("  Downloading rel_ser_ser.txt...")
    ser_ser_lines <- .downloadWmdaFile("rel_ser_ser.txt", base_url)
    splits_dt <- .parseSerSer(ser_ser_lines)
    code_map <- .parseSerAssoc(ser_ser_lines)

    # Download rel_dna_ser.txt
    if (verbose) message("  Downloading rel_dna_ser.txt...")
    dna_ser_lines <- .downloadWmdaFile("rel_dna_ser.txt", base_url)
    serology_dt <- .parseDnaSer(dna_ser_lines, code_map)

    # Download hla_nom_p.txt
    if (verbose) message("  Downloading hla_nom_p.txt...")
    nom_p_lines <- .downloadWmdaFile("hla_nom_p.txt", base_url)
    pgroups_dt <- .parseNomP(nom_p_lines)

    # Download hla_nom_g.txt
    if (verbose) message("  Downloading hla_nom_g.txt...")
    nom_g_lines <- .downloadWmdaFile("hla_nom_g.txt", base_url)

    # Download hla_nom.txt
    if (verbose) message("  Downloading hla_nom.txt...")
    nom_lines <- .downloadWmdaFile("hla_nom.txt", base_url)

    groups_dt <- data.table::rbindlist(list(
      .parseNomGroups(nom_p_lines, "P"),
      .parseNomGroups(nom_g_lines, "G")
    ))
    history <- .parseHlaNom(nom_lines)

    # Set keys for fast lookup
    data.table::setkey(serology_dt, locus, allele_2f)
    data.table::setkey(splits_dt, locus, broad)
    data.table::setkey(pgroups_dt, locus, p_group)

    # Save to cache
    if (verbose) message("  Saving to cache...")
    wmda_data <- list(
      serology = serology_dt,
      splits = splits_dt,
      pgroups = pgroups_dt
    )
    saveRDS(wmda_data, cache_file)

    # The nomenclature tables go in a cache of their own. A cache written by
    # an earlier version of this package has no nomenclature tables in it, and
    # .loadWmdaData() errors when any of its three are missing: keeping the
    # two apart means an old cache keeps serving serology instead of becoming
    # unreadable.
    alleles_dt <- history[is.na(get("deleted")), list(locus = get("locus"),
                                                     allele = get("allele"),
                                                     assigned = get("assigned"))]
    deleted_dt <- history[!is.na(get("deleted"))]
    for (dt in list(groups_dt, alleles_dt, deleted_dt)) {
      data.table::setattr(dt, "imgt_version", version)
      data.table::setattr(dt, "source_date", as.character(Sys.Date()))
    }
    data.table::setkeyv(groups_dt, c("locus", "allele", "type"))
    data.table::setkeyv(alleles_dt, c("locus", "allele"))
    data.table::setkeyv(deleted_dt, c("locus", "allele"))
    saveRDS(list(groups = groups_dt, alleles = alleles_dt,
                 deleted = deleted_dt),
            file.path(cache_dir, "nomenclature_cache.rds"))
    .resetNomenclatureCache()

    writeLines(version, version_file)

    if (verbose) {
      message("Done! Cached ", nrow(serology_dt), " serology mappings, ",
              nrow(splits_dt), " split mappings, ",
              nrow(pgroups_dt), " P-groups, ",
              nrow(groups_dt), " group memberships, ",
              nrow(alleles_dt), " current and ",
              nrow(deleted_dt), " withdrawn allele names")
      message("Cache location: ", cache_dir)
    }

  }, error = function(e) {
    stop("Failed to update WMDA data: ", e$message)
  })

  invisible(cache_dir)
}

#' @noRd
.downloadWmdaFile <- function(filename, base_url) {
  url <- paste0(base_url, filename)

  lines <- tryCatch(
    readLines(url, warn = FALSE),
    error = function(e) {
      stop("Failed to download ", filename, " from ", url, ": ", e$message)
    }
  )

  # Remove comment lines (starting with #)
  lines <- lines[!grepl("^#", lines)]
  lines <- lines[nzchar(trimws(lines))]

  lines
}

#' Map a WMDA allele-level serologic code onto its antigen number
#'
#' @description
#' `rel_dna_ser.txt` does not always name an antigen. For roughly half of the
#' class I and DRB1 alleles it gives a four-digit *allele-level* code instead
#' -- `A*02:01` is reported as `0201`, not as `2`. Pasting that onto the locus
#' prefix yields "A0201", which is not a serologic specificity, so the code has
#' to be rolled up to its antigen first.
#'
#' The roll-up table is the fourth field of `rel_ser_ser.txt`
#' (`A;2;;0201/0202/0203/...`), which [.parseSerAssoc()] turns into a lookup.
#' It is not derivable by string surgery: `4013` is B47, `1502` is B75 and
#' `4802` is B72, so the leading digits of the code are not the antigen.
#'
#' Codes absent from that table -- all of DPB1, which has no `rel_ser_ser.txt`
#' entries at all, plus a handful of class I stragglers -- fall back to the
#' leading digits with leading zeros dropped. That is WMDA's own convention
#' where the roll-up is unstated: `0401` becomes DP4 (historically DPw4) and
#' `6702` becomes B67.
#'
#' @param code Character vector of serology values, antigen numbers and
#'   allele-level codes mixed together.
#' @param ser_locus Character vector of serologic locus prefixes
#'   (`"A"`, `"Cw"`, `"DR"`, ...), parallel to `code`.
#' @param code_map A [.parseSerAssoc()] table, or `NULL` to skip the roll-up.
#' @return A character vector the same length as `code`.
#' @keywords internal
#' @noRd
.rollUpSerologyCode <- function(code, ser_locus, code_map) {
  out <- code
  # Only four-digit codes are allele-level; 1-2 digits are already antigens,
  # and the no-call sentinels "0" and "?" must pass through untouched.
  is_code <- !is.na(code) & grepl("^[0-9]{4}$", code)

  if (any(is_code) && !is.null(code_map) && nrow(code_map) > 0L) {
    hit <- match(
      paste(ser_locus[is_code], code[is_code]),
      paste(code_map$locus, code_map$code)
    )
    mapped <- code_map$antigen[hit]
    out[is_code] <- ifelse(is.na(mapped), code[is_code], mapped)
  }

  # The two steps below run unconditionally. Gating them on `is_code` would
  # make the result depend on what else happened to be in the same batch:
  # a zero-padded "01" normalises either way, not only when a four-digit code
  # keeps it company.

  # Anything still four digits was not in the roll-up table.
  still <- !is.na(out) & grepl("^[0-9]{4}$", out)
  out[still] <- substr(out[still], 1L, 2L)

  # Normalise leading zeros. WMDA writes the class I and DRB1 antigens bare
  # ("1", "2") but the DP and DQ alpha groups zero-padded ("01", "02"), and the
  # fallback above inherits the padding. Without this, DPB1*01:01 would come
  # out as "DP01" while DPB1*04:01 came out as "DP4". The lookahead keeps the
  # "0" no-call sentinel intact.
  num <- !is.na(out) & grepl("^[0-9]+$", out)
  out[num] <- sub("^0+(?=[0-9])", "", out[num], perl = TRUE)
  out
}

#' @noRd
.parseDnaSer <- function(lines, code_map = NULL) {
  # Split by semicolon
  parsed <- strsplit(lines, ";")

  dt <- data.table::data.table(
    locus = vapply(parsed, `[`, character(1), 1),
    allele = vapply(parsed, `[`, character(1), 2),
    unambiguous = vapply(parsed, function(x) if (length(x) >= 3) x[3] else "", character(1)),
    possible = vapply(parsed, function(x) if (length(x) >= 4) x[4] else "", character(1)),
    assumed = vapply(parsed, function(x) if (length(x) >= 5) x[5] else "", character(1)),
    expert = vapply(parsed, function(x) if (length(x) >= 6) x[6] else "", character(1))
  )

  # Clean up empty strings to NA
  dt[unambiguous == "", unambiguous := NA_character_]
  dt[possible == "", possible := NA_character_]
  dt[assumed == "", assumed := NA_character_]
  dt[expert == "", expert := NA_character_]

  # Extract two-field allele
  dt[, allele_2f := sub("^([^:]+:[^:]+).*", "\\1", allele)]

  # Choose best serology
  dt[, serology := data.table::fifelse(
    !is.na(unambiguous), unambiguous,
    data.table::fifelse(!is.na(possible), possible,
                        data.table::fifelse(!is.na(assumed), assumed, expert))
  )]

  # Handle multiple assignments (take first)
  dt[, serology := sub("/.*", "", serology)]

  # Roll four-digit allele-level codes up to their antigen number.
  # .getSerologyPrefix() takes one locus, so group and use the group's value.
  dt[, ser_locus := unname(.getSerologyPrefix(sub("\\*$", "", locus[1]))),
     by = "locus"]
  dt[, serology := .rollUpSerologyCode(serology, ser_locus, code_map)]
  dt[, ser_locus := NULL]

  # Keep only rows with serology
  dt <- dt[!is.na(serology) & nzchar(serology)]

  # Deduplicate
  dt <- unique(dt, by = c("locus", "allele_2f"))

  dt[, .(locus, allele_2f, serology)]
}

#' @noRd
.parseSerSer <- function(lines) {
  parsed <- strsplit(lines, ";")

  dt <- data.table::data.table(
    locus = vapply(parsed, `[`, character(1), 1),
    broad = vapply(parsed, function(x) if (length(x) >= 2) x[2] else "", character(1)),
    split = vapply(parsed, function(x) if (length(x) >= 3) x[3] else "", character(1))
  )

  dt <- dt[nzchar(broad) & nzchar(split)]

  # Aggregate splits. The separator is "/", matching both the source file and
  # the bundled deepMatchR_wmda_splits table, so .resolveBroadToSplit() can
  # split downloaded and bundled data the same way.
  dt_agg <- dt[, .(splits = paste(unique(split), collapse = "/")), by = .(locus, broad)]

  dt_agg
}

#' Allele-level serologic codes associated with each antigen
#'
#' @description
#' The fourth field of `rel_ser_ser.txt` lists the four-digit allele-level
#' codes that roll up to an antigen -- `A;2;;0201/0202/0203/...`. This is the
#' lookup [.rollUpSerologyCode()] needs to turn `rel_dna_ser.txt`'s codes into
#' antigen numbers.
#'
#' Only A, B, Cw and DR have these entries; DP and DQ have none.
#'
#' @param lines Comment-stripped lines of `rel_ser_ser.txt`.
#' @return A `data.table` of `locus` (serologic prefix), `code` and `antigen`.
#' @keywords internal
#' @noRd
.parseSerAssoc <- function(lines) {
  parsed <- strsplit(lines, ";")

  rows <- lapply(parsed, function(x) {
    if (length(x) < 4L || !nzchar(x[4])) return(NULL)
    codes <- trimws(strsplit(x[4], "/", fixed = TRUE)[[1]])
    codes <- codes[nzchar(codes)]
    if (length(codes) == 0L) return(NULL)
    data.table::data.table(locus = x[1], code = codes, antigen = x[2])
  })

  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0L) {
    return(data.table::data.table(
      locus = character(0), code = character(0), antigen = character(0)
    ))
  }

  unique(data.table::rbindlist(rows), by = c("locus", "code"))
}

#' @noRd
.parseNomP <- function(lines) {
  parsed <- strsplit(lines, ";")

  results <- lapply(parsed, function(x) {
    if (length(x) < 2) return(NULL)

    allele_part <- x[1]
    p_group <- x[2]

    if (!grepl("\\*", allele_part)) return(NULL)

    locus <- sub("\\*.*", "", allele_part)
    alleles_str <- sub("^[^*]+\\*", "", allele_part)
    alleles <- strsplit(alleles_str, "/")[[1]]
    alleles_2f <- sub("^([^:]+:[^:]+).*", "\\1", alleles)

    data.table::data.table(
      locus = locus,
      p_group = p_group,
      reference_2f = alleles_2f[1]
    )
  })

  dt <- data.table::rbindlist(results[!vapply(results, is.null, logical(1))])
  unique(dt, by = c("locus", "p_group"))
}

#' Clear WMDA Cache
#'
#' Removes the cached WMDA data, causing \code{\link{toSerology}} to revert
#' to using the bundled package data.
#'
#' @param cache_dir Character. Directory containing cached data. If NULL,
#'   uses the default cache location.
#' @param verbose Logical. If TRUE (default), print status message.
#'
#' @return Invisibly returns TRUE if cache was cleared, FALSE if no cache existed.
#'
#' @examples
#' # Check if cache exists (safe operation, no side effects)
#' cache_dir <- file.path(tempdir(), "wmda_cache_test")
#' # This will report "No WMDA cache found" since we use a temp directory
#' clearWmdaCache(cache_dir = cache_dir)
#'
#' \dontrun{
#' # Clear the default WMDA cache. Not run by R CMD check: it would delete a
#' # cache the user built with updateWmdaData().
#' clearWmdaCache()
#' }
#'
#' @seealso \code{\link{updateWmdaData}}, \code{\link{toSerology}}
#' @export
clearWmdaCache <- function(cache_dir = NULL, verbose = TRUE) {
  if (is.null(cache_dir)) {
    cache_dir <- .getWmdaCacheDir()
  }

  cache_file <- file.path(cache_dir, "wmda_cache.rds")
  version_file <- file.path(cache_dir, "wmda_version.txt")

  removed <- FALSE

  if (file.exists(cache_file)) {
    file.remove(cache_file)
    removed <- TRUE
  }

  if (file.exists(version_file)) {
    file.remove(version_file)
    removed <- TRUE
  }

  if (verbose) {
    if (removed) {
      message("WMDA cache cleared")
    } else {
      message("No WMDA cache found")
    }
  }

  invisible(removed)
}


#' Parse hla_nom_p.txt or hla_nom_g.txt into allele-level membership
#'
#' @description
#' Both files share one layout: locus, a `/`-separated member list, and the
#' group name.
#'
#' ```
#' A*;01:01:01:01/01:01:01:02N/.../01:01:533;01:01:01G
#' A*;01:01:02;
#' ```
#'
#' A row whose third field is empty is an allele that belongs to no group and
#' is dropped: "no group" is the absence of a row, not a group named `""`.
#'
#' @param lines Lines of the file, comments included.
#' @param type `"P"` or `"G"`.
#' @return A data.table of `locus`, `allele`, `group`, `type`.
#' @keywords internal
#' @noRd
.parseNomGroups <- function(lines, type) {
  lines <- lines[!startsWith(lines, "#") & nzchar(trimws(lines))]
  rows <- strsplit(lines, ";", fixed = TRUE)
  locus <- vapply(rows, function(x) x[1L], character(1))
  members <- vapply(rows, function(x) if (length(x) >= 2L) x[2L] else "",
                    character(1))
  group <- vapply(rows, function(x) if (length(x) >= 3L) x[3L] else "",
                  character(1))
  keep <- which(nzchar(group))
  if (length(keep) == 0L) {
    return(data.table::data.table(locus = character(0), allele = character(0),
                                  group = character(0), type = character(0)))
  }
  out <- data.table::rbindlist(lapply(keep, function(i) {
    m <- strsplit(members[i], "/", fixed = TRUE)[[1L]]
    data.table::data.table(locus = sub("[*]$", "", locus[i]), allele = m,
                           group = group[i], type = type)
  }))
  out
}


#' Parse hla_nom.txt into the allele history
#'
#' @description
#' The layout is `Locus;Allele;DateAssigned;DateDeleted;ReplacedBy;Reason`. A
#' row with a deletion date is a name that is no longer valid.
#'
#' Rows whose locus field carries no asterisk are serological specificities,
#' not allele names -- `A;1;19680101` is the antigen A1 -- and are dropped,
#' since [validateAllele()] is about allele names and [toSerology()] is the
#' route to antigens.
#'
#' @param lines Lines of the file, comments included.
#' @return A data.table of `locus`, `allele`, `assigned`, `deleted`,
#'   `replaced_by`, `reason`.
#' @keywords internal
#' @noRd
.parseHlaNom <- function(lines) {
  lines <- lines[!startsWith(lines, "#") & nzchar(trimws(lines))]
  rows <- strsplit(lines, ";", fixed = TRUE)
  field <- function(i) {
    v <- vapply(rows, function(x) if (length(x) >= i) x[i] else "",
                character(1))
    v[!nzchar(v)] <- NA_character_
    v
  }
  raw_locus <- field(1L)
  out <- data.table::data.table(
    locus       = sub("[*]$", "", raw_locus),
    allele      = field(2L),
    assigned    = field(3L),
    deleted     = field(4L),
    replaced_by = field(5L),
    reason      = field(6L)
  )
  out[!is.na(raw_locus) & grepl("[*]$", raw_locus) & !is.na(out$allele)]
}

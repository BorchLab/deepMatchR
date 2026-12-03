# R/mac.R
#
# NMDP multiple-allele codes (MACs). A MAC writes an ambiguous typing as a
# letter code in place of the second field: "A*01:AB" stands for the allele
# list the code AB names. The codes are not derivable -- they are a registry
# the NMDP maintains -- and the registry is a 50 MB download, so it is fetched
# on request and cached, never bundled.
#
# The expansion rule, which is the whole substance of this file:
#
#   A code's subtype list is either a list of second fields ("AB -> 01/02")
#   or a list of complete designations ("BM -> 13:05/13:06/14:05"). The two
#   are told apart by whether any entry contains a colon, not by the "*"
#   marker in the first column of alpha.v3.txt, which carries the same
#   information redundantly.
#
#   For a second-field list, "A*01:AB" expands to A*01:01 and A*01:02: the
#   code's entries fill the field the code occupies.
#
#   For a complete-designation list, "DRB1*13:BM" expands to DRB1*13:05,
#   DRB1*13:06 and DRB1*14:05: the entries replace both fields, so the
#   expansion can leave the first field the typing was written with. That is
#   the point of those codes -- they span antigen groups.
#
# An expansion is then filtered against the current allele list, because a
# code's membership is fixed when the code is issued while the alleles that
# exist keep changing: a code can name a designation IMGT has since withdrawn.


#' @noRd
.macEnv <- new.env(parent = emptyenv())

#' Default MAC registry URL
#'
#' @description
#' `numer.v3.zip` and `alpha.v3.zip` hold the same registry sorted differently.
#' `numer.v3` is half the size and this code looks codes up in a hash rather
#' than by file order, so the sort is irrelevant and the smaller file wins.
#'
#' @keywords internal
#' @noRd
.MAC_URL <- "https://hml.nmdp.org/mac/files/numer.v3.zip"


#' Download and cache the NMDP multiple-allele code registry
#'
#' @description
#' Fetches the NMDP MAC registry and caches it so [expandMAC()] can resolve
#' codes offline afterwards. The registry is around 50 MB compressed and is not
#' redistributable, so it is not shipped with the package and this has to be
#' run once before codes can be expanded.
#'
#' @details
#' The cache lives beside the WMDA cache, under
#' `tools::R_user_dir("deepMatchR", "cache")`, and holds one code-to-subtype
#' table plus the registry's own "LAST UPDATED" date. Re-running refreshes it;
#' `force = FALSE` returns early when a cache already exists.
#'
#' The NMDP publishes the registry under its own terms. Check them before
#' redistributing the cached table.
#'
#' @param cache_dir Directory for the cache. Defaults to the package cache.
#' @param url Registry URL. Defaults to NMDP's `numer.v3.zip`. A local path to
#'   an already-downloaded `.zip` or `.txt` is also accepted, which is how to
#'   load the registry on a machine with no outbound network.
#' @param force Logical. Re-download even when a cache is present.
#' @param verbose Logical. Report progress.
#'
#' @return Invisibly, the cache directory.
#'
#' @examples
#' \donttest{
#' # Needs a 50 MB download from hml.nmdp.org.
#' if (interactive()) {
#'   updateMACData()
#' }
#' }
#'
#' @seealso [expandMAC()], [updateWmdaData()]
#' @export
updateMACData <- function(cache_dir = NULL, url = NULL, force = FALSE,
                          verbose = TRUE) {
  if (is.null(cache_dir)) {
    cache_dir <- .getWmdaCacheDir()
  }
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE)
  }
  cache_file <- file.path(cache_dir, "mac_cache.rds")
  if (!force && file.exists(cache_file)) {
    if (verbose) {
      message("MAC cache already present (", cache_file, "). ",
              "Use force = TRUE to refresh.")
    }
    return(invisible(cache_dir))
  }

  src <- if (is.null(url)) .MAC_URL else url
  local <- !grepl("^[a-z]+://", src)

  if (local) {
    if (!file.exists(src)) {
      stop("'url' looks like a local path but '", src, "' does not exist.",
           call. = FALSE)
    }
    path <- src
  } else {
    if (verbose) {
      message("Downloading the NMDP MAC registry from ", src,
              " (around 50 MB)...")
    }
    path <- tempfile(fileext = if (grepl("[.]zip$", src)) ".zip" else ".txt")
    ok <- tryCatch({
      utils::download.file(src, path, mode = "wb", quiet = !verbose)
      TRUE
    }, error = function(e) {
      stop("Failed to download the MAC registry: ", conditionMessage(e),
           call. = FALSE)
    })
    stopifnot(isTRUE(ok))
  }

  lines <- .readMacArchive(path)
  tab <- .parseMacTable(lines)

  if (verbose) message("Saving to cache...")
  saveRDS(tab, cache_file)
  .resetMacCache()

  if (verbose) {
    message("Done! Cached ", nrow(tab), " codes (registry updated ",
            attr(tab, "last_updated"), ")")
    message("Cache location: ", cache_dir)
  }
  invisible(cache_dir)
}


#' Read the registry out of a zip archive or a plain text file
#'
#' @param path Path to `numer.v3.zip`, `alpha.v3.zip`, or the unpacked text.
#' @return Character vector of lines.
#' @keywords internal
#' @noRd
.readMacArchive <- function(path) {
  if (grepl("[.]zip$", path, ignore.case = TRUE)) {
    inside <- utils::unzip(path, list = TRUE)
    if (nrow(inside) == 0L) {
      stop("The MAC archive is empty.", call. = FALSE)
    }
    dir <- tempfile()
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    utils::unzip(path, files = inside$Name[1L], exdir = dir)
    path <- file.path(dir, inside$Name[1L])
  }
  readLines(path, warn = FALSE)
}


#' Parse the MAC registry text
#'
#' @description
#' Both published spellings are read, and the header row says which. The
#' columns are tab-separated in the files themselves; they are shown here
#' separated by spaces so that this page contains no literal tabs:
#'
#' ```
#' "LAST UPDATED: 12/03/26"
#' *  CODE  SUBTYPE    <- alpha.v3.txt, three tab-separated columns
#' ```
#' ```
#' "LAST UPDATED: 09/30/20"
#' CODE  SUBTYPE       <- numer.v3.txt, two tab-separated columns
#' ```
#'
#' The `*` column marks codes whose subtype list holds complete designations
#' rather than single fields. It is read but not relied on: the presence of a
#' colon in the list is the same fact, available in both spellings.
#'
#' @param lines Lines of the registry file.
#' @return A data.table of `code` and `subtype`, with a `last_updated`
#'   attribute.
#' @keywords internal
#' @noRd
.parseMacTable <- function(lines) {
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) < 2L) {
    stop("The MAC registry has no data rows.", call. = FALSE)
  }

  updated <- NA_character_
  hdr <- grep("LAST UPDATED", lines[seq_len(min(5L, length(lines)))])
  if (length(hdr) > 0L) {
    updated <- trimws(gsub("[\"]", "",
                           sub(".*LAST UPDATED:", "", lines[hdr[1L]])))
  }

  col_row <- grep("^[*\t ]*CODE\t", lines)
  if (length(col_row) == 0L) {
    stop("The MAC registry has no 'CODE\tSUBTYPE' header row; the file ",
         "layout is not one this reader knows.", call. = FALSE)
  }
  col_row <- col_row[1L]
  if (col_row >= length(lines)) {
    stop("No usable code rows in the MAC registry.", call. = FALSE)
  }
  n_cols <- length(strsplit(lines[col_row], "\t", fixed = TRUE)[[1L]])

  # seq.int() counts down when the start is past the end, which would make
  # body the header row read backwards and parse "CODE" as a code.
  body <- lines[seq.int(col_row + 1L, length(lines))]
  parts <- strsplit(body, "\t", fixed = TRUE)
  take <- if (n_cols >= 3L) c(2L, 3L) else c(1L, 2L)

  code <- vapply(parts, function(p)
    if (length(p) >= take[1L]) trimws(p[take[1L]]) else NA_character_,
    character(1))
  subtype <- vapply(parts, function(p)
    if (length(p) >= take[2L]) trimws(p[take[2L]]) else NA_character_,
    character(1))

  keep <- !is.na(code) & nzchar(code) & !is.na(subtype) & nzchar(subtype) &
    grepl("^[A-Z]+$", code)
  out <- data.table::data.table(code = code[keep], subtype = subtype[keep])
  if (nrow(out) == 0L) {
    stop("No usable code rows in the MAC registry.", call. = FALSE)
  }
  out <- unique(out, by = "code")
  data.table::setkeyv(out, "code")
  data.table::setattr(out, "last_updated", updated)
  out
}


#' Load the cached MAC registry
#' @keywords internal
#' @noRd
.loadMacData <- function() {
  hit <- .macEnv[["table"]]
  if (!is.null(hit)) {
    return(hit)
  }
  cache_file <- file.path(.getWmdaCacheDir(), "mac_cache.rds")
  if (!file.exists(cache_file)) {
    stop("No MAC registry cached. Run updateMACData() once to download it ",
         "(around 50 MB from hml.nmdp.org); it is not shipped with the ",
         "package.", call. = FALSE)
  }
  tab <- readRDS(cache_file)
  data.table::setkeyv(tab, "code")
  .macEnv[["table"]] <- tab
  tab
}


#' Forget the memoised MAC registry
#' @keywords internal
#' @noRd
.resetMacCache <- function() {
  if (!is.null(.macEnv[["table"]])) {
    rm("table", envir = .macEnv)
  }
  invisible(NULL)
}


#' Expand NMDP multiple-allele codes into allele lists
#'
#' @description
#' Resolves a MAC such as `"A*01:AB"` into the alleles it stands for. Run
#' [updateMACData()] once first: the registry is a 50 MB download that the
#' NMDP publishes under its own terms, so it is cached rather than bundled.
#'
#' @details
#' A code's subtype list is either a list of second fields or a list of
#' complete two-field designations, and the two expand differently.
#'
#' `"A*01:AB"` against the list `01/02` gives `A*01:01` and `A*01:02`: the
#' code's entries fill the field the code occupies.
#'
#' `"DRB1*13:BM"` against the list `13:05/13:06/14:05` gives `DRB1*13:05`,
#' `DRB1*13:06` and `DRB1*14:05`: the entries replace both fields, so the
#' expansion can leave the first field the typing was written with. Those
#' codes exist precisely to span antigen groups, and an expansion that forced
#' the written first field back on would drop members.
#'
#' The expansion is then filtered against the current IPD-IMGT/HLA allele
#' list, because a code's membership is fixed when the code is issued while
#' the set of alleles that exist keeps changing. `n_dropped` counts members
#' that no longer name a current allele; set `filter = FALSE` to see them.
#'
#' A name is only treated as a MAC when it has exactly two fields and the
#' second is alphabetic. `"A*01:01"` is an allele, `"A*01:01:AB"` is not a
#' spelling the registry defines, and both come back unchanged with
#' `is_mac = FALSE`.
#'
#' @param x Character vector of allele names, or an `hla_genotype`.
#' @param filter Logical. Drop expansion members that are not current alleles.
#' @param verbose Logical. Report what was expanded.
#'
#' @return For a character vector, a `data.frame` with one row per input name:
#'   `allele`, `is_mac`, `code`, `n_alleles`, `n_dropped` and `expansion` (a
#'   list column of character vectors). For an `hla_genotype`, the object with
#'   the `candidates` of its `nmdp_code` calls filled in and those calls
#'   retyped as `ambiguity_list`.
#'
#' @examples
#' # Names that are not codes need no registry at all.
#' expandMAC(c("A*01:01", "B*07:02"), verbose = FALSE)
#'
#' \donttest{
#' # Expanding a code needs the cached registry, so this is skipped unless
#' # updateMACData() has been run on this machine.
#' if (file.exists(file.path(tools::R_user_dir("deepMatchR", "cache"),
#'                           "mac_cache.rds"))) {
#'   expandMAC("A*01:AB")
#' }
#' }
#'
#' @seealso [updateMACData()], [validateAllele()], [parseGLString()]
#' @export
expandMAC <- function(x, filter = TRUE, verbose = TRUE) {
  if (inherits(x, "hla_genotype")) {
    return(.expandMacGenotype(x, filter = filter, verbose = verbose))
  }
  x <- unname(if (is.character(x)) x else as.character(x))
  n <- length(x)
  out <- data.frame(
    allele = x,
    is_mac = rep(FALSE, n),
    code = rep(NA_character_, n),
    n_alleles = rep(NA_integer_, n),
    n_dropped = rep(NA_integer_, n),
    stringsAsFactors = FALSE
  )
  out$expansion <- replicate(n, character(0), simplify = FALSE)
  if (n == 0L) {
    return(out)
  }

  mac <- .macParts(x)
  if (!any(mac$is_mac)) {
    if (isTRUE(verbose)) {
      message("No multiple-allele codes found in ", n, " name",
              if (n == 1L) "" else "s", ".")
    }
    return(out)
  }

  tab <- .loadMacData()
  current <- if (isTRUE(filter)) .loadNomenclatureData()$alleles else NULL

  for (i in which(mac$is_mac)) {
    res <- .expandOneMac(mac$locus[i], mac$field1[i], mac$code[i], tab,
                         current)
    out$is_mac[i] <- TRUE
    out$code[i] <- mac$code[i]
    out$expansion[[i]] <- res$alleles
    out$n_alleles[i] <- length(res$alleles)
    out$n_dropped[i] <- res$n_dropped
  }

  if (isTRUE(verbose)) {
    nm <- sum(out$is_mac)
    unknown <- sum(out$is_mac & out$n_alleles == 0L)
    dropped <- sum(out$n_dropped, na.rm = TRUE)
    message("Expanded ", nm - unknown, " of ", nm, " code",
            if (nm == 1L) "" else "s",
            " (registry updated ", attr(tab, "last_updated"), ")",
            if (dropped > 0L)
              paste0("; dropped ", dropped,
                     " member(s) that are not current alleles") else "")
    if (unknown > 0L) {
      message("  ", unknown, " code", if (unknown == 1L) "" else "s",
              " not in the registry; run updateMACData(force = TRUE) if the ",
              "cache is stale")
    }
  }
  out
}


#' Split names into locus, first field and code
#'
#' @description
#' A MAC is `LOCUS*FIELD1:CODE` with exactly two fields and an alphabetic
#' second. Anything else is not a MAC, including a three-field name whose last
#' field is alphabetic, which the registry does not define.
#'
#' @keywords internal
#' @noRd
.macParts <- function(x) {
  n <- length(x)
  locus <- rep(NA_character_, n)
  field1 <- rep(NA_character_, n)
  code <- rep(NA_character_, n)
  is_mac <- rep(FALSE, n)

  hit <- !is.na(x) & grepl("^[^*]+[*][0-9]+:[A-Za-z]+$", x)
  if (any(hit)) {
    locus[hit] <- sub("[*].*$", "", x[hit])
    rest <- sub("^[^*]*[*]", "", x[hit])
    field1[hit] <- sub(":.*$", "", rest)
    code[hit] <- toupper(sub("^.*:", "", rest))
    is_mac[hit] <- TRUE
  }
  list(locus = locus, field1 = field1, code = code, is_mac = is_mac)
}


#' Expand one code
#' @keywords internal
#' @noRd
.expandOneMac <- function(locus, field1, code, tab, current) {
  # match() on the column, not tab[list(code)]: "code" names both this
  # argument and a column of the registry, and data.table would evaluate the
  # i expression inside the table and join the column against itself.
  i <- match(code, tab[["code"]])
  if (is.na(i)) {
    return(list(alleles = character(0), n_dropped = 0L))
  }
  members <- strsplit(tab[["subtype"]][i], "/", fixed = TRUE)[[1L]]
  members <- members[nzchar(members)]
  if (length(members) == 0L) {
    return(list(alleles = character(0), n_dropped = 0L))
  }

  # A colon anywhere in the list means the entries are complete designations,
  # and then they replace both fields rather than filling the second.
  complete <- any(grepl(":", members, fixed = TRUE))
  tails <- if (complete) members else paste0(field1, ":", members)
  alleles <- paste0(locus, "*", tails)

  n_dropped <- 0L
  if (!is.null(current)) {
    # Plain vectors, not a keyed join: "locus" is both this function's
    # argument and a column of the allele table, and data.table evaluates i
    # inside the table's frame, so current[list(locus)] would join the column
    # against itself.
    bare <- sub("^HLA-", "", locus)
    known <- current[["allele"]][current[["locus"]] == bare]
    # A registry member is a two-field designation, so it matches a current
    # allele either exactly or as a field-aligned prefix of a deeper one.
    keep <- vapply(tails, function(t) {
      any(known == t) || any(startsWith(known, paste0(t, ":")))
    }, logical(1), USE.NAMES = FALSE)
    n_dropped <- as.integer(sum(!keep))
    alleles <- alleles[keep]
  }
  list(alleles = alleles, n_dropped = n_dropped)
}


#' Fill the candidates of an object's nmdp_code calls
#' @keywords internal
#' @noRd
.expandMacGenotype <- function(x, filter, verbose) {
  calls <- data.table::copy(hlaCalls(x))
  idx <- which(calls[["call_type"]] == "nmdp_code")
  if (length(idx) == 0L) {
    if (isTRUE(verbose)) {
      message("No calls typed as 'nmdp_code' in this object.")
    }
    return(x)
  }

  res <- expandMAC(calls[["allele_raw"]][idx], filter = filter,
                   verbose = verbose)
  filled <- res$n_alleles > 0L & !is.na(res$n_alleles)
  if (!any(filled)) {
    return(x)
  }

  hit <- idx[filled]
  cand <- res$expansion[filled]
  # An expanded code is an ambiguity list, which is a call type the schema
  # already has: the candidates are known, the single allele is still not.
  # Codes the registry did not resolve stay 'nmdp_code', which is the honest
  # label for "we know it is a code and we could not expand it".
  calls[hit, "candidates" := list(cand)]
  calls[hit, "call_type" := "ambiguity_list"]
  calls[hit, "resolution" := vapply(cand, function(v)
    .alleleResolution(v[1L]), integer(1), USE.NAMES = FALSE)]

  .newHlaGenotype(calls = calls, metadata = hlaMeta(x), loci = hlaLoci(x),
                  typing = x[["typing"]], imgt_version = x[["imgt_version"]],
                  gl = x[["gl"]], provenance = x[["provenance"]])
}

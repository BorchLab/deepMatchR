# R/nomenclature.R
#
# Nomenclature verbs: change an allele name's resolution, check whether a name
# is one IMGT still recognises, and map a name onto its P-group or G-group.
#
# All three read the tables built by data-raw/build-nomenclature.R, which come
# from the same IPD-IMGT/HLA wmda directory updateWmdaData() already reads.
# updateWmdaData() refreshes them into a cache; the bundled copies are the
# offline fallback.
#
# What the two group systems can and cannot answer is a fact about the data,
# not a design choice, and it is checked in tests/testthat/test-nomenclature.R
# against the shipped tables:
#
#   * A P-group is protein identity across the antigen recognition site. The
#     two-field name already fixes the protein, so every two-field stem in the
#     shipped table sits in exactly one P-group -- 0 of 8080 are ambiguous.
#     toPGroup() therefore resolves from two fields.
#
#   * A G-group is nucleotide identity across the ARS exons. Synonymous
#     variation splits one protein across several G-groups, so a two-field stem
#     can span up to nine of them (G*01:01 does). A three-field stem never
#     spans more than one -- 0 of 10424 are ambiguous. toGGroup() therefore
#     needs three fields, and reports how many groups a two-field name spans
#     instead of picking one.


#' @noRd
.nomenclatureEnv <- new.env(parent = emptyenv())


#' Load the nomenclature tables
#'
#' @description
#' Prefers the cache [updateWmdaData()] writes, falls back to the bundled
#' snapshots, and memoises whichever it used for the rest of the session.
#'
#' The cache is a separate file from `wmda_cache.rds` on purpose: a cache
#' written by an older version of the package has no nomenclature tables in it,
#' and [.loadWmdaData()] errors when its three tables are missing. Keeping them
#' apart means an old cache keeps working for serology and simply misses here.
#'
#' @return A list of `groups`, `alleles` and `deleted` data.tables.
#' @keywords internal
#' @noRd
.loadNomenclatureData <- function() {
  hit <- .nomenclatureEnv[["tables"]]
  if (!is.null(hit)) {
    return(hit)
  }

  cache_file <- file.path(.getWmdaCacheDir(), "nomenclature_cache.rds")
  out <- NULL
  if (file.exists(cache_file)) {
    out <- tryCatch({
      cached <- readRDS(cache_file)
      if (all(c("groups", "alleles", "deleted") %in% names(cached))) {
        cached
      } else {
        NULL
      }
    }, error = function(e) NULL)
  }

  if (is.null(out)) {
    nms <- c(groups = "deepMatchR_wmda_groups",
             alleles = "deepMatchR_wmda_alleles",
             deleted = "deepMatchR_wmda_deleted")
    got <- lapply(nms, function(n) {
      v <- get0(n, envir = asNamespace("deepMatchR"), ifnotfound = NULL)
      if (is.null(v)) {
        env <- new.env()
        v <- tryCatch({
          utils::data(list = n, package = "deepMatchR", envir = env)
          env[[n]]
        }, error = function(e) NULL)
      }
      v
    })
    if (any(vapply(got, is.null, logical(1)))) {
      stop("Nomenclature data not found. Package data may not be properly ",
           "installed.", call. = FALSE)
    }
    out <- got
  }

  out <- lapply(out, data.table::copy)
  data.table::setkeyv(out$groups, c("locus", "allele", "type"))
  data.table::setkeyv(out$alleles, c("locus", "allele"))
  data.table::setkeyv(out$deleted, c("locus", "allele"))
  .nomenclatureEnv[["tables"]] <- out
  out
}


#' Forget the memoised nomenclature tables
#' @keywords internal
#' @noRd
.resetNomenclatureCache <- function() {
  if (!is.null(.nomenclatureEnv[["tables"]])) {
    rm("tables", envir = .nomenclatureEnv)
  }
  invisible(NULL)
}


#' Split a name into locus and the digits after the asterisk
#'
#' @description
#' Returns `NA` for anything that is not a locus-qualified name, so the callers
#' can treat "did not parse" and "parsed but unknown" as the different answers
#' they are.
#'
#' @param x Character vector of allele names.
#' @return A list of `locus` and `tail` character vectors.
#' @keywords internal
#' @noRd
.splitAlleleName <- function(x) {
  ok <- !is.na(x) & grepl("^[^*]+[*][^*]+$", x)
  locus <- rep(NA_character_, length(x))
  tail <- rep(NA_character_, length(x))
  locus[ok] <- sub("[*].*$", "", x[ok])
  tail[ok] <- sub("^[^*]*[*]", "", x[ok])
  list(locus = locus, tail = tail)
}


#' Is every field of a name a number, optionally with one trailing letter
#'
#' @description
#' `"01:01"` and `"01:01:01:02N"` are well formed; `"01:AB"` is an NMDP code,
#' not a malformed allele, and `"01:0x1"` is neither.
#'
#' @param tail The part of the name after the asterisk.
#' @return `TRUE` where the name is well formed.
#' @keywords internal
#' @noRd
.wellFormedTail <- function(tail) {
  !is.na(tail) &
    grepl("^[0-9]+(:[0-9]+)*[A-Za-z]?$", tail) &
    nchar(gsub("[^:]", "", tail)) <= 3L
}


#' Change the field resolution of allele names
#'
#' @description
#' Truncates allele names to `fields` colon-separated fields. This is the
#' exported form of the truncation every verb does internally for its
#' `at_resolution` argument, for the times you want the names themselves --
#' writing a two-field export out of four-field typing, or collapsing a cohort
#' before tabulating frequencies.
#'
#' Truncation drops the expression suffix along with the fields it belonged to,
#' because the suffix qualifies the full name: `"A*01:01:01:02N"` cut to two
#' fields is `"A*01:01"`, not `"A*01:01N"`. A name already at or below
#' `fields` is returned untouched, suffix included.
#'
#' This only ever removes information. It cannot tell you that `"A*01:01"` and
#' `"A*01:01:01:01"` are the same typing at different depths -- see
#' [validateAllele()] for what a name is, and [toPGroup()] for the equivalence
#' classes that are defined rather than assumed.
#'
#' @param x An `hla_genotype` object or a character vector of allele names.
#' @param fields Integer, 1 to 4. The number of fields to keep.
#' @param ... Passed to methods.
#'
#' @return For a character vector, a character vector of the same length. For
#'   an `hla_genotype`, the object with its calls truncated: `resolution` is
#'   recomputed, `allele_raw` follows so the wide view agrees with the calls,
#'   and calls that never resolved to an allele -- serology, NMDP codes,
#'   ambiguity lists -- are left as they were.
#'
#' @examples
#' hlaResolution(c("A*01:01:01:01", "B*07:02:01", "C*07:01"), fields = 2)
#'
#' # The suffix goes with the fields that carried it.
#' hlaResolution("A*01:01:01:02N", fields = 2)
#'
#' # Already shorter: returned as it came, suffix kept.
#' hlaResolution("A*01:01N", fields = 3)
#'
#' geno <- hlaGeno(data.frame(A_1 = "A*01:01:01:01", A_2 = "A*02:01:01:01"))
#' hlaAlleles(hlaResolution(geno, fields = 1))
#'
#' @seealso [typingResolution()] reports the resolution a name already has;
#'   [validateAllele()], [toPGroup()], [toGGroup()]
#' @export
hlaResolution <- function(x, fields, ...) {
  UseMethod("hlaResolution")
}


#' @rdname hlaResolution
#' @export
hlaResolution.character <- function(x, fields, ...) {
  .assertFields(fields)
  .truncateAllele(x, fields)
}


#' @rdname hlaResolution
#' @export
hlaResolution.hla_genotype <- function(x, fields, ...) {
  .assertFields(fields)
  calls <- data.table::copy(hlaCalls(x))
  cut <- .truncateAllele(calls[["allele"]], fields)
  # allele_raw feeds the wide view, so it has to follow, or $data would still
  # carry the resolution the caller asked to drop and any verb reading the
  # wide view would quietly recover it. Where the call never resolved to an
  # allele -- serology, an NMDP code, an ambiguity list -- cut is NA and the
  # verbatim string is kept, because there is nothing there to truncate.
  raw <- data.table::fifelse(is.na(cut), calls[["allele_raw"]], cut)
  calls[, c("allele", "allele_raw", "resolution") :=
          list(cut, raw, vapply(cut, .alleleResolution, integer(1),
                                USE.NAMES = FALSE))]
  .newHlaGenotype(calls = calls, metadata = hlaMeta(x), loci = hlaLoci(x),
                  typing = x[["typing"]], imgt_version = x[["imgt_version"]],
                  gl = x[["gl"]], provenance = x[["provenance"]])
}


#' @noRd
.assertFields <- function(fields) {
  if (length(fields) != 1L || is.na(fields) ||
        !is.numeric(fields) || fields != as.integer(fields) ||
        fields < 1L || fields > 4L) {
    stop("'fields' must be a single integer between 1 and 4.", call. = FALSE)
  }
  invisible(TRUE)
}


#' Check allele names against IPD-IMGT/HLA nomenclature
#'
#' @description
#' Reports, for each name, whether IMGT still recognises it. Labs keep legacy
#' typings for decades and IMGT renames and withdraws names continually, so a
#' name in an archive is not necessarily a name that exists now -- and when it
#' does not, the replacement is usually recorded.
#'
#' @details
#' `status` is one of:
#' \describe{
#'   \item{`current`}{The exact name is in the current allele list.}
#'   \item{`deleted`}{The name was withdrawn. `replaced_by` and `reason` carry
#'     IMGT's own account of what happened. A withdrawn name with no
#'     replacement was reserved and never assigned to a sequence.}
#'   \item{`low_resolution`}{Well formed, not itself an allele name, but a
#'     field-aligned prefix of at least one current allele -- `"A*01:01"`,
#'     which is how most laboratories report. `n_alleles` counts how many
#'     current alleles it covers.}
#'   \item{`group`}{A P-group or G-group designation, which is a valid thing to
#'     report but is not an allele.}
#'   \item{`code`}{An NMDP multiple-allele code such as `"A*01:AB"`. Whether it
#'     is current cannot be decided from nomenclature files.}
#'   \item{`unknown`}{Well formed, but no current or withdrawn name starts with
#'     it. Either a typo or a locus IMGT does not carry.}
#'   \item{`malformed`}{Not a locus-qualified HLA allele name at all.}
#' }
#'
#' A name reported `current` is current as of the nomenclature tables in use,
#' whose release is on the `imgt_version` attribute of the result. Run
#' [updateWmdaData()] to check against a newer release.
#'
#' @param x Character vector of allele names, or an `hla_genotype` whose
#'   resolved calls will be checked.
#' @param verbose Logical. Message a summary of what was found.
#'
#' @return A `data.frame` with one row per input name, in input order:
#'   `allele`, `locus`, `status`, `replaced_by`, `reason`, `n_alleles`.
#'   `attr(, "imgt_version")` names the release checked against.
#'
#' @examples
#' validateAllele(c("A*01:01:01:01", "A*01:01", "A*01:34N", "A*01:AB", "junk"))
#'
#' @seealso [hlaResolution()], [toPGroup()], [updateWmdaData()]
#' @export
validateAllele <- function(x, verbose = TRUE) {
  if (inherits(x, "hla_genotype")) {
    x <- unique(as.vector(hlaAlleles(x)))
  }
  # hlaAlleles() returns a named vector; data.frame() would turn those names
  # into row names and warn about it.
  x <- unname(if (is.character(x)) x else as.character(x))
  n <- length(x)
  out <- data.frame(
    allele = x,
    locus = rep(NA_character_, n),
    status = rep(NA_character_, n),
    replaced_by = rep(NA_character_, n),
    reason = rep(NA_character_, n),
    n_alleles = rep(NA_integer_, n),
    stringsAsFactors = FALSE
  )
  if (n == 0L) {
    attr(out, "imgt_version") <- NA_character_
    return(out)
  }

  tab <- .loadNomenclatureData()
  version <- attr(tab$alleles, "imgt_version")

  sp <- .splitAlleleName(x)
  out$locus <- sp$locus

  # Work on the distinct names: a cohort repeats the same handful of alleles
  # thousands of times and every branch below is a table scan.
  uniq <- unique(x[!is.na(x)])
  blank <- stats::setNames(rep(NA_character_, length(uniq)), uniq)
  res <- blank
  rep_by <- blank
  why <- blank
  cnt <- stats::setNames(rep(NA_integer_, length(uniq)), uniq)

  for (nm in uniq) {
    s <- .splitAlleleName(nm)
    loc <- s$locus
    tl <- s$tail
    if (is.na(loc)) {
      res[[nm]] <- "malformed"
      next
    }
    p <- .parseAllele(nm)
    if (!is.null(p) && any(grepl("^[A-Za-z]+$", p$fields))) {
      res[[nm]] <- "code"
      next
    }
    if (!.wellFormedTail(tl)) {
      res[[nm]] <- "malformed"
      next
    }
    if (!is.null(p) && !is.na(p$group)) {
      res[[nm]] <- "group"
      next
    }

    del <- tab$deleted[list(loc, tl), nomatch = 0L]
    if (nrow(del) > 0L) {
      res[[nm]] <- "deleted"
      rep_by[[nm]] <- del[["replaced_by"]][1L]
      why[[nm]] <- del[["reason"]][1L]
      next
    }
    if (nrow(tab$alleles[list(loc, tl), nomatch = 0L]) > 0L) {
      res[[nm]] <- "current"
      cnt[[nm]] <- 1L
      next
    }

    # Field-aligned prefix only: "A*01:0" must not pass as a stem of
    # "A*01:01", so the next character has to be the field separator.
    same_locus <- tab$alleles[list(loc), nomatch = 0L]
    covered <- sum(startsWith(same_locus[["allele"]], paste0(tl, ":")))
    if (covered > 0L) {
      res[[nm]] <- "low_resolution"
      cnt[[nm]] <- as.integer(covered)
    } else {
      res[[nm]] <- "unknown"
    }
  }

  idx <- match(x, names(res))
  out$status <- unname(res[idx])
  out$replaced_by <- unname(rep_by[idx])
  out$reason <- unname(why[idx])
  out$n_alleles <- unname(cnt[idx])
  out$status[is.na(x)] <- NA_character_

  attr(out, "imgt_version") <- version

  if (isTRUE(verbose)) {
    tallies <- table(out$status, useNA = "no")
    message("Checked ", n, " name", if (n == 1L) "" else "s",
            " against IPD-IMGT/HLA ", version, ": ",
            paste(names(tallies), unname(tallies), sep = "=", collapse = ", "))
    nd <- sum(out$status == "deleted", na.rm = TRUE)
    if (nd > 0L) {
      message("  ", nd, " withdrawn name", if (nd == 1L) "" else "s",
              "; see the 'replaced_by' column")
    }
  }
  out
}


#' Map allele names onto P-groups or G-groups
#'
#' @description
#' `toPGroup()` returns the P-group an allele belongs to: the set of alleles
#' whose proteins are identical across the antigen recognition site.
#' `toGGroup()` returns the G-group: the set whose nucleotide sequences are
#' identical across the exons encoding that site.
#'
#' @details
#' The two differ in the resolution they need, and the difference is a property
#' of the nomenclature rather than of this implementation.
#'
#' A two-field name already fixes the protein, so it fixes the P-group. In the
#' shipped tables not one of the 8080 two-field stems spans more than one
#' P-group, so `toPGroup()` answers from two fields.
#'
#' A G-group is nucleotide identity, and synonymous substitutions split one
#' protein across several G-groups: the two-field stem `G*01:01` spans nine of
#' them, and 104 stems span more than one. Three fields are enough -- no
#' three-field stem in the shipped tables spans two G-groups. So a name whose
#' G-groups number more than one gets `NA` with the count in `n_candidates`,
#' rather than one group picked from several; a two-field name that happens to
#' cover exactly one G-group is answered, since for that name there is nothing
#' to choose between.
#'
#' An allele in no group is not an error. A P-group or G-group is only named
#' when it has more than one member, so an allele whose protein (or whose ARS
#' nucleotide sequence) is unique to it has no group, and `group` is `NA` with
#' `n_candidates` 0. The WMDA convention of writing such an allele as its own
#' group is not followed here, because inventing `"A*01:32P"` for a group that
#' the nomenclature does not define would make a name no file contains.
#'
#' @param x Character vector of allele names, or an `hla_genotype`.
#' @param verbose Logical. Message a summary.
#'
#' @return A `data.frame` with one row per input name, in input order:
#'   `allele`, `locus`, `group`, `n_candidates`. `attr(, "imgt_version")` names
#'   the release used.
#'
#' @examples
#' # Two fields are enough for a P-group.
#' toPGroup(c("A*01:01", "A*02:01", "B*07:02"), verbose = FALSE)
#'
#' # They are not enough for a G-group: C*07:01 spans several.
#' toGGroup(c("A*01:01:01:01", "C*07:01"), verbose = FALSE)
#'
#' @seealso [hlaResolution()], [validateAllele()]
#' @export
toPGroup <- function(x, verbose = TRUE) {
  .toGroup(x, "P", verbose = verbose)
}


#' @rdname toPGroup
#' @export
toGGroup <- function(x, verbose = TRUE) {
  .toGroup(x, "G", verbose = verbose)
}


#' @noRd
.toGroup <- function(x, type, verbose) {
  if (inherits(x, "hla_genotype")) {
    x <- unique(as.vector(hlaAlleles(x)))
  }
  # hlaAlleles() returns a named vector; data.frame() would turn those names
  # into row names and warn about it.
  x <- unname(if (is.character(x)) x else as.character(x))
  n <- length(x)
  out <- data.frame(
    allele = x,
    locus = rep(NA_character_, n),
    group = rep(NA_character_, n),
    n_candidates = rep(NA_integer_, n),
    stringsAsFactors = FALSE
  )
  if (n == 0L) {
    attr(out, "imgt_version") <- NA_character_
    return(out)
  }

  tab <- .loadNomenclatureData()
  version <- attr(tab$groups, "imgt_version")
  # Pull the columns out as plain vectors. "type" is both this function's
  # argument and a column of the table, and data.table evaluates i inside the
  # table's frame, so `groups[type == type]` compares the column with itself
  # and filters nothing.
  sel <- tab$groups[["type"]] == type
  m_locus <- tab$groups[["locus"]][sel]
  m_allele <- tab$groups[["allele"]][sel]
  m_group <- tab$groups[["group"]][sel]

  out$locus <- .splitAlleleName(x)$locus

  uniq <- unique(x[!is.na(x)])
  grp <- stats::setNames(rep(NA_character_, length(uniq)), uniq)
  cnt <- stats::setNames(rep(NA_integer_, length(uniq)), uniq)

  for (nm in uniq) {
    s <- .splitAlleleName(nm)
    if (is.na(s$locus) || !.wellFormedTail(s$tail)) {
      next
    }
    p <- .parseAllele(nm)
    # A group designation is already the answer, when it is the right kind.
    if (!is.null(p) && identical(p$group, type)) {
      grp[[nm]] <- nm
      cnt[[nm]] <- 1L
      next
    }
    if (!is.null(p) && !is.na(p$group)) {
      next
    }

    here <- m_locus == s$locus
    if (!any(here)) {
      cnt[[nm]] <- 0L
      next
    }
    pool_allele <- m_allele[here]
    pool_group <- m_group[here]
    hit <- pool_allele == s$tail
    if (!any(hit)) {
      # Field-aligned prefix only, so "01:0" is not a stem of "01:01".
      hit <- startsWith(pool_allele, paste0(s$tail, ":"))
    }
    found <- unique(pool_group[hit])
    cnt[[nm]] <- length(found)
    # One candidate is the answer however few fields produced it; more than one
    # is reported as a count, never resolved by picking the first.
    if (length(found) == 1L) {
      grp[[nm]] <- paste0(s$locus, "*", found)
    }
  }

  idx <- match(x, names(grp))
  out$group <- unname(grp[idx])
  out$n_candidates <- unname(cnt[idx])

  attr(out, "imgt_version") <- version

  if (isTRUE(verbose)) {
    assigned <- sum(!is.na(out$group))
    none <- sum(out$n_candidates == 0L, na.rm = TRUE)
    many <- sum(out$n_candidates > 1L, na.rm = TRUE)
    message(type, "-groups from IPD-IMGT/HLA ", version, ": ",
            assigned, " of ", n, " assigned",
            if (none > 0L) paste0(", ", none, " in no group") else "",
            if (many > 0L) paste0(", ", many, " ambiguous") else "")
  }
  out
}

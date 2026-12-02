# ---------------------------------------------------------------------------
# The reverse of toSerology(): a serologic antigen expanded into the set of
# alleles that carry it.
#
# Serologic typing is lower resolution than allele typing, so the reverse
# direction is intrinsically one-to-many and cannot be collapsed into a single
# allele. The expansion therefore lands in the `candidates` column of the
# normalized calls table rather than in `allele`, which stays NA: a serologic
# call has not resolved an allele, and writing one in would claim evidence the
# typing does not carry.
# ---------------------------------------------------------------------------

#' Serologic prefixes and the genes that can carry them
#'
#' @description
#' The inverse of [.getSerologyPrefix()]. `DR` deliberately maps to all four
#' expressed DRB genes rather than to `DRB1` alone, because DR51, DR52 and DR53
#' are the serologic equivalents of DRB5, DRB3 and DRB4. Filtering the WMDA
#' table by antigen number then resolves the gene without a special case:
#' only DRB5 carries 51, only DRB3 carries 52, only DRB4 carries 53, and
#' DRB1 carries everything else.
#'
#' @keywords internal
#' @noRd
.SEROLOGY_ANTIGEN_LOCI <- list(
  A  = "A",
  B  = "B",
  Cw = "C",
  C  = "C",
  DR = c("DRB1", "DRB3", "DRB4", "DRB5"),
  DQ = "DQB1",
  DP = "DPB1"
)

#' WMDA sentinels in the `serology` column that are not antigens
#'
#' @description
#' `0` means the allele has no serologic equivalent and `?` means the
#' assignment is unknown. Both are stored in the same column as the antigen
#' numbers, so both must be filtered out of a reverse lookup or they produce
#' the non-antigens `"A0"` and `"A?"`.
#'
#' @keywords internal
#' @noRd
.SEROLOGY_NO_CALL <- c("0", "?")

#' Expand Serologic Antigens into Candidate Alleles
#'
#' @description
#' Reverses [toSerology()]: given a serologic antigen such as `"A1"` or
#' `"DR15"`, returns the alleles that WMDA assigns to it. This is what turns a
#' legacy serologic archive loaded by [loadHLA()] into something the
#' allele-level verbs can use.
#'
#' @param x A character vector of serologic antigens (`"A1"`, `"Cw7"`,
#'   `"DR15"`, optionally `HLA-` prefixed), or an `hla_genotype` object whose
#'   calls include serologic rows.
#' @param expand How far to widen the candidate set beyond the antigen as
#'   written:
#'   \itemize{
#'     \item `"splits"` (default): a broad antigen also brings in the alleles
#'       assigned to its splits, because a broad-level typing is compatible
#'       with any of them. A split brings in only itself.
#'     \item `"exact"`: only alleles assigned that antigen number.
#'     \item `"broad"`: additionally walk a split up to its broad and include
#'       the alleles assigned only at broad level. The conservative superset,
#'       appropriate when a missed candidate is costlier than an extra one.
#'   }
#' @param return Output format:
#'   \itemize{
#'     \item `"alleles"` (default): a named list, one character vector of
#'       candidate alleles per input antigen.
#'     \item `"data.frame"`: one row per candidate allele.
#'     \item `"genotype"`: only for an `hla_genotype` input; the object back
#'       with the `candidates` column of its serologic rows filled in.
#'   }
#' @param na_action How to handle an antigen with no expansion:
#'   `"NA"` (default) yields an empty candidate vector, `"warn"` does the same
#'   with a warning, `"error"` stops.
#' @param verbose Logical; report how many rows were expanded.
#'
#' @return See `return`. A list for `"alleles"`, a `data.frame` for
#'   `"data.frame"`, an `hla_genotype` for `"genotype"`. An antigen with no
#'   expansion is an empty character vector in the list form, and a single row
#'   of `NA` candidates in the table form, so a requested antigen never simply
#'   vanishes from the output.
#'
#' @details
#' Candidates come from the bundled WMDA `rel_dna_ser` mapping, at two fields,
#' and are therefore a snapshot of one IMGT release: an allele assigned to an
#' antigen after that release will not appear. [updateWmdaData()] refreshes it.
#'
#' Two limits are worth knowing before relying on the result.
#'
#' **DP antigens cannot be reversed.** The WMDA table carries no serologic
#' assignments for DPB1 at all, so `fromSerology("DP4")` has nothing to return.
#' This is a property of the reference data, not of this function.
#'
#' **A broad antigen stays broad.** Where WMDA assigns an allele only at broad
#' level (for example the many B\*15 alleles recorded as B15 rather than B62 or
#' B63), no information exists to narrow it, and `expand = "splits"` widens
#' rather than narrows: it adds the split-assigned alleles to the broad-assigned
#' ones, since a report of B15 is compatible with all of them.
#'
#' For an `hla_genotype` input the expansion is written to `candidates` and
#' `allele` is left `NA`, so nothing downstream mistakes a serologic antigen
#' for a resolved allele. One correction is applied: when every candidate for a
#' row sits at a single gene other than the one the row was filed under, the
#' row's locus is moved there. That is what turns a `DR51` recorded in a DRB1
#' column into a DRB5 call.
#'
#' @seealso [toSerology()] for the forward direction, [loadHLA()] for the
#'   `"serology"` input format.
#'
#' @examples
#' # A1 is a narrow antigen
#' length(fromSerology("A1")[["A1"]])
#'
#' # DR51 is the serologic equivalent of DRB5, not DRB1
#' utils::head(fromSerology("DR51")[["DR51"]], 3)
#'
#' # a broad antigen widens to its splits
#' lengths(fromSerology("A10", expand = "exact"))
#' lengths(fromSerology("A10", expand = "splits"))
#'
#' # one row per candidate
#' utils::head(fromSerology(c("A1", "B7"), return = "data.frame"), 3)
#'
#' @export
fromSerology <- function(x,
                         expand = c("splits", "exact", "broad"),
                         return = c("alleles", "data.frame", "genotype"),
                         na_action = c("NA", "warn", "error"),
                         verbose = TRUE) {

  expand <- match.arg(expand)
  return <- match.arg(return)
  na_action <- match.arg(na_action)

  wmda <- .loadWmdaData()

  if (inherits(x, "hla_genotype")) {
    if (return == "alleles") {
      return <- "genotype"
    }
    return(.fromSerologyGenotype(x, expand, return, na_action, wmda, verbose))
  }

  if (!is.character(x)) {
    stop("'x' must be a character vector of serologic antigens or an ",
         "hla_genotype object.", call. = FALSE)
  }
  if (return == "genotype") {
    stop("return = \"genotype\" requires an hla_genotype input.", call. = FALSE)
  }

  res <- lapply(x, function(a) .expandAntigen(a, expand, na_action, wmda))
  names(res) <- x

  if (return == "alleles") {
    return(lapply(res, function(r) r$alleles))
  }

  rows <- lapply(seq_along(res), function(i) {
    r <- res[[i]]
    if (length(r$alleles) == 0L) {
      return(data.frame(antigen = x[i], locus = NA_character_,
                        allele = NA_character_, serology = NA_character_,
                        via = NA_character_, stringsAsFactors = FALSE))
    }
    data.frame(antigen = x[i], locus = r$loci, allele = r$alleles,
               serology = r$serology, via = r$via, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- .emptySerologyTable()
  }
  rownames(out) <- NULL
  out
}

#' The shape a serology expansion table has when it is empty
#' @keywords internal
#' @noRd
.emptySerologyTable <- function() {
  data.frame(antigen = character(0), locus = character(0),
             allele = character(0), serology = character(0),
             via = character(0), stringsAsFactors = FALSE)
}

#' Expand one antigen string
#'
#' @return A list with `alleles`, `loci`, `serology`, `via`, all the same length.
#' @keywords internal
#' @noRd
.expandAntigen <- function(antigen, expand, na_action, wmda) {
  empty <- list(alleles = character(0), loci = character(0),
                serology = character(0), via = character(0))

  parsed <- .parseSerologyAntigen(antigen)
  if (!parsed$ok) {
    .noExpansion(antigen, na_action, parsed$why)
    return(empty)
  }

  wanted <- .antigenNumberSet(parsed$prefix, parsed$number, expand, wmda)

  genes <- paste0(.SEROLOGY_ANTIGEN_LOCI[[parsed$prefix]], "*")
  db <- wmda$serology
  keep <- db$locus %in% genes &
    db$serology %in% wanted$number &
    !db$serology %in% .SEROLOGY_NO_CALL
  hits <- db[keep]

  if (nrow(hits) == 0L) {
    why <- if (identical(parsed$prefix, "DP")) {
      "the WMDA table carries no serologic assignments for DPB1"
    } else {
      paste0("no allele is assigned to '", antigen, "'")
    }
    .noExpansion(antigen, na_action, why)
    return(empty)
  }

  loci <- sub("\\*$", "", hits$locus)
  ord <- order(loci, hits$allele_2f)
  list(
    alleles  = paste0(loci[ord], "*", hits$allele_2f[ord]),
    loci     = loci[ord],
    serology = hits$serology[ord],
    via      = wanted$via[match(hits$serology[ord], wanted$number)]
  )
}

#' The antigen numbers a request expands to, and how each was reached
#'
#' @keywords internal
#' @noRd
.antigenNumberSet <- function(prefix, number, expand, wmda) {
  out <- list(number = number, via = "direct")
  if (expand == "exact") {
    return(out)
  }

  # The splits table keys on the serologic prefix, which is "Cw" and not "C".
  ser_prefix <- if (identical(prefix, "C")) "Cw" else prefix
  sp <- wmda$splits
  rows <- sp[sp$locus == ser_prefix]
  if (nrow(rows) == 0L) {
    return(out)
  }

  # Accept both separators. updateWmdaData() joins splits with "|", while the
  # table bundled with the package uses "/", so a parser that knows only one
  # of them silently finds nothing.
  split_sets <- strsplit(rows$splits, "[/|]")

  if (number %in% rows$broad) {
    # a broad: its splits are compatible with what was reported
    i <- match(number, rows$broad)
    add <- setdiff(split_sets[[i]], number)
    out$number <- c(out$number, add)
    out$via <- c(out$via, rep("split", length(add)))
    return(out)
  }

  if (expand == "broad") {
    # a split: the broad-level assignments could be this split
    owns <- vapply(split_sets, function(s) number %in% s, logical(1))
    if (any(owns)) {
      add <- setdiff(rows$broad[owns], out$number)
      out$number <- c(out$number, add)
      out$via <- c(out$via, rep("broad", length(add)))
    }
  }
  out
}

#' Parse a serologic antigen string into prefix and number
#'
#' @return A list with `ok = TRUE` plus `prefix` and `number`, or `ok = FALSE`
#'   plus `why`. An attribute on `NULL` cannot carry the reason, so the result
#'   is always a list.
#' @keywords internal
#' @noRd
.parseSerologyAntigen <- function(x) {
  fail <- function(why) list(ok = FALSE, why = why)
  if (length(x) != 1L || is.na(x)) {
    return(fail("antigen is missing"))
  }
  raw <- trimws(x)
  raw <- sub("^HLA[-_]", "", raw, ignore.case = TRUE)
  if (!nzchar(raw)) {
    return(fail("antigen is empty"))
  }
  if (grepl("^Bw[46]$", raw, ignore.case = TRUE)) {
    return(fail(paste0("'", raw, "' is a public epitope shared by many B and ",
                       "A antigens, not an antigen with its own allele set")))
  }
  # Alternation is leftmost-first, so the two-character prefixes must come
  # before "C" or "Cw7" would match as "C" with the number "w7" failing.
  m <- regmatches(raw, regexec("^(Cw|DR|DQ|DP|A|B|C)([0-9]+)$", raw,
                               ignore.case = TRUE))[[1]]
  if (length(m) != 3L) {
    return(fail(paste0("'", raw, "' is not a serologic antigen")))
  }
  prefix <- switch(toupper(m[2]), "CW" = "Cw", toupper(m[2]))
  if (!prefix %in% names(.SEROLOGY_ANTIGEN_LOCI)) {
    return(fail(paste0("no gene is known for the serologic prefix '",
                       prefix, "'")))
  }
  list(ok = TRUE, prefix = prefix, number = m[3])
}

#' Report an antigen that could not be expanded
#' @keywords internal
#' @noRd
.noExpansion <- function(antigen, na_action, why) {
  msg <- paste0("Cannot expand '", antigen, "': ", why, ".")
  if (na_action == "error") {
    stop(msg, call. = FALSE)
  }
  if (na_action == "warn") {
    warning(msg, call. = FALSE)
  }
  invisible(NULL)
}

#' Fill the candidates column of an object's serologic rows
#' @keywords internal
#' @noRd
.fromSerologyGenotype <- function(geno, expand, return, na_action, wmda,
                                  verbose) {
  dt <- data.table::as.data.table(hlaCalls(geno))
  if (!"call_type" %in% colnames(dt) || nrow(dt) == 0L) {
    if (return == "data.frame") {
      return(.emptySerologyTable())
    }
    return(geno)
  }

  idx <- which(dt$call_type == "serology")
  if (length(idx) == 0L) {
    if (verbose) {
      message("No serologic calls to expand.")
    }
    if (return == "data.frame") {
      return(.emptySerologyTable())
    }
    return(geno)
  }

  antigens <- dt$allele_raw[idx]
  # One expansion per distinct antigen, not per row: a cohort typed
  # serologically repeats the same handful of antigens thousands of times.
  uniq <- unique(antigens)
  exp_map <- lapply(uniq, function(a) .expandAntigen(a, expand, na_action, wmda))
  names(exp_map) <- uniq

  if (return == "data.frame") {
    rows <- lapply(uniq, function(a) {
      r <- exp_map[[a]]
      if (length(r$alleles) == 0L) {
        return(NULL)
      }
      data.frame(antigen = a, locus = r$loci, allele = r$alleles,
                 serology = r$serology, via = r$via, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
      out <- .emptySerologyTable()
    }
    rownames(out) <- NULL
    return(out)
  }

  cand <- dt$candidates
  if (!is.list(cand)) {
    cand <- replicate(nrow(dt), character(0), simplify = FALSE)
  }
  moved <- 0L
  filled <- 0L
  for (k in seq_along(idx)) {
    r <- exp_map[[antigens[k]]]
    if (length(r$alleles) == 0L) {
      next
    }
    cand[[idx[k]]] <- r$alleles
    filled <- filled + 1L
    # DR51/52/53 arrive filed under whatever column held them, usually DRB1.
    # When every candidate sits at one other gene, that is where the call
    # belongs, and leaving it misfiled would mismatch it against DRB1.
    genes <- unique(r$loci)
    if (length(genes) == 1L && !identical(genes, dt$locus[idx[k]])) {
      dt$locus[idx[k]] <- genes
      moved <- moved + 1L
    }
  }
  dt$candidates <- cand

  if (moved > 0L) {
    dt <- .renumberCopies(dt)
  }
  if (verbose) {
    message("Expanded ", filled, " of ", length(idx), " serologic call(s)",
            if (moved > 0L) paste0("; moved ", moved, " to the gene its ",
                                   "antigen belongs to") else "", ".")
  }

  .newHlaGenotype(
    calls = dt,
    loci = .orderLoci(unique(c(hlaLoci(geno), dt$locus))),
    metadata = geno$metadata,
    typing = geno$typing,
    imgt_version = geno$imgt_version,
    gl = geno$gl,
    provenance = geno$provenance
  )
}

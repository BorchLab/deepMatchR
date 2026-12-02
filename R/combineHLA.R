# ---------------------------------------------------------------------------
# The combine half of the pipeline: many loaded calls tables -> one object.
#
# Recipients and donors live in the SAME object as separate samples. Pairing is
# an edge list laid over it (see pairHLA()), not a second genotype object, so a
# donor weighed against forty candidate recipients costs forty-one sample rows
# rather than eighty.
# ---------------------------------------------------------------------------

#' Assemble loaded HLA calls into one genotype object
#'
#' @description
#' Combines the calls tables returned by [loadHLA()] into a single
#' `hla_genotype` object holding every sample.
#'
#' @details
#' Inputs are merged, not concatenated blindly. When two inputs share a sample
#' identifier the loci are compared:
#'
#' * If the shared sample's locus / copy keys are disjoint - the usual case when
#'   one file carries class I and another class II - the rows are merged into
#'   one sample, which is what the identifier was asserting.
#' * If they overlap, the same sample has been typed twice and `on_conflict`
#'   decides: `"prefix"` (the default) keeps both by prefixing each identifier
#'   with its input name, `"error"` stops, and `"first"` keeps the earlier input
#'   and drops the conflicting rows.
#'
#' This matters because the alternative - silently merging - fuses two people
#' who happen to be numbered `1` in two different files into one impossible
#' genotype, and nothing downstream can detect it.
#'
#' @param x An `hla_calls_list` from [loadHLA()], a single calls table, or a
#'   list of calls tables.
#' @param ... Further calls tables or lists of them, appended to `x`.
#' @param on_conflict One of `"prefix"`, `"error"` or `"first"`. See Details.
#' @param loci Optional character vector restricting and ordering the locus
#'   panel.
#' @param metadata Optional per-sample covariate data frame. Matched to samples
#'   by a sample identifier column when it has one, otherwise by row order.
#' @param imgt_version Optional IMGT/HLA release string recorded on the object.
#' @param verbose Logical. Message merges and conflict resolutions.
#'
#' @return An `hla_genotype` object.
#'
#' @examples
#' classI <- data.frame(
#'   sample_id = c("P1", "P2"),
#'   A_1 = c("A*01:01", "A*02:01"), A_2 = c("A*03:01", "A*02:01")
#' )
#' classII <- data.frame(
#'   sample_id = c("P1", "P2"),
#'   DRB1_1 = c("DRB1*03:01", "DRB1*15:01"),
#'   DRB1_2 = c("DRB1*04:01", "DRB1*07:01")
#' )
#'
#' geno <- combineHLA(loadHLA(list(I = classI, II = classII), verbose = FALSE),
#'                    verbose = FALSE)
#' hlaSamples(geno)
#' hlaLoci(geno)
#'
#' @seealso [loadHLA()], [hlaCalls()], [hlaSamples()]
#' @export
combineHLA <- function(x, ..., on_conflict = c("prefix", "error", "first"),
                       loci = NULL, metadata = NULL, imgt_version = NULL,
                       verbose = TRUE) {
  on_conflict <- match.arg(on_conflict)

  tables <- .asCallsTableList(x)
  extra <- list(...)
  for (e in extra) {
    tables <- c(tables, .asCallsTableList(e))
  }
  if (length(tables) == 0L) {
    stop("Nothing to combine.", call. = FALSE)
  }
  nms <- names(tables)
  if (is.null(nms)) {
    nms <- paste0("input", seq_along(tables))
  }
  nms[!nzchar(nms) | is.na(nms)] <- paste0("input",
                                           which(!nzchar(nms) | is.na(nms)))
  names(tables) <- nms

  tables <- .resolveSampleConflicts(tables, on_conflict = on_conflict,
                                    verbose = verbose)

  calls <- data.table::rbindlist(tables, use.names = TRUE, fill = TRUE,
                                 idcol = ".input")
  calls[, ".input" := NULL]
  if (nrow(calls) == 0L) {
    stop("The inputs contained no HLA calls.", call. = FALSE)
  }

  if (!is.null(loci)) {
    unknown <- setdiff(loci, unique(calls$locus))
    if (length(unknown) > 0L) {
      warning("Requested loci not present in the data: ",
              paste(unknown, collapse = ", "), ".", call. = FALSE)
    }
    keep <- calls$locus %in% loci
    calls <- calls[keep]
    panel <- loci[loci %in% unique(calls$locus)]
  } else {
    panel <- .orderLoci(unique(calls$locus))
  }
  if (nrow(calls) == 0L) {
    stop("No calls remain after restricting to loci: ",
         paste(loci, collapse = ", "), ".", call. = FALSE)
  }

  # a sample typed twice at one locus by two merged inputs must not silently
  # gain extra copies; renumbering here keeps copy within 1..n per locus
  calls <- .renumberCopies(calls)
  data.table::setorderv(calls, c("sample_id", "locus", "copy"))

  samples <- unique(calls$sample_id)
  meta <- .alignMetadata(metadata, samples)

  .newHlaGenotype(
    calls = calls,
    metadata = meta,
    loci = panel,
    typing = list(
      resolution = sort(unique(stats::na.omit(calls$resolution))),
      method = NA_character_,
      panel = panel
    ),
    imgt_version = imgt_version,
    provenance = list(
      loader = "combineHLA",
      source = nms,
      created = Sys.time(),
      package_version = as.character(utils::packageVersion("deepMatchR"))
    )
  )
}

#' Coerce an argument of combineHLA() into a named list of calls tables
#' @keywords internal
#' @noRd
.asCallsTableList <- function(x) {
  if (inherits(x, "hla_calls_list")) {
    return(unclass(x))
  }
  if (is.data.frame(x)) {
    return(list(input = x))
  }
  if (is.list(x)) {
    if (length(x) == 0L) {
      return(list())
    }
    if (!all(vapply(x, is.data.frame, logical(1)))) {
      stop("Every element of a list passed to combineHLA() must be a calls ",
           "table; use loadHLA() first.", call. = FALSE)
    }
    return(x)
  }
  stop("combineHLA() takes the output of loadHLA(), a calls table, or a list ",
       "of calls tables; got ", class(x)[1], ".", call. = FALSE)
}

#' Resolve sample identifiers shared between inputs
#' @keywords internal
#' @noRd
.resolveSampleConflicts <- function(tables, on_conflict, verbose) {
  if (length(tables) < 2L) {
    return(tables)
  }
  nms <- names(tables)
  seen_keys <- character(0)   # "<sample>|<locus>|<copy>" already claimed
  seen_owner <- character(0)  # which input claimed each key

  for (k in seq_along(tables)) {
    tab <- data.table::as.data.table(tables[[k]])
    if (nrow(tab) == 0L) {
      next
    }
    keys <- paste(tab$sample_id, tab$locus, tab$copy, sep = "|")
    clash <- keys %in% seen_keys
    if (any(clash)) {
      clashing_samples <- unique(tab$sample_id[clash])
      owners <- unique(seen_owner[match(keys[clash], seen_keys)])
      if (on_conflict == "error") {
        stop("Sample(s) ", paste(clashing_samples, collapse = ", "),
             " are typed at the same locus and copy in both '",
             paste(owners, collapse = "', '"), "' and '", nms[k],
             "'. Pass on_conflict = \"prefix\" to keep both, or ",
             "\"first\" to keep the earlier typing.", call. = FALSE)
      }
      if (on_conflict == "first") {
        if (verbose) {
          message("combineHLA: dropped ", sum(clash), " call(s) for sample(s) ",
                  paste(clashing_samples, collapse = ", "), " already typed in '",
                  paste(owners, collapse = "', '"), "'.")
        }
        tab <- tab[!clash]
        keys <- keys[!clash]
      } else {
        if (verbose) {
          message("combineHLA: sample(s) ",
                  paste(clashing_samples, collapse = ", "),
                  " appear in more than one input with conflicting typings; ",
                  "prefixing identifiers with the input name.")
        }
        hit <- tab$sample_id %in% clashing_samples
        tab[, "sample_id" := ifelse(hit, paste0(nms[k], ".", tab$sample_id),
                                    tab$sample_id)]
        keys <- paste(tab$sample_id, tab$locus, tab$copy, sep = "|")
      }
    } else if (verbose && length(seen_keys) > 0L) {
      shared <- intersect(unique(tab$sample_id),
                          unique(sub("\\|.*$", "", seen_keys)))
      if (length(shared) > 0L) {
        message("combineHLA: merged ", length(shared),
                " sample(s) across inputs at disjoint loci.")
      }
    }
    seen_owner <- c(seen_owner, rep(nms[k], length(keys)))
    seen_keys <- c(seen_keys, keys)
    tables[[k]] <- tab
  }
  tables
}

#' Align a metadata frame to the combined sample order
#' @keywords internal
#' @noRd
.alignMetadata <- function(metadata, samples) {
  if (is.null(metadata)) {
    return(NULL)
  }
  if (!is.data.frame(metadata)) {
    stop("'metadata' must be a data frame.", call. = FALSE)
  }
  meta <- as.data.frame(metadata, stringsAsFactors = FALSE)
  cols <- colnames(meta)
  id_col <- cols[tolower(cols) %in% .SAMPLE_ID_COLS]

  if (length(id_col) > 0L) {
    idx <- match(samples, as.character(meta[[id_col[1]]]))
    if (anyNA(idx)) {
      stop("'metadata' has no row for sample(s): ",
           paste(samples[is.na(idx)], collapse = ", "), ".", call. = FALSE)
    }
    out <- meta[idx, setdiff(cols, id_col[1]), drop = FALSE]
  } else {
    if (nrow(meta) != length(samples)) {
      stop("'metadata' has ", nrow(meta), " rows but there are ",
           length(samples), " samples, and no sample identifier column to ",
           "match on. Add one of: ",
           paste(.SAMPLE_ID_COLS, collapse = ", "), ".", call. = FALSE)
    }
    out <- meta
  }
  rownames(out) <- samples
  out
}

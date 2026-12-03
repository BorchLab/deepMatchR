# ---------------------------------------------------------------------------
# The normalized long representation of HLA calls.
#
# A wide `A_1`/`A_2` data frame cannot express several things that real typing
# data contains: a true homozygote is indistinguishable from an unreported
# second allele; DRB3/4/5 gene absence is indistinguishable from "not typed";
# ambiguity strings and NMDP codes have nowhere to live; and resolution is a
# property of each call, not of the table.
#
# The long form carries one row per (sample_id, locus, copy):
#
#   sample_id   character  sample key
#   locus       character  normalized locus, no "HLA-" prefix (e.g. "A", "DRB1")
#   copy        integer    slot within the locus (1, 2, ...), NOT phase
#   allele      character  canonical single call, NA when not resolved to one
#   allele_raw  character  the slot value exactly as it arrived
#   call_type   character  see .CALL_TYPES
#   resolution  integer    number of fields resolved (1-4), NA when not an allele
#   candidates  list       candidate alleles; length 1 when unambiguous
#   locus_src   character  the input column (or other origin) of this row
#
# Known limit, deliberately accepted: a row-per-copy table cannot losslessly
# represent GL String "|" (a disjunction over whole genotypes) or "~" (phase).
# Those are retained verbatim at the object level rather than in this table.
# ---------------------------------------------------------------------------

#' Recognized values of the `call_type` column
#'
#' @description
#' \describe{
#'   \item{`allele`}{a single resolved allele, e.g. `"A*01:01"`}
#'   \item{`serology`}{a serologic antigen, e.g. `"A1"`}
#'   \item{`ambiguity_list`}{a `/`-delimited slot ambiguity, e.g. `"A*01:01/A*01:02"`}
#'   \item{`nmdp_code`}{an NMDP multiple-allele code, e.g. `"A*01:AB"`}
#'   \item{`p_group`}{a P-group designation, e.g. `"A*01:01P"`}
#'   \item{`g_group`}{a G-group designation, e.g. `"A*01:01:01G"`}
#'   \item{`absent`}{typed, and the gene is genuinely not present (DRB3/4/5)}
#'   \item{`untyped`}{on the panel, but no result reported}
#' }
#'
#' @keywords internal
#' @noRd
.CALL_TYPES <- c("allele", "serology", "ambiguity_list", "nmdp_code",
                 "p_group", "g_group", "absent", "untyped")

#' Column order of the normalized calls table
#' @keywords internal
#' @noRd
.CALLS_COLS <- c("sample_id", "locus", "copy", "allele", "allele_raw",
                 "call_type", "resolution", "candidates", "locus_src")

#' Sentinel values meaning "this gene is absent", not "not typed"
#'
#' @description
#' `DRBX*NNNN` is the convention used by `immunogenetr` and several LIS exports
#' for an absent DRB3/4/5 gene. The bare words are accepted case-insensitively.
#'
#' @keywords internal
#' @noRd
.ABSENT_TOKENS <- c("absent", "not present", "none", "neg", "negative")

#' Classify a single raw allele string
#'
#' @param x Length-1 character, possibly `NA`.
#' @return A one-row list with `allele`, `call_type`, `resolution`, `candidates`.
#' @keywords internal
#' @noRd
.classifyCall <- function(x) {
  blank <- list(allele = NA_character_, call_type = "untyped",
                resolution = NA_integer_, candidates = list(character(0)))
  if (length(x) != 1L || is.na(x)) {
    return(blank)
  }
  raw <- trimws(x)
  if (!nzchar(raw)) {
    return(blank)
  }

  # gene absence: DRBX*NNNN and friends
  if (grepl("^DRBX\\*N+$", raw, ignore.case = TRUE) ||
      tolower(raw) %in% .ABSENT_TOKENS) {
    return(list(allele = NA_character_, call_type = "absent",
                resolution = NA_integer_, candidates = list(character(0))))
  }

  # slot-level ambiguity: "A*01:01/A*01:02" or "A*01:01/02"
  if (grepl("/", raw, fixed = TRUE)) {
    cand <- .expandAmbiguityString(raw)
    return(list(allele = NA_character_, call_type = "ambiguity_list",
                resolution = .alleleResolution(cand[1]),
                candidates = list(cand)))
  }

  parsed <- .parseAllele(raw)

  # no "*" at all: treat as serologic
  if (is.null(parsed)) {
    return(list(allele = NA_character_, call_type = "serology",
                resolution = NA_integer_, candidates = list(character(0))))
  }

  # NMDP multiple-allele code: a field that is letters where digits belong
  if (any(grepl("^[A-Za-z]+$", parsed$fields))) {
    return(list(allele = NA_character_, call_type = "nmdp_code",
                resolution = NA_integer_, candidates = list(character(0))))
  }

  call_type <- if (identical(parsed$group, "P")) {
    "p_group"
  } else if (identical(parsed$group, "G")) {
    "g_group"
  } else {
    "allele"
  }

  list(allele = raw, call_type = call_type,
       resolution = parsed$n_fields, candidates = list(raw))
}

#' Number of fields in an allele string
#' @keywords internal
#' @noRd
.alleleResolution <- function(x) {
  if (length(x) != 1L || is.na(x) || !nzchar(x)) {
    return(NA_integer_)
  }
  p <- .parseAllele(x)
  if (is.null(p)) NA_integer_ else as.integer(p$n_fields)
}

#' Expand a slash-delimited ambiguity string into candidate alleles
#'
#' @description
#' Handles both the fully-written form (`"A*01:01/A*01:02"`) and the shorthand
#' where later alternatives omit the locus and leading fields
#' (`"A*01:01/02"` meaning `A*01:01` or `A*01:02`).
#'
#' @param x Length-1 character.
#' @return Character vector of candidate allele strings.
#' @keywords internal
#' @noRd
.expandAmbiguityString <- function(x) {
  parts <- trimws(strsplit(trimws(x), "/", fixed = TRUE)[[1]])
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) {
    return(character(0))
  }
  first <- parts[1]
  p1 <- .parseAllele(first)
  if (is.null(p1)) {
    return(parts)
  }
  out <- character(length(parts))
  out[1] <- first
  for (i in seq_along(parts)[-1]) {
    pi <- parts[i]
    if (grepl("*", pi, fixed = TRUE)) {
      out[i] <- pi
      next
    }
    # shorthand: replace trailing fields of the first allele
    sub_fields <- strsplit(pi, ":", fixed = TRUE)[[1]]
    base <- p1$fields
    if (length(sub_fields) >= length(base)) {
      out[i] <- paste0(p1$locus, "*", paste(sub_fields, collapse = ":"))
    } else {
      keep <- base[seq_len(length(base) - length(sub_fields))]
      out[i] <- paste0(p1$locus, "*",
                       paste(c(keep, sub_fields), collapse = ":"))
    }
  }
  out
}

#' Candidate column names holding a sample identifier
#' @keywords internal
#' @noRd
.SAMPLE_ID_COLS <- c("sample_id", "sample", "subject_id", "subject",
                     "patient_id", "id")

#' Convert a wide genotype data frame to the normalized long form
#'
#' @param df A wide data frame of HLA calls (`A_1`, `A_2`, ...).
#' @param sample_col Name of the column holding sample ids. `NULL` auto-detects
#'   from [.SAMPLE_ID_COLS], falling back to `sample1..n`.
#' @param loci Optional character vector of loci to keep.
#'
#' @return A `data.table` with the columns listed in [.CALLS_COLS].
#' @keywords internal
#' @noRd
.wideToCalls <- function(df, sample_col = NULL, loci = NULL) {
  stopifnot(is.data.frame(df))
  cols <- colnames(df)

  if (is.null(sample_col)) {
    hit <- cols[tolower(cols) %in% .SAMPLE_ID_COLS]
    sample_col <- if (length(hit) > 0L) hit[1] else NULL
  }
  sample_id <- if (!is.null(sample_col) && sample_col %in% cols) {
    as.character(df[[sample_col]])
  } else {
    paste0("sample", seq_len(nrow(df)))
  }
  if (anyDuplicated(sample_id) > 0L) {
    stop("Sample identifiers must be unique; found duplicates in '",
         sample_col %||% "generated ids", "'.", call. = FALSE)
  }

  acols <- .alleleCols(df, loci = loci, value = TRUE)
  if (length(acols) == 0L) {
    return(.emptyCalls())
  }

  # Classify each DISTINCT raw value once, then index back. Classification
  # depends only on the string, so a cohort whose 80,000 slots hold a few
  # thousand distinct alleles pays for the few thousand. Doing it per cell made
  # hlaGeno() on a 10,000-sample frame take seconds.
  raws <- lapply(acols, function(cn) as.character(df[[cn]]))
  universe <- unique(unlist(raws, use.names = FALSE))
  classified <- lapply(universe, .classifyCall)

  pieces <- lapply(seq_along(acols), function(k) {
    cn <- acols[k]
    locus <- .locusOf(cn)
    copy <- as.integer(sub("^.*_([0-9]+)$", "\\1", cn))
    raw <- raws[[k]]
    cls <- classified[match(raw, universe)]
    data.table::data.table(
      sample_id  = sample_id,
      locus      = locus,
      copy       = copy,
      allele     = vapply(cls, function(z) z$allele, character(1)),
      allele_raw = raw,
      call_type  = vapply(cls, function(z) z$call_type, character(1)),
      resolution = vapply(cls, function(z) as.integer(z$resolution), integer(1)),
      candidates = lapply(cls, function(z) z$candidates[[1]]),
      locus_src  = cn
    )
  })
  out <- data.table::rbindlist(pieces, use.names = TRUE)
  # Order samples as they arrived, not as strings. Sorting sample_id
  # alphabetically puts "sample10" before "sample2", so hlaSamples() -- and
  # every matrix built on it -- would come back in an order that is not the
  # input's. Anything taking a vector of per-sample values alongside the
  # object, an outcome for hlaAssociation() among them, would then be
  # silently misaligned.
  out[, ".samp_ord" := match(get("sample_id"), sample_id)]
  data.table::setorderv(out, c(".samp_ord", "locus", "copy"))
  out[, ".samp_ord" := NULL]
  data.table::setcolorder(out, .CALLS_COLS)
  out[]
}

#' An empty calls table with the correct columns and types
#' @keywords internal
#' @noRd
.emptyCalls <- function() {
  data.table::data.table(
    sample_id  = character(0),
    locus      = character(0),
    copy       = integer(0),
    allele     = character(0),
    allele_raw = character(0),
    call_type  = character(0),
    resolution = integer(0),
    candidates = list(),
    locus_src  = character(0)
  )
}

#' Convert the normalized long form back to a wide data frame
#'
#' @param calls A calls `data.table` as produced by [.wideToCalls()].
#' @param loci Optional character vector of loci to keep, in this order.
#' @param sample_id_col If `TRUE`, include a leading `sample_id` column.
#'
#' @return A `data.frame` with one row per sample and `<locus>_<copy>` columns.
#'   `allele_raw` is used, so ambiguity strings and serologic calls survive the
#'   round trip even though they are not single alleles.
#' @keywords internal
#' @noRd
.callsToWide <- function(calls, loci = NULL, sample_id_col = FALSE) {
  if (nrow(calls) == 0L) {
    return(data.frame())
  }
  dt <- data.table::as.data.table(calls)
  if (!is.null(loci)) {
    dt <- dt[dt$locus %in% loci]
  }
  samples <- unique(dt$sample_id)
  locus_order <- if (is.null(loci)) unique(dt$locus) else loci[loci %in% dt$locus]

  out <- list()
  if (sample_id_col) {
    out[["sample_id"]] <- samples
  }
  for (lo in locus_order) {
    sub <- dt[dt$locus == lo]
    for (cp in sort(unique(sub$copy))) {
      v <- sub[sub$copy == cp]
      out[[paste0(lo, "_", cp)]] <- v$allele_raw[match(samples, v$sample_id)]
    }
  }
  as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)
}

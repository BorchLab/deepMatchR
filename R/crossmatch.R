# ---------------------------------------------------------------------------
# The antibody side: virtual crossmatch, cPRA, eplet deconvolution, assay QC.
#
# This is the part of histocompatibility no R package covers, and it is also
# the part where a confident wrong answer does the most damage, so the
# functions here are built around saying what they do not know.
#
# The recurring problem is the panel. A single-antigen bead panel carries on
# the order of a hundred alleles, and a donor can easily be typed for an
# allele that is not one of them. "No antibody detected against this allele"
# and "this allele was never tested" are completely different findings, and
# collapsing them produces a negative virtual crossmatch for a donor nobody
# screened against. Every function here keeps the two apart and counts them
# separately.
#
# The second problem is that class II beads are dimers. A DP bead carries a
# DPA1 chain and a DPB1 chain, so a positive DP bead does not say which chain
# the antibody sees. Both chains are therefore reported as implicated, and the
# documentation says why rather than picking one.
# ---------------------------------------------------------------------------

#' A SAB panel as a long allele-by-bead table
#'
#' @param sab A SAB result data.frame, or a path to one.
#' @param cutoff MFI at or above which a bead counts as positive.
#' @return A data.frame of `bead`, `allele`, `locus`, `mfi` and `positive`.
#' @keywords internal
#' @noRd
.sabPanel <- function(sab, cutoff) {
  raw <- if (is.character(sab)) .loadData(sab) else sab
  .checkSAB(raw)
  p <- .processSAB(raw)
  out <- data.frame(
    bead = p$BeadID,
    allele = p$allele,
    locus = p$loci,
    mfi = p$NormalValue,
    stringsAsFactors = FALSE
  )
  out$positive <- !is.na(out$mfi) & out$mfi >= cutoff
  out
}

#' Virtual crossmatch of a recipient's antibody profile against a donor
#'
#' @description
#' Takes a recipient's single-antigen bead result and a donor's HLA typing and
#' reports, allele by allele, whether the recipient carries antibody against
#' it -- the donor-specific antibody assessment that decides whether an offer
#' can be accepted.
#'
#' @details
#' ## The three statuses, and why there are three
#'
#' * `"unacceptable"` -- a bead carrying this allele is at or above `cutoff`.
#' * `"acceptable"` -- the allele is on the panel and every bead carrying it
#'   is below `cutoff`.
#' * `"not on panel"` -- no bead carries this allele, so nothing was measured.
#'
#' The third status is the point of the function. A panel carries on the order
#' of a hundred alleles and a donor can be typed for one that is not among
#' them; reporting that as acceptable turns an untested allele into a
#' negative result. A donor with no unacceptable alleles but some untested
#' ones is predicted `"indeterminate"`, not `"negative"`.
#'
#' ## Matching donor alleles to beads
#'
#' Bead specificities are named at two fields, so donor alleles are truncated
#' to two fields before matching. A donor typed at one field (`"A*02"`) cannot
#' be matched to a two-field bead and comes back as not on panel.
#'
#' ## Class II beads carry two chains
#'
#' A DP or DQ bead presents an alpha and a beta chain together, so a positive
#' bead does not identify which chain the antibody binds. Both chains on a
#' positive bead are therefore reported as unacceptable. That is the correct
#' conservative reading for an offer decision, but it means a DPA1 call can be
#' flagged on the strength of a DPB1-directed antibody.
#'
#' @param sab The recipient's SAB result: a data.frame with `BeadID`,
#'   `SpecAbbr`, `Specificity` and `NormalValue` columns, or a path to a csv
#'   or Excel file holding one.
#' @param donor Donor typing: an `hla_genotype` object (each sample treated as
#'   a candidate donor) or a character vector of allele names.
#' @param cutoff MFI at or above which a bead counts as positive.
#' @param level `"allele"` (default) for one row per donor allele, or
#'   `"donor"` for one row per donor with the overall prediction.
#' @param loci Restrict to these loci, or `NULL` for all of the donor's.
#' @param verbose Emit a summary message.
#' @param ... Unused.
#'
#' @return With `level = "allele"`, a data.frame of `sample_id`, `locus`,
#'   `donor_allele`, `status`, `mfi`, `n_beads` and `beads`. With
#'   `level = "donor"`, a data.frame of `sample_id`, `n_alleles`,
#'   `n_unacceptable`, `n_not_on_panel`, `max_mfi` and `prediction`, where
#'   `prediction` is `"positive"`, `"negative"` or `"indeterminate"`. The
#'   cutoff used is on the `cutoff` attribute.
#'
#' @seealso [calculateCPRA()] for the population-level counterpart,
#'   [deconvoluteEplets()] to work out which eplets the reactivity pattern
#'   implies.
#'
#' @examples
#' data(deepMatchR_example)
#' sab <- deepMatchR_example[["ClassI_example"]]
#'
#' donor <- hlaGeno(data.frame(
#'   A_1 = "A*01:01", A_2 = "A*24:02",
#'   B_1 = "B*08:01", B_2 = "B*57:01"
#' ))
#' virtualCrossmatch(sab, donor, verbose = FALSE)
#' virtualCrossmatch(sab, donor, level = "donor", verbose = FALSE)
#'
#' # A bare allele vector works too.
#' virtualCrossmatch(sab, c("A*01:01", "B*08:01"), verbose = FALSE)
#'
#' @export
virtualCrossmatch <- function(sab, donor, cutoff = 2000,
                              level = c("allele", "donor"), loci = NULL,
                              verbose = TRUE, ...) {
  level <- match.arg(level)
  if (!is.numeric(cutoff) || length(cutoff) != 1L || is.na(cutoff)) {
    stop("'cutoff' must be a single number.", call. = FALSE)
  }
  panel <- .sabPanel(sab, cutoff)
  panel$key <- .truncateAllele(panel$allele, 2L)

  queries <- .donorAlleles(donor, loci)
  if (nrow(queries) == 0L) {
    out <- if (identical(level, "donor")) .emptyXmDonor() else .emptyXmAllele()
    attr(out, "cutoff") <- cutoff
    return(out)
  }
  queries$key <- .truncateAllele(queries$donor_allele, 2L)

  rows <- lapply(seq_len(nrow(queries)), function(i) {
    hit <- panel[panel$key == queries$key[i], , drop = FALSE]
    if (nrow(hit) == 0L) {
      return(data.frame(status = "not on panel", mfi = NA_real_,
                        n_beads = 0L, beads = NA_character_,
                        stringsAsFactors = FALSE))
    }
    # The strongest bead decides: a donor allele carried by several beads is
    # unacceptable if any of them is positive.
    mfi <- suppressWarnings(max(hit$mfi, na.rm = TRUE))
    if (!is.finite(mfi)) mfi <- NA_real_
    data.frame(
      status = if (any(hit$positive)) "unacceptable" else "acceptable",
      mfi = mfi,
      n_beads = nrow(hit),
      beads = paste(hit$bead, collapse = ","),
      stringsAsFactors = FALSE
    )
  })
  out <- cbind(queries[, c("sample_id", "locus", "donor_allele")],
               do.call(rbind, rows))
  rownames(out) <- NULL

  if (verbose) {
    message(sum(out$status == "unacceptable"), " unacceptable and ",
            sum(out$status == "not on panel"),
            " untested donor allele(s) at an MFI cutoff of ", cutoff, ".")
  }
  if (identical(level, "donor")) {
    out <- .summariseCrossmatch(out)
  }
  attr(out, "cutoff") <- cutoff
  out
}

#' Donor alleles to query, from an object or a bare vector
#' @keywords internal
#' @noRd
.donorAlleles <- function(donor, loci) {
  if (inherits(donor, "hla_pairs")) {
    stop("Pass the donor genotype rather than a pairs object: a virtual ",
         "crossmatch needs the recipient's antibody profile, which the pairs ",
         "object does not carry.", call. = FALSE)
  }
  if (inherits(donor, "hla_genotype")) {
    calls <- as.data.frame(hlaCalls(donor), stringsAsFactors = FALSE)
    usable <- calls$call_type %in% .DOSAGE_CALL_TYPES & !is.na(calls$allele)
    calls <- calls[usable, , drop = FALSE]
    if (!is.null(loci)) {
      calls <- calls[calls$locus %in% loci, , drop = FALSE]
    }
    out <- data.frame(sample_id = calls$sample_id, locus = calls$locus,
                      donor_allele = calls$allele, stringsAsFactors = FALSE)
    return(unique(out))
  }
  donor <- as.character(donor)
  donor <- donor[!is.na(donor) & nzchar(donor)]
  if (length(donor) == 0L) {
    return(data.frame(sample_id = character(0), locus = character(0),
                      donor_allele = character(0),
                      stringsAsFactors = FALSE))
  }
  out <- data.frame(sample_id = NA_character_, locus = .alleleLocus(donor),
                    donor_allele = donor, stringsAsFactors = FALSE)
  if (!is.null(loci)) {
    out <- out[out$locus %in% loci, , drop = FALSE]
  }
  unique(out)
}

#' Collapse a per-allele crossmatch to one row per donor
#' @keywords internal
#' @noRd
.summariseCrossmatch <- function(out) {
  key <- ifelse(is.na(out$sample_id), "\r", out$sample_id)
  split_rows <- split(seq_len(nrow(out)), key)
  res <- do.call(rbind, lapply(names(split_rows), function(k) {
    i <- split_rows[[k]]
    n_un <- sum(out$status[i] == "unacceptable")
    n_np <- sum(out$status[i] == "not on panel")
    mx <- suppressWarnings(max(out$mfi[i], na.rm = TRUE))
    data.frame(
      sample_id = if (identical(k, "\r")) NA_character_ else k,
      n_alleles = length(i),
      n_unacceptable = n_un,
      n_not_on_panel = n_np,
      max_mfi = if (is.finite(mx)) mx else NA_real_,
      # An untested allele cannot make a crossmatch negative. Only a donor
      # whose every allele was measured and came back below cutoff is
      # predicted negative.
      prediction = if (n_un > 0L) "positive" else
        if (n_np > 0L) "indeterminate" else "negative",
      stringsAsFactors = FALSE
    )
  }))
  rownames(res) <- NULL
  res
}

#' @keywords internal
#' @noRd
.emptyXmAllele <- function() {
  data.frame(sample_id = character(0), locus = character(0),
             donor_allele = character(0), status = character(0),
             mfi = numeric(0), n_beads = integer(0), beads = character(0),
             stringsAsFactors = FALSE)
}

#' @keywords internal
#' @noRd
.emptyXmDonor <- function() {
  data.frame(sample_id = character(0), n_alleles = integer(0),
             n_unacceptable = integer(0), n_not_on_panel = integer(0),
             max_mfi = numeric(0), prediction = character(0),
             stringsAsFactors = FALSE)
}

#' Calculated panel-reactive antibody
#'
#' @description
#' The proportion of donors a recipient would be incompatible with, given a
#' list of unacceptable antigens and a reference allele-frequency table.
#'
#' @details
#' ## The formula, and what it assumes
#'
#' At each locus, `f` is the summed frequency of the unacceptable alleles, so
#' the chance a random donor carries none of them at that locus is
#' `(1 - f)^2` under Hardy-Weinberg. Multiplying across loci and subtracting
#' from one gives the cPRA.
#'
#' That multiplication assumes the loci are independent, and HLA loci are not:
#' A, B and C are in strong linkage disequilibrium, as are DRB1 and DQB1. The
#' OPTN calculator uses haplotype frequencies from its reference population
#' instead, and will generally report a different number -- usually higher,
#' because unacceptable antigens at linked loci travel together. Use this for
#' a cPRA against *your own* donor pool, which is what the frequency argument
#' is for and what the OPTN figure cannot give you; use the official
#' calculator for an allocation figure.
#'
#' ## Unacceptable antigens the frequency table does not know
#'
#' An unacceptable allele absent from `frequencies` contributes nothing, which
#' understates the cPRA. Those are counted and reported rather than dropped
#' quietly, and listed in the `unmatched` attribute.
#'
#' @param unacceptable Character vector of unacceptable allele names, or a
#'   `virtualCrossmatch()` result, from which the unacceptable rows are taken.
#' @param frequencies A data.frame of `locus`, `allele` and `frequency`,
#'   such as [alleleFrequency()] returns. Frequencies are used as given.
#' @param loci Restrict the calculation to these loci, or `NULL` to use every
#'   locus in `frequencies`.
#' @param at_resolution Truncate both the unacceptable antigens and the
#'   frequency table to this many fields before matching.
#' @param verbose Emit a message about unmatched antigens.
#'
#' @return A single number between 0 and 1, with a per-locus breakdown on the
#'   `by_locus` attribute and any unmatched antigens on `unmatched`.
#'
#' @seealso [alleleFrequency()] to build the frequency table from a cohort,
#'   [virtualCrossmatch()] for the single-donor counterpart.
#'
#' @examples
#' freq <- data.frame(
#'   locus = c("A", "A", "A", "B", "B"),
#'   allele = c("A*01:01", "A*02:01", "A*03:01", "B*07:02", "B*08:01"),
#'   frequency = c(0.2, 0.3, 0.5, 0.6, 0.4)
#' )
#' cpra <- calculateCPRA(c("A*01:01", "B*08:01"), freq, verbose = FALSE)
#' cpra
#' attr(cpra, "by_locus")
#'
#' @export
calculateCPRA <- function(unacceptable, frequencies, loci = NULL,
                          at_resolution = NULL, verbose = TRUE) {
  if (is.data.frame(unacceptable)) {
    if (!all(c("donor_allele", "status") %in% colnames(unacceptable))) {
      stop("A data.frame 'unacceptable' must be a virtualCrossmatch() ",
           "result, with 'donor_allele' and 'status' columns.", call. = FALSE)
    }
    unacceptable <- unique(
      unacceptable$donor_allele[unacceptable$status == "unacceptable"]
    )
  }
  unacceptable <- unique(as.character(unacceptable))
  unacceptable <- unacceptable[!is.na(unacceptable) & nzchar(unacceptable)]

  if (!is.data.frame(frequencies) ||
      !all(c("locus", "allele", "frequency") %in% colnames(frequencies))) {
    stop("'frequencies' must be a data.frame with 'locus', 'allele' and ",
         "'frequency' columns, as alleleFrequency() returns.", call. = FALSE)
  }
  freq <- as.data.frame(frequencies, stringsAsFactors = FALSE)
  freq$allele <- .truncateAllele(freq$allele, at_resolution)
  unacc <- .truncateAllele(unacceptable, at_resolution)
  if (!is.null(loci)) {
    freq <- freq[freq$locus %in% loci, , drop = FALSE]
  }

  matched <- unacc %in% freq$allele
  unmatched <- unacceptable[!matched]

  loci_use <- unique(freq$locus)
  by_locus <- do.call(rbind, lapply(loci_use, function(L) {
    sub <- freq[freq$locus == L, , drop = FALSE]
    hit <- sub$allele %in% unacc
    f <- sum(sub$frequency[hit])
    data.frame(locus = L, n_unacceptable = sum(hit),
               freq_unacceptable = f,
               p_compatible = (1 - f)^2, stringsAsFactors = FALSE)
  }))
  cpra <- if (is.null(by_locus) || nrow(by_locus) == 0L) 0 else
    1 - prod(by_locus$p_compatible)
  cpra <- max(0, min(1, cpra))

  if (verbose && length(unmatched) > 0L) {
    message(length(unmatched), " unacceptable antigen(s) are not in the ",
            "frequency table and contribute nothing, so the cPRA is a lower ",
            "bound: ", paste(utils::head(unmatched, 5L), collapse = ", "),
            if (length(unmatched) > 5L) ", ..." else "")
  }
  rownames(by_locus) <- NULL
  attr(cpra, "by_locus") <- by_locus
  attr(cpra, "unmatched") <- unmatched
  cpra
}

#' Which eplets explain a reactivity pattern
#'
#' @description
#' Reverse inference on a single-antigen bead result: for every eplet carried
#' by panel alleles, how well its presence separates the positive beads from
#' the negative ones. This is the HLAMatchmaker question asked backwards --
#' not "which eplets does this allele carry" but "which eplets would account
#' for what this serum actually did".
#'
#' @details
#' Each eplet gets a two-by-two table of beads: positive or negative, carrying
#' the eplet or not. `sensitivity` is the share of positive beads the eplet
#' covers and `specificity` the share of negative beads it correctly leaves
#' out, and the p-value is the one-sided Fisher exact test on that table,
#' computed from the hypergeometric distribution.
#'
#' An eplet that explains a serum completely sits at sensitivity 1 and
#' specificity 1. In practice the top of the table is a set of eplets that
#' co-occur on the same alleles and cannot be separated by this panel -- which
#' is information, not a failure: it says what the assay can and cannot
#' resolve. Nothing here establishes which eplet the antibody actually binds.
#'
#' Beads with no MFI are dropped. The registry is restricted to alleles that
#' are on the panel, so an eplet present only on alleles the panel does not
#' carry does not appear.
#'
#' @param sab A SAB result data.frame, or a path to one.
#' @param cutoff MFI at or above which a bead counts as positive.
#' @param evidence_level Registry evidence levels to keep, or `NULL` for all
#'   of them. The default `c("A1", "A2")` keeps the antibody-verified eplets.
#' @param min_alleles Drop eplets carried by fewer than this many panel
#'   alleles; with one or two alleles the table cannot distinguish the eplet
#'   from the allele.
#' @param top Return at most this many eplets, or `NULL` for all of them.
#' @param correction Multiple-testing adjustment, any [stats::p.adjust()]
#'   method, or `"none"`.
#' @param verbose Emit a summary message.
#'
#' @return A data.frame of `eplet`, `exposition`, `n_alleles`, `n_pos_with`,
#'   `n_pos_total`, `n_neg_with`, `n_neg_total`, `sensitivity`,
#'   `specificity`, `odds_ratio`, `p_value` and `p_adj`, ordered by p-value.
#'
#' @seealso [epletAUC()] for the cut-off sweep over the same data,
#'   [quantifyEpletMismatch()] for the forward direction.
#'
#' @examples
#' data(deepMatchR_example)
#' res <- deconvoluteEplets(deepMatchR_example[["ClassI_example"]],
#'                          cutoff = 2000, top = 5, verbose = FALSE)
#' res
#'
#' @export
deconvoluteEplets <- function(sab, cutoff = 2000,
                              evidence_level = c("A1", "A2"),
                              min_alleles = 3L, top = 20L,
                              correction = "BH", verbose = TRUE) {
  panel <- .sabPanel(sab, cutoff)
  panel <- panel[!is.na(panel$mfi), , drop = FALSE]
  if (nrow(panel) == 0L) {
    return(.emptyDeconvolution())
  }
  # One row per bead: a bead is the observation, and a class II bead carrying
  # two chains must not be counted twice.
  beads <- unique(panel[, c("bead", "positive")])
  n_pos <- sum(beads$positive)
  n_neg <- sum(!beads$positive)
  if (n_pos == 0L || n_neg == 0L) {
    if (verbose) {
      message("Every bead is on the same side of the cutoff (", n_pos,
              " positive, ", n_neg, " negative), so nothing can be ",
              "separated. Try a different cutoff.")
    }
    return(.emptyDeconvolution())
  }

  # The registry arrives with its two-field key already computed and cached.
  registry <- .loadEpletRegistry()
  panel$key <- .truncateAllele(panel$allele, 2L)
  registry <- registry[registry$key %in% panel$key, , drop = FALSE]
  if (!is.null(evidence_level)) {
    registry <- registry[!is.na(registry$evidence) &
                           registry$evidence %in% evidence_level, ,
                         drop = FALSE]
  }
  if (nrow(registry) == 0L) {
    if (verbose) {
      message("No registry eplets remain after filtering to panel alleles",
              if (!is.null(evidence_level)) " and the requested evidence ",
              "level(s)", ".")
    }
    return(.emptyDeconvolution())
  }

  # Map each eplet to the beads carrying it, via the panel alleles.
  link <- merge(registry[, c("eplet", "exposition", "key")],
                panel[, c("key", "bead")], by = "key")
  link <- unique(link[, c("eplet", "exposition", "bead")])
  pos_bead <- stats::setNames(beads$positive, as.character(beads$bead))
  link$positive <- unname(pos_bead[as.character(link$bead)])

  by_eplet <- split(seq_len(nrow(link)), link$eplet)
  rows <- lapply(names(by_eplet), function(e) {
    i <- by_eplet[[e]]
    n_with <- length(i)
    pw <- sum(link$positive[i])
    nw <- n_with - pw
    if (n_with < min_alleles) {
      return(NULL)
    }
    # One-sided Fisher: the chance of seeing at least this many positive beads
    # among the beads carrying the eplet, drawing without replacement.
    p <- stats::phyper(pw - 1L, n_pos, n_neg, n_with, lower.tail = FALSE)
    or <- (pw / max(nw, .Machine$double.eps)) /
      (max(n_pos - pw, .Machine$double.eps) /
         max(n_neg - nw, .Machine$double.eps))
    data.frame(
      eplet = e,
      exposition = link$exposition[i[1L]],
      n_alleles = n_with,
      n_pos_with = pw, n_pos_total = n_pos,
      n_neg_with = nw, n_neg_total = n_neg,
      sensitivity = pw / n_pos,
      specificity = (n_neg - nw) / n_neg,
      odds_ratio = or,
      p_value = p,
      stringsAsFactors = FALSE
    )
  })
  rows <- rows[!vapply(rows, is.null, logical(1))]
  if (length(rows) == 0L) {
    return(.emptyDeconvolution())
  }
  out <- do.call(rbind, rows)
  out$p_adj <- if (identical(correction, "none")) out$p_value else
    stats::p.adjust(out$p_value, method = correction)
  out <- out[order(out$p_value, -out$sensitivity, out$eplet), , drop = FALSE]
  if (!is.null(top) && nrow(out) > top) {
    out <- out[seq_len(top), , drop = FALSE]
  }
  rownames(out) <- NULL
  if (verbose) {
    message("Scored ", length(rows), " eplet(s) against ", n_pos,
            " positive and ", n_neg, " negative bead(s).")
  }
  out
}

#' @keywords internal
#' @noRd
.emptyDeconvolution <- function() {
  data.frame(eplet = character(0), exposition = character(0),
             n_alleles = integer(0), n_pos_with = integer(0),
             n_pos_total = integer(0), n_neg_with = integer(0),
             n_neg_total = integer(0), sensitivity = numeric(0),
             specificity = numeric(0), odds_ratio = numeric(0),
             p_value = numeric(0), p_adj = numeric(0),
             stringsAsFactors = FALSE)
}

#' Quality control for a single-antigen bead run
#'
#' @description
#' Per-bead flags and a run-level summary for a SAB result: beads with too few
#' events to trust, beads at the top of the assay's range, and -- when an
#' EDTA-treated or diluted repeat of the same serum is supplied -- beads whose
#' signal rises on treatment, which is the signature of prozone.
#'
#' @details
#' ## What prozone needs
#'
#' Prozone -- complement interference suppressing the signal of a
#' high-titre antibody -- cannot be detected from a single run, because the
#' suppressed bead simply looks negative. It is identified by comparing the
#' untreated run with an EDTA-treated or diluted repeat of the same serum: a
#' bead whose MFI *rises* on treatment was suppressed. Pass that second run as
#' `treated` and the `prozone` flag becomes available; without it the flag is
#' `NA` and the function says so, rather than guessing from one run.
#'
#' ## Low bead counts
#'
#' `CountValue` is the number of beads of that region the instrument actually
#' read. Below roughly 30 the MFI is an average over too few events to be
#' stable, so those beads are flagged -- an MFI from 8 beads should not be
#' compared to a cutoff as though it were from 80. The column is optional in
#' a SAB export; when it is absent the flag is `NA`.
#'
#' @param sab A SAB result data.frame, or a path to one.
#' @param treated Optionally, the same serum run after EDTA treatment or
#'   dilution, in the same format. Enables the prozone flag.
#' @param cutoff MFI at or above which a bead counts as positive.
#' @param min_count Minimum `CountValue` for a bead to be considered reliable.
#' @param saturation MFI at or above which a bead is treated as at the top of
#'   the assay's range.
#' @param prozone_ratio How many times higher the treated MFI must be before a
#'   bead is flagged as prozone.
#' @param verbose Emit the run-level summary as a message.
#'
#' @return A data.frame with one row per bead: `bead`, `specificity`, `mfi`,
#'   `raw`, `count`, `positive`, `low_count`, `saturated`, `mfi_treated` and
#'   `prozone`. The run-level summary is on the `summary` attribute.
#'
#' @seealso [plotAntibodies()] to look at the same data,
#'   [deconvoluteEplets()] for the specificity question.
#'
#' @examples
#' data(deepMatchR_example)
#' qc <- sabQC(deepMatchR_example[["ClassI_example"]], verbose = FALSE)
#' head(qc)
#' attr(qc, "summary")
#'
#' @export
sabQC <- function(sab, treated = NULL, cutoff = 2000, min_count = 30L,
                  saturation = 20000, prozone_ratio = 2, verbose = TRUE) {
  raw <- if (is.character(sab)) .loadData(sab) else sab
  .checkSAB(raw)
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)

  out <- data.frame(
    bead = raw$BeadID,
    specificity = raw$Specificity,
    mfi = suppressWarnings(as.numeric(raw$NormalValue)),
    raw = if ("RawData" %in% colnames(raw))
      suppressWarnings(as.numeric(raw$RawData)) else NA_real_,
    count = if ("CountValue" %in% colnames(raw))
      suppressWarnings(as.integer(raw$CountValue)) else NA_integer_,
    stringsAsFactors = FALSE
  )
  out$positive <- !is.na(out$mfi) & out$mfi >= cutoff
  out$low_count <- if (all(is.na(out$count))) NA else out$count < min_count
  out$saturated <- !is.na(out$mfi) & out$mfi >= saturation

  out$mfi_treated <- NA_real_
  out$prozone <- NA
  if (!is.null(treated)) {
    tr <- if (is.character(treated)) .loadData(treated) else treated
    .checkSAB(tr)
    tr <- as.data.frame(tr, stringsAsFactors = FALSE)
    # Match on specificity rather than bead id: the two runs are the same
    # panel but a bead id is a position on the plate, not an identity.
    idx <- match(out$specificity, tr$Specificity)
    out$mfi_treated <- suppressWarnings(as.numeric(tr$NormalValue))[idx]
    out$prozone <- !is.na(out$mfi) & !is.na(out$mfi_treated) &
      out$mfi_treated >= pmax(out$mfi, 1) * prozone_ratio &
      out$mfi_treated >= cutoff
  }

  summ <- data.frame(
    n_beads = nrow(out),
    n_positive = sum(out$positive),
    n_low_count = if (all(is.na(out$low_count))) NA_integer_ else
      sum(out$low_count, na.rm = TRUE),
    n_saturated = sum(out$saturated),
    n_prozone = if (is.null(treated)) NA_integer_ else
      sum(out$prozone, na.rm = TRUE),
    median_mfi = stats::median(out$mfi, na.rm = TRUE),
    max_mfi = suppressWarnings(max(out$mfi, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )
  if (!is.finite(summ$max_mfi)) summ$max_mfi <- NA_real_

  if (verbose) {
    message(summ$n_beads, " bead(s): ", summ$n_positive, " positive at ",
            cutoff, ", ",
            if (is.na(summ$n_low_count)) "bead counts not reported" else
              paste0(summ$n_low_count, " below ", min_count, " events"),
            ", ", summ$n_saturated, " at or above ", saturation, ". ",
            if (is.null(treated))
              "No treated run supplied, so prozone was not assessed." else
                paste0(summ$n_prozone, " bead(s) look like prozone."))
  }
  rownames(out) <- NULL
  attr(out, "summary") <- summ
  out
}

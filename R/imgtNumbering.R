# ---------------------------------------------------------------------------
# IMGT residue numbering, derived locally.
#
# Position-level analysis needs every allele of a locus expressed in ONE
# coordinate system, and that coordinate system has to be the one the rest of
# the field uses -- mature-protein numbering, where residue 1 is the first
# residue after the signal peptide. The eplet registry bundled with this
# package is already indexed that way (eplet "82LR" is positions 82-83), so a
# coordinate system that disagrees with it is not a different convention, it is
# wrong.
#
# IMGT publishes aligned sequences in its own alignment files, but
# immReferent::getIMGT() serves the unaligned PROT set. Rather than give
# deepMatchR a second IMGT downloader and a second cache that can disagree with
# immReferent's about the release, numbering is derived here: each allele is
# aligned to its locus's IMGT reference allele, and positions are read off the
# reference.
#
# Why that lands on IMGT-canonical numbers rather than merely self-consistent
# ones: IMGT numbers each locus relative to that locus's reference allele, so
# anchoring on the same sequence reproduces the same coordinates for every
# position the reference has. The failure mode is an insertion relative to the
# reference, which IMGT numbers with a letter suffix (104A, 104B) and this code
# cannot name -- those residues are dropped. No such insertion occurs in the
# antigen-binding domain of any classical locus, which is where eplets,
# pockets, and essentially all published position-level findings live.
#
# The whole thing is checked, not asserted: .validateNumbering() reads
# deepMatchR_eplets, whose eplet names encode position and residue, and
# confirms that the derived residue at each position is the residue the
# registry names. test-imgtNumbering.R runs that check.
# ---------------------------------------------------------------------------

#' Per-locus IMGT reference alleles and mature-protein offsets
#'
#' @description
#' One row per locus:
#'
#' * `allele` -- the IMGT reference allele whose sequence defines the
#'   coordinate system for that locus.
#' * `offset` -- the length of that allele's signal peptide, so mature
#'   position `p` is index `p + offset` of the full translated sequence.
#' * `motif` -- the first eight residues of the mature protein. Checked on
#'   every load, so a change to the reference sequence in a future IMGT
#'   release fails loudly instead of shifting every position silently.
#' * `abd` -- the antigen-binding domain, as mature positions: the alpha1 and
#'   alpha2 domains for class I (1-182), the beta1 domain for a class II beta
#'   chain (1-94), the alpha1 domain for a class II alpha chain (1-84).
#'
#' @keywords internal
#' @noRd
.IMGT_REF <- list(
  A    = list(allele = "A*01:01:01:01",    offset = 24L, motif = "GSHSMRYF",
              abd = c(1L, 182L)),
  B    = list(allele = "B*07:02:01:01",    offset = 24L, motif = "GSHSMRYF",
              abd = c(1L, 182L)),
  C    = list(allele = "C*01:02:01:01",    offset = 24L, motif = "CSHSMKYF",
              abd = c(1L, 182L)),
  DRA  = list(allele = "DRA*01:01:01:01",  offset = 25L, motif = "IKEEHVII",
              abd = c(1L, 84L)),
  DRB1 = list(allele = "DRB1*01:01:01:01", offset = 29L, motif = "GDTRPRFL",
              abd = c(1L, 94L)),
  DRB3 = list(allele = "DRB3*01:01:02:01", offset = 29L, motif = "GDTRPRFL",
              abd = c(1L, 94L)),
  DRB4 = list(allele = "DRB4*01:01:01:01", offset = 29L, motif = "GDTQPRFL",
              abd = c(1L, 94L)),
  DRB5 = list(allele = "DRB5*01:01:01:01", offset = 29L, motif = "GDTRPRFL",
              abd = c(1L, 94L)),
  DQA1 = list(allele = "DQA1*01:01:01:01", offset = 23L, motif = "EDIVADHV",
              abd = c(1L, 84L)),
  DQB1 = list(allele = "DQB1*05:01:01:01", offset = 32L, motif = "RDSPEDFV",
              abd = c(1L, 94L)),
  DPA1 = list(allele = "DPA1*01:03:01:01", offset = 31L, motif = "IKADHVST",
              abd = c(1L, 84L)),
  DPB1 = list(allele = "DPB1*01:01:01:01", offset = 29L, motif = "RATPENYV",
              abd = c(1L, 94L))
)

#' Loci that can be numbered
#'
#' @keywords internal
#' @noRd
.numberableLoci <- function() names(.IMGT_REF)

#' Session cache for reference sequences and allele projections
#'
#' Held in the namespace so it survives between calls, and emptied by
#' [clearSequenceCache()] along with the other sequence caches.
#'
#' @keywords internal
#' @noRd
.imgtNumEnv <- new.env(parent = emptyenv())

#' The reference sequence and offset for one locus
#'
#' @param locus Locus name, e.g. `"DRB1"`.
#' @param use_cache Logical; `FALSE` refetches and stores nothing.
#' @return A list with `allele`, `seq`, `offset`, `n_mature` and `abd`.
#' @keywords internal
#' @noRd
.imgtReference <- function(locus, use_cache = TRUE) {
  spec <- .IMGT_REF[[locus]]
  if (is.null(spec)) {
    stop("No IMGT reference allele is defined for locus '", locus,
         "'. Residue numbering is available for: ",
         paste(.numberableLoci(), collapse = ", "), ".", call. = FALSE)
  }

  key <- paste0("ref|", locus)
  if (use_cache) {
    hit <- .imgtNumEnv[[key]]
    if (!is.null(hit)) {
      return(hit)
    }
  }

  seqs <- .getIMGTSequences("PROT", use_cache = use_cache)
  idx <- .matchAlleleIndex(spec$allele, names(seqs))
  if (is.na(idx)) {
    stop("The IMGT reference allele for locus '", locus, "' (",
         spec$allele, ") is not in the installed IMGT/HLA protein set. ",
         "Refresh immReferent's IMGT cache, or report this as a bug if the ",
         "allele has been renamed.", call. = FALSE)
  }
  ref_seq <- as.character(seqs[[idx]])

  # The offset is the one hand-held number in this file, so it is checked
  # rather than trusted: if IMGT ever changes the reference sequence in a way
  # that moves the mature start, every derived position would shift by the
  # same amount and nothing downstream would notice.
  got <- substr(ref_seq, spec$offset + 1L, spec$offset + nchar(spec$motif))
  if (!identical(got, spec$motif)) {
    stop("The mature protein of ", spec$allele, " starts with '", got,
         "', not the expected '", spec$motif,
         "'. The recorded signal-peptide length for locus '", locus,
         "' is stale, so residue numbering would be wrong. ",
         "Please report this.", call. = FALSE)
  }

  out <- list(
    allele   = spec$allele,
    seq      = ref_seq,
    offset   = spec$offset,
    n_mature = nchar(ref_seq) - spec$offset,
    abd      = spec$abd
  )
  if (use_cache) {
    assign(key, out, envir = .imgtNumEnv)
  }
  out
}

#' Project one sequence onto reference coordinates
#'
#' @description
#' Aligns `query` to `ref` and returns, for every index of `ref`, the residue
#' `query` carries there.
#'
#' The alignment is `"global-local"` -- the whole query is placed, into a
#' substring of the reference. That is what makes partial sequences work, and
#' they are the common case rather than the exception: well over a quarter of
#' the IMGT protein entries for the classical loci are translations of exon 2
#' alone or exons 2-3 alone. Those entries begin at mature residue 2, because
#' the first codon of the mature class I protein straddles the exon 1/2
#' boundary, so an offset applied to the start of the string would be wrong by
#' one. Letting the aligner find the start gets it right from the data.
#'
#' @param query,ref Amino acid sequences as single strings.
#' @param min_identity Numeric; if the aligned region matches the reference
#'   below this fraction the projection is rejected and all-`NA` returned,
#'   rather than reporting residues from an alignment that did not find the
#'   right frame.
#'
#' @return A character vector as long as `ref`. `NA` where the query does not
#'   cover the reference, `"-"` where the query has a deletion relative to it.
#'   Residues the query inserts relative to the reference are dropped, since
#'   IMGT names those with letter suffixes this coordinate system has no room
#'   for.
#'
#' @keywords internal
#' @noRd
.projectToReference <- function(query, ref, min_identity = 0.5) {
  n_ref <- nchar(ref)
  out <- rep(NA_character_, n_ref)
  if (!nzchar(query)) {
    return(out)
  }
  if (!requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Biostrings is required to derive IMGT residue numbering. ",
         "Install it with BiocManager::install('Biostrings').", call. = FALSE)
  }

  # Strip anything the alignment cannot score. IMGT uses "X" for an unknown
  # residue and "*" for a stop in some translated entries; "X" is scoreable
  # against BLOSUM62 but "*" is not reliably.
  query <- gsub("[^A-WYZ]", "", toupper(query))
  if (!nzchar(query)) {
    return(out)
  }

  mat <- .blosum62()
  aln <- pwalign::pairwiseAlignment(
    pattern = Biostrings::AAString(query),
    subject = Biostrings::AAString(ref),
    type = "global-local",
    substitutionMatrix = mat,
    gapOpening = 10,
    gapExtension = 4
  )

  qv <- strsplit(as.character(pwalign::pattern(aln)), "", fixed = TRUE)[[1]]
  sv <- strsplit(as.character(pwalign::subject(aln)), "", fixed = TRUE)[[1]]

  # Reference columns only. Dropping the insertion columns is what collapses
  # the alignment back onto reference coordinates.
  keep <- sv != "-"
  covered <- qv[keep]
  start_idx <- pwalign::start(pwalign::subject(aln))
  span <- seq(start_idx, length.out = length(covered))
  if (max(span) > n_ref) {
    return(out)
  }

  ident <- mean(covered == sv[keep])
  if (!is.finite(ident) || ident < min_identity) {
    return(out)
  }

  out[span] <- covered
  out
}

#' BLOSUM62, loaded once
#'
#' @keywords internal
#' @noRd
.blosum62 <- function() {
  hit <- .imgtNumEnv[["blosum62"]]
  if (!is.null(hit)) {
    return(hit)
  }
  e <- new.env(parent = emptyenv())
  utils::data("BLOSUM62", package = "pwalign", envir = e)
  mat <- get("BLOSUM62", envir = e)
  assign("blosum62", mat, envir = .imgtNumEnv)
  mat
}

#' Project one allele, with caching
#'
#' @param allele Allele name.
#' @param locus Locus the allele belongs to.
#' @param use_cache Logical.
#' @return A character vector in reference-index space, or `NULL` when the
#'   allele is not in the IMGT protein set.
#' @keywords internal
#' @noRd
.alleleProjection <- function(allele, locus, use_cache = TRUE) {
  key <- paste0("proj|", locus, "|", allele)
  if (use_cache) {
    hit <- .imgtNumEnv[[key]]
    if (!is.null(hit)) {
      return(hit)
    }
  }
  ref <- .imgtReference(locus, use_cache = use_cache)
  seqs <- .getIMGTSequences("PROT", use_cache = use_cache)
  idx <- .matchAlleleIndex(allele, names(seqs))
  if (is.na(idx)) {
    return(NULL)
  }
  out <- .projectToReference(as.character(seqs[[idx]]), ref$seq)
  if (use_cache) {
    assign(key, out, envir = .imgtNumEnv)
  }
  out
}

#' Resolve a `domain`/`positions` request to mature positions
#'
#' @param positions Integer vector or `NULL`.
#' @param domain One of `"abd"`, `"all"`.
#' @param ref The list [.imgtReference()] returned.
#' @return An integer vector of mature positions.
#' @keywords internal
#' @noRd
.resolvePositions <- function(positions, domain, ref) {
  if (!is.null(positions)) {
    positions <- as.integer(positions)
    if (anyNA(positions) || any(positions < 1L)) {
      stop("'positions' must be positive integers (mature-protein numbering).",
           call. = FALSE)
    }
    return(sort(unique(positions)))
  }
  switch(domain,
    abd = seq.int(ref$abd[1L], min(ref$abd[2L], ref$n_mature)),
    all = seq_len(ref$n_mature),
    stop("Unknown domain '", domain, "'.", call. = FALSE)
  )
}

#' Residues Carried by HLA Alleles at IMGT Positions
#'
#' @description
#' Returns the amino acid each allele carries at each requested position, in
#' IMGT mature-protein numbering -- position 1 is the first residue after the
#' signal peptide, which is the numbering the eplet registry, the published
#' pocket definitions and the HLA literature all use.
#'
#' This is the primitive underneath [hlaDosage()] and
#' [positionVariability()]. Reach for it directly when you want the residues
#' themselves rather than an encoding of them.
#'
#' @param alleles Character vector of allele names, at any field depth. Names
#'   are resolved against IMGT the same way [getAlleleSequence()] resolves
#'   them, so `"A*02:01"` finds the expressed four-field allele.
#' @param positions Integer vector of mature-protein positions. `NULL` (the
#'   default) uses `domain`.
#' @param domain Which positions to return when `positions` is `NULL`.
#'   `"abd"` is the antigen-binding domain -- the alpha1 and alpha2 domains of
#'   a class I heavy chain (1-182), the beta1 domain of a class II beta chain
#'   (1-94), the alpha1 domain of a class II alpha chain (1-84). `"all"` is
#'   every position the locus reference allele has.
#' @param locus Locus name. `NULL` infers it from `alleles`, which must then
#'   all be from one locus, since each locus has its own coordinate system.
#' @param use_cache Logical; whether to use the session caches for the IMGT
#'   set and for per-allele projections.
#' @param verbose Logical; report alleles that could not be placed.
#'
#' @return A character matrix, one row per input allele and one column per
#'   position, with positions as column names. `NA` marks a position the
#'   allele's IMGT entry does not cover -- which is common, since many entries
#'   are translations of exon 2 alone. `"-"` marks a deletion relative to the
#'   reference allele.
#'
#' @details
#' Numbering is derived by aligning each allele to its locus's IMGT reference
#' allele and reading positions off the reference, rather than from IMGT's
#' alignment files. Positions an allele inserts relative to the reference are
#' dropped: IMGT names those with letter suffixes (`104A`), which this
#' coordinate system cannot express. No such insertion occurs in the
#' antigen-binding domain of any classical locus.
#'
#' Requires the IMGT/HLA protein set, which `immReferent` downloads and caches
#' on first use.
#'
#' @seealso [hlaDosage()] to encode these residues for modelling,
#'   [positionVariability()] to summarise variability across them,
#'   [getAlleleSequence()] for the unaligned sequences.
#'
#' @examples
#' \donttest{
#' # Requires the IMGT/HLA protein set (downloaded and cached by immReferent).
#' res <- alleleResidues(c("DRB1*01:01", "DRB1*04:01", "DRB1*15:01"),
#'                       positions = c(11, 13, 57, 71, 86))
#' res
#'
#' # Position 86 is the classic DRB1 glycine/valine dimorphism.
#' table(res[, "86"])
#' }
#'
#' @export
alleleResidues <- function(alleles,
                           positions = NULL,
                           domain = c("abd", "all"),
                           locus = NULL,
                           use_cache = TRUE,
                           verbose = TRUE) {
  domain <- match.arg(domain)
  alleles <- as.character(alleles)
  if (length(alleles) == 0L) {
    return(matrix(character(0), nrow = 0L, ncol = 0L))
  }
  if (anyNA(alleles) || !all(nzchar(alleles))) {
    stop("'alleles' must not contain NA or empty strings.", call. = FALSE)
  }

  if (is.null(locus)) {
    locus <- unique(.alleleLocus(alleles))
    if (length(locus) != 1L) {
      stop("'alleles' spans more than one locus (",
           paste(locus, collapse = ", "),
           "). Each locus has its own coordinate system, so call ",
           "alleleResidues() once per locus, or use hlaDosage() which does ",
           "that for you.", call. = FALSE)
    }
  }
  locus <- as.character(locus)[1L]

  ref <- .imgtReference(locus, use_cache = use_cache)
  pos <- .resolvePositions(positions, domain, ref)
  idx <- pos + ref$offset
  valid <- idx >= 1L & idx <= nchar(ref$seq)
  if (!all(valid)) {
    if (verbose) {
      message(sum(!valid), " position(s) fall outside the ", locus,
              " reference allele (", ref$n_mature,
              " mature residues) and will be NA.")
    }
  }

  uniq <- unique(alleles)
  out <- matrix(NA_character_, nrow = length(uniq), ncol = length(pos),
                dimnames = list(uniq, as.character(pos)))
  missed <- character(0)
  for (a in uniq) {
    proj <- .alleleProjection(a, locus, use_cache = use_cache)
    if (is.null(proj)) {
      missed <- c(missed, a)
      next
    }
    out[a, valid] <- proj[idx[valid]]
  }
  if (verbose && length(missed) > 0L) {
    message(length(missed), " allele(s) were not found in the IMGT/HLA ",
            "protein set and are all NA: ",
            paste(utils::head(missed, 5L), collapse = ", "),
            if (length(missed) > 5L) ", ..." else "")
  }

  out[match(alleles, uniq), , drop = FALSE]
}

#' Locus of an allele name
#'
#' @param x Character vector of allele names.
#' @return Character vector of locus names.
#' @keywords internal
#' @noRd
.alleleLocus <- function(x) {
  sub("^HLA-", "", sub("\\*.*$", "", x))
}

#' Check derived numbering against the bundled eplet registry
#'
#' @description
#' The eplet names in `deepMatchR_eplets` encode a position and the residue
#' expected there, so the registry is an independent check on the coordinate
#' system: if the derived numbering were shifted, agreement would collapse.
#' Used by the test suite; not exported.
#'
#' @param loci Loci to check.
#' @param n_alleles Alleles to sample per locus, or `NULL` for all of them.
#' @param seed Random seed for the sample.
#' @return A data.frame with one row per locus: alleles checked, eplet
#'   assertions checked, and the fraction that agree.
#' @keywords internal
#' @noRd
.validateNumbering <- function(loci = c("A", "B", "C", "DRB1", "DQB1", "DPB1"),
                               n_alleles = 100L,
                               seed = 1L) {
  registry <- .loadEpletRegistry()
  # Single-position, single-residue eplet names only. A compound name such as
  # "104AK" names residues at more than one position and the name alone does
  # not say which, so it cannot be used as an assertion here.
  simple <- grepl("^[0-9]+[A-Z]$", registry$eplet)
  registry <- registry[simple, , drop = FALSE]
  registry$locus <- .alleleLocus(registry$allele)
  registry$pos <- as.integer(sub("[A-Z]$", "", registry$eplet))
  registry$aa <- sub("^[0-9]+", "", registry$eplet)

  # .withSeed() installs an on.exit in this frame that puts .Random.seed back,
  # so a reproducible sample here does not reset the caller's RNG stream.
  .withSeed(seed)
  rows <- lapply(loci, function(L) {
    sub_reg <- registry[registry$locus == L, , drop = FALSE]
    if (nrow(sub_reg) == 0L) {
      return(NULL)
    }
    al <- unique(sub_reg$allele)
    if (!is.null(n_alleles) && length(al) > n_alleles) {
      al <- sample(al, n_alleles)
    }
    sub_reg <- sub_reg[sub_reg$allele %in% al, , drop = FALSE]
    res <- alleleResidues(al, positions = sort(unique(sub_reg$pos)),
                          locus = L, verbose = FALSE)
    got <- res[cbind(match(sub_reg$allele, rownames(res)),
                     match(as.character(sub_reg$pos), colnames(res)))]
    known <- !is.na(got)
    data.frame(
      locus = L,
      n_alleles = length(al),
      n_checked = sum(known),
      n_na = sum(!known),
      agreement = if (any(known)) mean(got[known] == sub_reg$aa[known]) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' The bundled eplet registry as a plain data.frame
#'
#' @description
#' Cached, because the registry is ~680,000 rows and both the numbering check
#' and [deconvoluteEplets()] want the whole thing. Reloading it per call made
#' a handful of deconvolution calls take minutes. [clearSequenceCache()]
#' empties this along with the rest.
#'
#' @keywords internal
#' @noRd
.loadEpletRegistry <- function() {
  if (!is.null(.imgtNumEnv[["eplet_registry"]])) {
    return(.imgtNumEnv[["eplet_registry"]])
  }
  e <- new.env(parent = emptyenv())
  utils::data("deepMatchR_eplets", package = "deepMatchR", envir = e)
  out <- as.data.frame(get("deepMatchR_eplets", envir = e))
  # The two-field key every consumer matches on, computed once: truncating
  # 680,000 allele names is not free, and it is the same answer every time.
  out$key <- .truncateAllele(out$allele, 2L)
  .imgtNumEnv[["eplet_registry"]] <- out
  out
}

# R/pockets.R
#
# Structure-aware mismatch: which of the mismatched residues between two
# people sit in a peptide-binding pocket.
#
# Two things are needed for this and only one of them could be sourced.
#
# POCKETS. The pocket-forming positions below are taken from two published
# tables, named in the hlaPockets() documentation, and are reproduced as those
# tables give them. Nothing here is inferred, interpolated, or extended to a
# locus the source did not cover. The positions are in IMGT mature-protein
# numbering, which is the coordinate system alleleResidues() produces, so a
# pocket position and a residue position mean the same thing.
#
# SOLVENT ACCESSIBILITY. The roadmap also asked for eplets weighted by
# solvent accessibility. No ASA table is shipped, and none is computed. ASA is
# a property of a structure, not of a position: it differs between alleles, it
# differs between the free molecule and the peptide-bound one, and the
# published per-position values come from single crystal structures of single
# alleles. A table of numbers pinned to positions would look authoritative
# and would be a guess for every allele but the one it was measured on.
# Pocket membership is categorical, published per position, and defensible;
# that is what is here instead.
#
# Class II alpha and beta chains have their own pocket tables, and the chain
# follows from the locus: DRB1/DQB1/DPB1 are beta, DRA/DQA1/DPA1 are alpha.
# A class II alpha position and a class II beta position are different
# coordinate systems, which is why they are not merged.


#' Class I pocket-forming positions
#'
#' @description
#' Nguyen, Szeto and Gras (2021), Biochem Soc Trans 49:2319, Table 1.
#'
#' Pocket F carries residue 116 here. Table 1 lists nine positions for F and
#' the paper's own text lists ten, the extra one being 116, which the same
#' text calls a key determinant of C-terminal anchor specificity. The two
#' disagree and the paper does not reconcile them; 116 is kept, because
#' leaving out a position the source calls a key determinant of the pocket's
#' specificity is the worse of the two errors. [hlaPockets()] documents this
#' so a user who wants Table 1 exactly can drop it.
#'
#' @keywords internal
#' @noRd
.POCKETS_I <- list(
  A = c(5L, 7L, 59L, 63L, 66L, 159L, 163L, 167L, 171L),
  B = c(7L, 9L, 24L, 34L, 45L, 63L, 66L, 67L, 70L, 99L),
  C = c(9L, 70L, 73L, 74L, 97L),
  D = c(99L, 114L, 155L, 156L, 159L, 160L),
  E = c(97L, 114L, 147L, 152L, 156L),
  F = c(77L, 80L, 81L, 84L, 95L, 116L, 123L, 143L, 146L, 147L)
)


#' Class II beta-chain pocket-forming positions
#'
#' @description
#' Sarri et al. (2018), PLoS One 13(10):e0205557, Materials and methods,
#' "Selection of the positions for the analysis".
#'
#' @keywords internal
#' @noRd
.POCKETS_II_B <- list(
  P1  = c(85L, 86L, 89L, 90L),
  P4  = c(13L, 26L, 28L, 70L, 74L, 78L),
  P6  = c(11L, 30L),
  P7  = c(28L, 47L, 61L, 67L, 71L),
  P9  = c(9L, 37L, 57L),
  P10 = c(56L, 57L, 60L)
)


#' Class II alpha-chain pocket-forming positions
#'
#' @description
#' Sarri et al. (2018), same table. Position 76 is listed with P9 there, while
#' the sentence after it says 76 belongs to P10 and was excluded from that
#' study for being monomorphic. It is recorded under P9, as the list gives it,
#' and the disagreement is documented rather than resolved.
#'
#' @keywords internal
#' @noRd
.POCKETS_II_A <- list(
  P1 = c(7L, 9L, 24L, 31L, 32L, 43L, 52L),
  P6 = c(11L, 62L, 65L, 66L, 69L),
  P9 = c(68L, 69L, 72L, 73L, 76L)
)


#' Class II alpha-chain loci
#' @keywords internal
#' @noRd
.CLASS_II_ALPHA <- c("DRA", "DQA1", "DQA2", "DPA1", "DPA2")


#' Which pocket table a locus uses
#'
#' @param locus Character vector of locus names.
#' @return `"I"`, `"II_alpha"`, `"II_beta"`, or `NA` for a locus no shipped
#'   table covers.
#' @keywords internal
#' @noRd
.pocketSystem <- function(locus) {
  out <- rep(NA_character_, length(locus))
  out[locus %in% c("A", "B", "C")] <- "I"
  out[locus %in% .CLASS_II_ALPHA] <- "II_alpha"
  out[grepl("^(DRB[1345]|DQB1|DPB1)$", locus)] <- "II_beta"
  out
}


#' Peptide-binding pocket positions
#'
#' @description
#' The positions that form each peptide-binding pocket, in IMGT
#' mature-protein numbering -- the same numbering [alleleResidues()] and
#' [hlaDosage()] produce, so a pocket position and a residue position mean the
#' same thing.
#'
#' @details
#' Class I has six pockets, A to F. B and F hold the primary anchors -- the
#' peptide's second and C-terminal side chains -- and A, C, D and E make
#' secondary contacts.
#'
#' Class II pockets are numbered by the peptide position they bind: P1, P4, P6,
#' P7, P9 and P10. Both chains contribute, so a class II pocket has an
#' alpha-chain and a beta-chain half and the two are separate coordinate
#' systems. `chain` says which. `P4` and `P7` are beta only in the source
#' table, and the alpha table covers P1, P6 and P9.
#'
#' Positions appear in more than one pocket, because the pockets are
#' subcavities of one groove and share walls: class I position 9 is in both B
#' and C, 97 in both C and E, 147 in both E and F. Counting mismatched
#' positions per pocket therefore counts a shared position once per pocket it
#' belongs to, which is the intended reading -- one substitution really does
#' reshape two pockets.
#'
#' Only loci the sources covered are present. Class I is `A`, `B` and `C`;
#' class II beta is `DRB1`, `DRB3`, `DRB4`, `DRB5`, `DQB1` and `DPB1`; class
#' II alpha is `DRA`, `DQA1`, `DQA2`, `DPA1` and `DPA2`. The non-classical
#' class I loci and MICA/MICB have no shipped table, and
#' [pocketMismatch()] reports them as uncovered rather than borrowing the
#' classical class I table for them.
#'
#' One known discrepancy is carried deliberately. Class I pocket F includes
#' position 116 here: the source's Table 1 lists nine positions for F and its
#' own text lists ten, the extra being 116, which the text calls a key
#' determinant of C-terminal anchor specificity. To reproduce Table 1 exactly,
#' drop it:
#' `p <- hlaPockets("A"); p <- p[!(p$pocket == "F" & p$position == 116), ]`.
#'
#' A second one is reported as found: class II alpha position 76 is listed
#' with P9 in the source and described as belonging to P10 in the sentence
#' after. It is recorded under P9.
#'
#' @param locus Character vector of loci to describe, or `NULL` for every
#'   locus a shipped table covers.
#' @param pocket Character vector of pocket names to keep, or `NULL` for all.
#' @param positions Integer vector. When given, only these positions are
#'   returned, which is the way to annotate the output of another verb: join
#'   this on `locus` and `position`.
#'
#' @return A `data.frame` of `locus`, `class` (`"I"` or `"II"`), `chain`
#'   (`"alpha"`, `"beta"`, or `NA` for class I, which has one chain),
#'   `pocket` and `position`, sorted by locus, pocket and position.
#'
#' @references
#' Nguyen AT, Szeto C, Gras S (2021). The pockets guide to HLA class I
#' molecules. *Biochemical Society Transactions* 49(5):2319-2331.
#' \doi{10.1042/BST20210410}
#'
#' Sarri CA, Giannoulis T, Moutou KA, Mamuris Z (2018). Amino acid signatures
#' in the HLA class II peptide-binding region associated with
#' protection/susceptibility to the severe West Nile Virus disease. *PLoS One*
#' 13(10):e0205557. \doi{10.1371/journal.pone.0205557}
#'
#' @examples
#' # Every class I pocket.
#' head(hlaPockets("A"), 10)
#'
#' # Just the primary-anchor pockets.
#' hlaPockets("B", pocket = c("B", "F"))
#'
#' # Annotate positions you already have: which of these is in a pocket?
#' hlaPockets("DRB1", positions = c(11, 13, 57, 71, 86, 100))
#'
#' @seealso [pocketMismatch()], [alleleResidues()], [positionVariability()]
#' @export
hlaPockets <- function(locus = NULL, pocket = NULL, positions = NULL) {
  known <- c("A", "B", "C",
             "DRB1", "DRB3", "DRB4", "DRB5", "DQB1", "DPB1",
             .CLASS_II_ALPHA)
  if (is.null(locus)) {
    locus <- known
  }
  locus <- as.character(locus)
  sys <- .pocketSystem(locus)
  if (any(is.na(sys))) {
    stop("No pocket table is shipped for ",
         paste(unique(locus[is.na(sys)]), collapse = ", "),
         ". Loci with a table: ", paste(known, collapse = ", "), ".",
         call. = FALSE)
  }

  pieces <- lapply(seq_along(locus), function(i) {
    tab <- switch(sys[i],
                  "I" = .POCKETS_I,
                  "II_alpha" = .POCKETS_II_A,
                  "II_beta" = .POCKETS_II_B)
    data.frame(
      locus = locus[i],
      class = if (identical(sys[i], "I")) "I" else "II",
      chain = switch(sys[i], "I" = NA_character_,
                     "II_alpha" = "alpha", "II_beta" = "beta"),
      pocket = rep(names(tab), lengths(tab)),
      # Sort by the table's own order, not the name's: alphabetically P10
      # comes before P4, and the pockets are numbered by the peptide position
      # they bind, so that order is the meaningful one.
      .ord = rep(seq_along(tab), lengths(tab)),
      position = unlist(tab, use.names = FALSE),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, pieces)

  if (!is.null(pocket)) {
    out <- out[out$pocket %in% as.character(pocket), , drop = FALSE]
  }
  if (!is.null(positions)) {
    out <- out[out$position %in% as.integer(positions), , drop = FALSE]
  }
  out <- out[order(match(out$locus, locus), out$.ord, out$position),
             , drop = FALSE]
  out$.ord <- NULL
  rownames(out) <- NULL
  out
}


#' Mismatched residues by peptide-binding pocket
#'
#' @description
#' For each recipient-donor pair, counts how many pocket-forming positions
#' carry a residue the other side does not. This is the mismatch load of
#' [calculateMismatchLoad()] restricted to the part of the molecule that
#' holds peptide, which is where a substitution changes what the molecule can
#' present rather than only how it looks to an antibody.
#'
#' @details
#' A position counts as mismatched when the set of residues one side carries
#' there is not a subset of the other side's. A heterozygote carrying both
#' residues the other side has is not mismatched at that position, and a
#' homozygote facing a heterozygote can be mismatched in one direction and not
#' the other -- which is why `direction` matters here as much as it does for
#' eplets.
#'
#' \describe{
#'   \item{`HvG`}{Positions where the donor carries a residue the recipient
#'     does not. What the recipient's immune system can see as foreign.}
#'   \item{`GvH`}{The reverse, for graft-versus-host.}
#'   \item{`symmetric`}{Positions where the two residue sets differ at all.}
#' }
#'
#' A position is only counted when both sides have a residue there. Positions
#' where either side's typing did not resolve, or where IMGT has no sequence
#' for the allele, are counted in `n_uncomparable` instead of being scored as
#' matches, because an unknown residue is not a matching one. `n_compared` is
#' the denominator the counts are out of.
#'
#' Pockets share walls, so a single substitution at class I position 9 is
#' counted once in pocket B and once in pocket C. That is intended: the
#' substitution really does reshape both.
#'
#' Loci with no shipped pocket table are skipped and named in the
#' `uncovered_loci` attribute. See [hlaPockets()] for which loci have one and
#' where the tables come from.
#'
#' @param x An `hla_pairs` object, or an `hla_genotype` of recipients with
#'   `donor` supplied.
#' @param donor For the `hla_genotype` method, the donor object.
#' @param loci Character vector of loci, or `NULL` for every locus in the
#'   object that has a pocket table.
#' @param direction One of `"HvG"`, `"GvH"` or `"symmetric"`.
#' @param at_resolution Integer 1-4. Truncate alleles before comparing.
#' @param return `"per_pocket"` (default) for one row per pair, locus and
#'   pocket, or `"summary"` for one row per pair.
#' @param verbose Logical. Message a summary.
#' @param ... Passed to methods.
#'
#' @return A `data.frame`. For `return = "per_pocket"`: `pair_id`,
#'   `recipient_id`, `donor_id`, `locus`, `class`, `chain`, `pocket`,
#'   `n_positions`, `n_compared`, `n_uncomparable`, `n_mismatched` and
#'   `fraction`. For `return = "summary"`, one row per pair with the totals
#'   and a `pockets_affected` count. `attr(, "direction")` and
#'   `attr(, "uncovered_loci")` are set.
#'
#' @examples
#' rec <- hlaGeno(data.frame(
#'   sample_id = "R1",
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02", B_2 = "B*08:01",
#'   stringsAsFactors = FALSE
#' ))
#' don <- hlaGeno(data.frame(
#'   sample_id = "D1",
#'   A_1 = "A*01:01", A_2 = "A*03:01",
#'   B_1 = "B*07:02", B_2 = "B*44:02",
#'   stringsAsFactors = FALSE
#' ))
#' \donttest{
#' # Needs the IMGT/HLA protein set through immReferent.
#' pocketMismatch(rec, don, verbose = FALSE)
#' }
#'
#' @seealso [hlaPockets()], [calculateMismatchLoad()], [matchGrade()],
#'   [hlaDivergence()]
#' @export
pocketMismatch <- function(x, ...) {
  UseMethod("pocketMismatch")
}


#' @rdname pocketMismatch
#' @export
pocketMismatch.hla_pairs <- function(x,
                                     loci = NULL,
                                     direction = c("HvG", "GvH", "symmetric"),
                                     at_resolution = NULL,
                                     return = c("per_pocket", "summary"),
                                     verbose = TRUE,
                                     ...) {
  direction <- match.arg(direction)
  return <- match.arg(return)

  edges <- x$pairs
  if (nrow(edges) == 0L) {
    return(.emptyPocketMismatch(return, direction, character(0)))
  }

  avail <- hlaLoci(x$genotypes)
  if (is.null(loci)) {
    loci <- avail
  }
  loci <- intersect(as.character(loci), avail)
  sys <- .pocketSystem(loci)
  uncovered <- loci[is.na(sys)]
  loci <- loci[!is.na(sys)]
  if (length(loci) == 0L) {
    return(.emptyPocketMismatch(return, direction, uncovered))
  }

  per_pair <- vector("list", nrow(edges))
  for (i in seq_len(nrow(edges))) {
    sides <- .splitPair(x, i)
    rows <- .pocketsOnePair(sides$recipient, sides$donor, loci, direction,
                            at_resolution)
    if (nrow(rows) > 0L) {
      rows <- cbind(
        data.frame(pair_id = edges$pair_id[i],
                   recipient_id = edges$recipient_id[i],
                   donor_id = edges$donor_id[i],
                   stringsAsFactors = FALSE),
        rows
      )
    }
    per_pair[[i]] <- rows
  }

  out <- do.call(rbind, per_pair)
  if (is.null(out) || nrow(out) == 0L) {
    return(.emptyPocketMismatch(return, direction, uncovered))
  }
  rownames(out) <- NULL

  if (isTRUE(verbose)) {
    message("Pocket mismatch for ", length(unique(out$pair_id)),
            if (length(unique(out$pair_id)) == 1L) " pair" else " pairs",
            " (", direction, ") over ",
            paste(unique(out$locus), collapse = ", "), ".")
    if (length(uncovered) > 0L) {
      message("  No pocket table for ", paste(uncovered, collapse = ", "),
              "; skipped. See hlaPockets().")
    }
    nu <- sum(out$n_uncomparable)
    if (nu > 0L) {
      message("  ", nu, " pocket position(s) could not be compared and are ",
              "not counted as matches.")
    }
  }

  if (identical(return, "summary")) {
    out <- .summarisePocketMismatch(out)
  }
  attr(out, "direction") <- direction
  attr(out, "uncovered_loci") <- uncovered
  out
}


#' @rdname pocketMismatch
#' @export
pocketMismatch.hla_genotype <- function(x,
                                        donor,
                                        loci = NULL,
                                        direction = c("HvG", "GvH",
                                                      "symmetric"),
                                        at_resolution = NULL,
                                        return = c("per_pocket", "summary"),
                                        verbose = TRUE,
                                        ...) {
  pairs <- pairHLA(x, donor, verbose = FALSE)
  pocketMismatch(pairs, loci = loci, direction = match.arg(direction),
                 at_resolution = at_resolution, return = match.arg(return),
                 verbose = verbose, ...)
}


#' One pair, every locus
#' @keywords internal
#' @noRd
.pocketsOnePair <- function(rec, don, loci, direction, at_resolution) {
  pieces <- list()
  for (L in loci) {
    tab <- hlaPockets(L)
    pos <- sort(unique(tab$position))
    r_res <- .pocketResidues(rec, L, pos, at_resolution)
    d_res <- .pocketResidues(don, L, pos, at_resolution)
    if (is.null(r_res) || is.null(d_res)) {
      next
    }
    rows <- lapply(split(tab, tab$pocket), function(blk) {
      p <- as.character(blk$position)
      cmp <- .pocketCompare(r_res[p], d_res[p], direction)
      data.frame(
        locus = L,
        class = blk$class[1L],
        chain = blk$chain[1L],
        pocket = blk$pocket[1L],
        n_positions = nrow(blk),
        n_compared = cmp$n_compared,
        n_uncomparable = cmp$n_uncomparable,
        n_mismatched = cmp$n_mismatched,
        fraction = if (cmp$n_compared > 0L)
          cmp$n_mismatched / cmp$n_compared else NA_real_,
        stringsAsFactors = FALSE
      )
    })
    pieces[[length(pieces) + 1L]] <- do.call(rbind, rows)
  }
  if (length(pieces) == 0L) {
    return(data.frame())
  }
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  out
}


#' Residues one person carries at a set of positions
#'
#' @description
#' Returns a named list, one element per position, holding the residues that
#' person's alleles carry there with `NA` dropped. An empty element means the
#' position could not be read for this person at all.
#'
#' @keywords internal
#' @noRd
.pocketResidues <- function(geno, locus, positions, at_resolution) {
  # raw = FALSE for the canonical names, because a residue lookup needs an
  # allele name IMGT knows, not the verbatim string the laboratory sent.
  # hlaAlleles() returns a sample-by-copy matrix and does not deduplicate, so
  # that happens here.
  alleles <- unique(as.vector(hlaAlleles(geno, locus = locus, raw = FALSE)))
  alleles <- alleles[!is.na(alleles)]
  if (length(alleles) == 0L) {
    return(NULL)
  }
  alleles <- unique(.truncateAllele(alleles, at_resolution))
  res <- tryCatch(
    alleleResidues(alleles, positions = positions, locus = locus,
                   verbose = FALSE),
    error = function(e) NULL
  )
  if (is.null(res) || nrow(res) == 0L) {
    return(NULL)
  }
  out <- lapply(as.character(positions), function(p) {
    if (!p %in% colnames(res)) {
      return(character(0))
    }
    v <- res[, p]
    unique(v[!is.na(v)])
  })
  stats::setNames(out, as.character(positions))
}


#' Compare two residue sets position by position
#'
#' @description
#' Directional, and set-based rather than string-based: a heterozygote that
#' carries both of the other side's residues is not mismatched, and a position
#' either side could not be read is uncomparable rather than matching.
#'
#' @keywords internal
#' @noRd
.pocketCompare <- function(r_list, d_list, direction) {
  n <- length(r_list)
  n_cmp <- 0L
  n_unk <- 0L
  n_mm <- 0L
  for (i in seq_len(n)) {
    r <- r_list[[i]]
    d <- d_list[[i]]
    if (length(r) == 0L || length(d) == 0L) {
      n_unk <- n_unk + 1L
      next
    }
    n_cmp <- n_cmp + 1L
    mm <- switch(
      direction,
      "HvG" = length(setdiff(d, r)) > 0L,
      "GvH" = length(setdiff(r, d)) > 0L,
      "symmetric" = !setequal(r, d)
    )
    if (isTRUE(mm)) {
      n_mm <- n_mm + 1L
    }
  }
  list(n_compared = n_cmp, n_uncomparable = n_unk, n_mismatched = n_mm)
}


#' Roll per-pocket rows up to one row per pair
#' @keywords internal
#' @noRd
.summarisePocketMismatch <- function(out) {
  key <- paste(out$pair_id, out$recipient_id, out$donor_id, sep = "\r")
  parts <- split(out, factor(key, levels = unique(key)))
  res <- do.call(rbind, lapply(parts, function(blk) {
    data.frame(
      pair_id = blk$pair_id[1L],
      recipient_id = blk$recipient_id[1L],
      donor_id = blk$donor_id[1L],
      n_loci = length(unique(blk$locus)),
      n_pockets = nrow(blk),
      pockets_affected = sum(blk$n_mismatched > 0L),
      n_compared = sum(blk$n_compared),
      n_uncomparable = sum(blk$n_uncomparable),
      n_mismatched = sum(blk$n_mismatched),
      fraction = if (sum(blk$n_compared) > 0L)
        sum(blk$n_mismatched) / sum(blk$n_compared) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
  rownames(res) <- NULL
  res
}


#' Empty result with the right columns
#' @keywords internal
#' @noRd
.emptyPocketMismatch <- function(return, direction, uncovered) {
  out <- if (identical(return, "summary")) {
    data.frame(pair_id = character(0), recipient_id = character(0),
               donor_id = character(0), n_loci = integer(0),
               n_pockets = integer(0), pockets_affected = integer(0),
               n_compared = integer(0), n_uncomparable = integer(0),
               n_mismatched = integer(0), fraction = numeric(0),
               stringsAsFactors = FALSE)
  } else {
    data.frame(pair_id = character(0), recipient_id = character(0),
               donor_id = character(0), locus = character(0),
               class = character(0), chain = character(0),
               pocket = character(0), n_positions = integer(0),
               n_compared = integer(0), n_uncomparable = integer(0),
               n_mismatched = integer(0), fraction = numeric(0),
               stringsAsFactors = FALSE)
  }
  attr(out, "direction") <- direction
  attr(out, "uncovered_loci") <- uncovered
  out
}

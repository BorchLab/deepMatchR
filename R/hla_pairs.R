# ---------------------------------------------------------------------------
# The pair / cohort object.
#
# One pooled `hla_genotype` holding recipients and donors as samples, plus an
# edge list naming which sample faces which. A donor weighed against forty
# candidate recipients costs forty-one sample rows and forty edges, not eighty
# sample rows; multi-candidate ranking is then just rows sharing a
# recipient_id, and a sample typed once is typed once.
# ---------------------------------------------------------------------------

#' Columns of the pair edge table
#' @keywords internal
#' @noRd
.PAIR_COLS <- c("pair_id", "recipient_id", "donor_id", "relationship",
                "candidate_rank", "graft")

#' Column names accepted for the recipient and donor of an edge
#' @keywords internal
#' @noRd
.PAIR_REC_COLS <- c("recipient_id", "recipient", "rec_id", "rec")
.PAIR_DON_COLS <- c("donor_id", "donor", "don_id", "don")

#' Assemble Recipient-Donor Pairs
#'
#' @description
#' Builds an `hla_pairs` object: one pooled [hlaGeno()]-style genotype holding
#' every recipient and donor as a sample, plus an edge list saying which faces
#' which. [matchLoad()] then runs any mismatch metric across the whole cohort.
#'
#' @param x An `hla_genotype` object. Either the pooled object holding both
#'   sides, or the recipient object when `pairs` is itself a genotype.
#' @param pairs One of:
#'   \itemize{
#'     \item an `hla_genotype` of donors, paired against `x` by position;
#'     \item a data frame of edges with recipient and donor id columns
#'       (`recipient_id`/`donor_id`, or `recipient`/`donor`), optionally with
#'       `pair_id`, `relationship`, `candidate_rank` and `graft`;
#'     \item `NULL`, with `recipient` and `donor` given instead.
#'   }
#' @param recipient,donor Character vectors of sample ids in `x`, same length,
#'   or one of them length 1 to be reused against the other.
#' @param pair_meta Optional data frame of per-pair covariates, one row per
#'   edge.
#' @param direction Default direction for [matchLoad()]: `"HvG"`,
#'   `"GvH"`, `"both"` or `"symmetric"`. Stored on the object, overridable per
#'   call.
#' @param verbose Logical; report what was assembled.
#'
#' @return An object of class `hla_pairs`, a list with `genotypes` (the pooled
#'   `hla_genotype`), `pairs` (the edge table), `pair_meta` and `direction`.
#'
#' @details
#' When two genotype objects are given, sample identifiers that appear in both
#' are prefixed `R.` and `D.` so the pooled object can tell them apart. Ids
#' that are already unique are left alone, so a cohort that numbers recipients
#' and donors separately keeps the names it arrived with.
#'
#' Pairing two objects by position reuses a side of length 1, which is the one
#' case where recycling is unambiguous: one donor against many candidate
#' recipients, or one recipient against many offered donors. Any other length
#' mismatch is an error rather than a recycle.
#'
#' @seealso [matchLoad()] to score the pairs, [combineHLA()] which does the
#'   pooling.
#'
#' @examples
#' rec <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
#'                           B_1 = "B*07:02", B_2 = "B*08:01"))
#' don <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*03:01",
#'                           B_1 = "B*07:02", B_2 = "B*44:02"))
#' p <- pairHLA(rec, don, verbose = FALSE)
#' p
#'
#' @export
pairHLA <- function(x,
                    pairs = NULL,
                    recipient = NULL,
                    donor = NULL,
                    pair_meta = NULL,
                    direction = c("HvG", "GvH", "both", "symmetric"),
                    verbose = TRUE) {

  direction <- match.arg(direction)

  if (inherits(pairs, "hla_genotype")) {
    built <- .pairFromTwoObjects(x, pairs, verbose)
    pooled <- built$pooled
    edges <- built$edges
  } else {
    if (!inherits(x, "hla_genotype")) {
      stop("'x' must be an hla_genotype object. Supply either one pooled ",
           "object with 'pairs', or a recipient object with a donor object ",
           "as 'pairs'.", call. = FALSE)
    }
    pooled <- x
    edges <- .edgesFromArgs(pairs, recipient, donor, hlaSamples(pooled))
  }

  known <- hlaSamples(pooled)
  missing <- setdiff(c(edges$recipient_id, edges$donor_id), known)
  if (length(missing) > 0L) {
    stop("Sample(s) not present in the genotype object: ",
         paste(utils::head(missing, 5), collapse = ", "),
         if (length(missing) > 5) ", ..." else "",
         ". Available: ", paste(utils::head(known, 5), collapse = ", "),
         if (length(known) > 5) ", ..." else "", ".", call. = FALSE)
  }

  if (!is.null(pair_meta)) {
    if (nrow(pair_meta) != nrow(edges)) {
      stop("'pair_meta' has ", nrow(pair_meta), " row(s) but there are ",
           nrow(edges), " pair(s).", call. = FALSE)
    }
    pair_meta <- as.data.frame(pair_meta)
    rownames(pair_meta) <- edges$pair_id
  }

  if (verbose) {
    message("Assembled ", nrow(edges), " pair(s) over ",
            length(known), " sample(s) and ", length(hlaLoci(pooled)),
            " loci; default direction ", direction, ".")
  }

  structure(
    list(genotypes = pooled,
         pairs = edges,
         pair_meta = pair_meta,
         direction = direction),
    class = "hla_pairs"
  )
}

#' Pool a recipient object and a donor object and pair them by position
#' @keywords internal
#' @noRd
.pairFromTwoObjects <- function(rec, don, verbose) {
  if (!inherits(rec, "hla_genotype")) {
    stop("'x' must be an hla_genotype object when 'pairs' is one.",
         call. = FALSE)
  }
  r_ids <- hlaSamples(rec)
  d_ids <- hlaSamples(don)
  if (length(r_ids) != length(d_ids) &&
      length(r_ids) != 1L && length(d_ids) != 1L) {
    stop("Cannot pair ", length(r_ids), " recipient(s) with ", length(d_ids),
         " donor(s) by position. Give equal numbers, make one side a single ",
         "sample, or pass an explicit edge table as 'pairs'.", call. = FALSE)
  }

  # combineHLA already knows how to merge two calls tables and prefix the
  # samples whose ids collide, so the pooling is not reimplemented here.
  pooled <- combineHLA(list(R = hlaCalls(rec), D = hlaCalls(don)),
                       verbose = FALSE)
  pooled_ids <- hlaSamples(pooled)

  # A clashing id was prefixed; a unique one was not. Ask which form is there
  # rather than assuming either.
  mapped <- function(ids, tag) {
    pre <- paste0(tag, ".", ids)
    ifelse(pre %in% pooled_ids, pre, ids)
  }
  r_new <- mapped(r_ids, "R")
  d_new <- mapped(d_ids, "D")

  n <- max(length(r_new), length(d_new))
  edges <- data.table::data.table(
    pair_id = paste0("pair", seq_len(n)),
    recipient_id = rep_len(r_new, n),
    donor_id = rep_len(d_new, n),
    relationship = NA_character_,
    candidate_rank = NA_integer_,
    graft = NA_character_
  )
  if (verbose && (any(r_new != r_ids) || any(d_new != d_ids))) {
    message("Recipient and donor ids overlapped; the colliding samples were ",
            "prefixed R. or D.")
  }
  list(pooled = pooled, edges = edges)
}

#' Build the edge table from a data frame or from id vectors
#' @keywords internal
#' @noRd
.edgesFromArgs <- function(pairs, recipient, donor, known) {
  if (!is.null(pairs)) {
    if (!is.data.frame(pairs)) {
      stop("'pairs' must be a data frame of edges or an hla_genotype object.",
           call. = FALSE)
    }
    rec_col <- .pickColumn(colnames(pairs), "recipient_id", .PAIR_REC_COLS)
    don_col <- .pickColumn(colnames(pairs), "donor_id", .PAIR_DON_COLS)
    if (is.na(rec_col) || is.na(don_col)) {
      stop("'pairs' needs a recipient column (one of ",
           paste(.PAIR_REC_COLS, collapse = ", "), ") and a donor column ",
           "(one of ", paste(.PAIR_DON_COLS, collapse = ", "), "). Found: ",
           paste(colnames(pairs), collapse = ", "), ".", call. = FALSE)
    }
    rec <- as.character(pairs[[rec_col]])
    don <- as.character(pairs[[don_col]])
    out <- data.table::data.table(
      pair_id = if ("pair_id" %in% colnames(pairs)) {
        as.character(pairs$pair_id)
      } else {
        paste0("pair", seq_along(rec))
      },
      recipient_id = rec,
      donor_id = don,
      relationship = if ("relationship" %in% colnames(pairs)) {
        as.character(pairs$relationship)
      } else {
        NA_character_
      },
      candidate_rank = if ("candidate_rank" %in% colnames(pairs)) {
        as.integer(pairs$candidate_rank)
      } else {
        NA_integer_
      },
      graft = if ("graft" %in% colnames(pairs)) {
        as.character(pairs$graft)
      } else {
        NA_character_
      }
    )
    if (anyDuplicated(out$pair_id) > 0L) {
      stop("'pair_id' must be unique; duplicated: ",
           paste(unique(out$pair_id[duplicated(out$pair_id)]),
                 collapse = ", "), ".", call. = FALSE)
    }
    return(out)
  }

  if (is.null(recipient) || is.null(donor)) {
    stop("Supply the pairing: an edge data frame or a donor hla_genotype as ",
         "'pairs', or 'recipient' and 'donor' as vectors of sample ids. ",
         "Samples available: ", paste(utils::head(known, 5), collapse = ", "),
         if (length(known) > 5) ", ..." else "", ".", call. = FALSE)
  }
  recipient <- as.character(recipient)
  donor <- as.character(donor)
  if (length(recipient) != length(donor) &&
      length(recipient) != 1L && length(donor) != 1L) {
    stop("'recipient' and 'donor' must be the same length, or one of them a ",
         "single id.", call. = FALSE)
  }
  n <- max(length(recipient), length(donor))
  data.table::data.table(
    pair_id = paste0("pair", seq_len(n)),
    recipient_id = rep_len(recipient, n),
    donor_id = rep_len(donor, n),
    relationship = NA_character_,
    candidate_rank = NA_integer_,
    graft = NA_character_
  )
}

# --- methods ---------------------------------------------------------------

#' The edge table of a pair object
#'
#' @param x An `hla_pairs` object.
#' @param ... Unused.
#'
#' @return A `data.table` with one row per pair.
#'
#' @examples
#' rec <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01"))
#' don <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*03:01"))
#' hlaPairs(pairHLA(rec, don, verbose = FALSE))
#'
#' @export
hlaPairs <- function(x, ...) {
  UseMethod("hlaPairs")
}

#' @rdname hlaPairs
#' @export
hlaPairs.hla_pairs <- function(x, ...) {
  data.table::as.data.table(x$pairs)
}

#' @rdname hlaCalls
#' @export
hlaCalls.hla_pairs <- function(x, ...) {
  hlaCalls(x$genotypes, ...)
}

#' @rdname hlaLoci
#' @export
hlaLoci.hla_pairs <- function(x, ...) {
  hlaLoci(x$genotypes, ...)
}

#' @rdname hlaSamples
#' @export
hlaSamples.hla_pairs <- function(x, ...) {
  hlaSamples(x$genotypes, ...)
}

#' Number of pairs
#'
#' @param x An `hla_pairs` object.
#' @return Integer.
#'
#' @examples
#' rec <- hlaGeno(data.frame(A_1 = "A*01:01"))
#' don <- hlaGeno(data.frame(A_1 = "A*02:01"))
#' length(pairHLA(rec, don, verbose = FALSE))
#'
#' @export
length.hla_pairs <- function(x) {
  nrow(x$pairs)
}

#' Subset pairs
#'
#' @description
#' Keeps the selected edges and drops any sample no longer referenced, so a
#' subset of a large cohort does not carry the whole cohort's typing with it.
#'
#' @param x An `hla_pairs` object.
#' @param i Pairs: `pair_id` strings, integer positions or logical.
#' @param ... Unused.
#'
#' @return An `hla_pairs` object.
#'
#' @examples
#' rec <- hlaGeno(data.frame(A_1 = c("A*01:01", "A*02:01")))
#' don <- hlaGeno(data.frame(A_1 = c("A*03:01", "A*11:01")))
#' p <- pairHLA(rec, don, verbose = FALSE)
#' length(p[1])
#'
#' @export
`[.hla_pairs` <- function(x, i, ...) {
  if (missing(i)) {
    return(x)
  }
  dt <- x$pairs
  sel <- .resolveIndex(i, dt$pair_id, "pair")
  keep <- dt$pair_id %in% sel
  sub <- dt[keep]
  samples <- unique(c(sub$recipient_id, sub$donor_id))

  meta <- x$pair_meta
  if (!is.null(meta)) {
    meta <- meta[match(sub$pair_id, rownames(meta)), , drop = FALSE]
  }

  structure(
    list(genotypes = x$genotypes[samples, ],
         pairs = sub,
         pair_meta = meta,
         direction = x$direction),
    class = "hla_pairs"
  )
}

#' Print a pair object
#'
#' @param x An `hla_pairs` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#'
#' @examples
#' rec <- hlaGeno(data.frame(A_1 = "A*01:01"))
#' don <- hlaGeno(data.frame(A_1 = "A*02:01"))
#' print(pairHLA(rec, don, verbose = FALSE))
#'
#' @export
print.hla_pairs <- function(x, ...) {
  loci <- hlaLoci(x)
  cat("HLA Pairs\n")
  cat("  Pairs:    ", nrow(x$pairs), "\n", sep = "")
  cat("  Samples:  ", length(hlaSamples(x)), "\n", sep = "")
  cat("  Loci:     ", paste(utils::head(loci, 8), collapse = ", "),
      if (length(loci) > 8) ", ..." else "", "\n", sep = "")
  cat("  Direction: ", x$direction, "\n", sep = "")
  n <- min(3L, nrow(x$pairs))
  if (n > 0L) {
    cat("  First pair(s):\n")
    for (k in seq_len(n)) {
      cat("    ", x$pairs$pair_id[k], ": ", x$pairs$recipient_id[k],
          " <- ", x$pairs$donor_id[k], "\n", sep = "")
    }
    if (nrow(x$pairs) > n) {
      cat("    ... and ", nrow(x$pairs) - n, " more\n", sep = "")
    }
  }
  cat("Pass to matchLoad()\n")
  invisible(x)
}

# --- direction -------------------------------------------------------------

#' Split one pair back into two single-sample genotypes
#'
#' @keywords internal
#' @noRd
.splitPair <- function(x, i) {
  rid <- x$pairs$recipient_id[i]
  did <- x$pairs$donor_id[i]
  list(recipient = x$genotypes[rid, ],
       donor = x$genotypes[did, ])
}

#' Apply direction once, in one place, for every metric
#'
#' @description
#' Direction is a statement about which side's alleles are foreign to the
#' other. `"HvG"` keeps the donor alleles the recipient does not have -- the
#' material a recipient immune system can see. `"GvH"` is the mirror image,
#' and is what matters in stem cell transplant. `"symmetric"` applies no
#' restriction at all and so reproduces a direction-free metric.
#'
#' The restriction is applied to the allele *sets*, not by relabelling the
#' arguments, because the underlying metrics differ in whether they are
#' already directional. For eplet load the restriction is provably a no-op on
#' the result -- an allele present in both sides contributes only eplets that
#' are already in the other side's union, so removing it cannot change a
#' set difference -- which is why `direction = "HvG"` reproduces today's eplet
#' numbers exactly. For amino-acid mismatch, which sums over all cross pairs
#' and is direction-free, the restriction genuinely changes the number, and
#' that is the point.
#'
#' @param rec,don Single-sample `hla_genotype` objects.
#' @param direction One of `"HvG"`, `"GvH"`, `"symmetric"`.
#' @param at_resolution Field depth at which two alleles count as the same.
#'
#' @return A list with `target` (the side being challenged), `source` (the side
#'   supplying foreign alleles, restricted) and `n_foreign`.
#' @keywords internal
#' @noRd
.directionalSets <- function(rec, don, direction, at_resolution = NULL) {
  if (identical(direction, "symmetric")) {
    return(list(target = rec, source = don,
                n_foreign = length(.comparableAlleles(don))))
  }
  if (identical(direction, "GvH")) {
    target <- don
    source <- rec
  } else {
    target <- rec
    source <- don
  }
  restricted <- .restrictToForeign(source, target, at_resolution)
  list(target = target, source = restricted$geno,
       n_foreign = restricted$n_foreign)
}

#' The values of a genotype that can be compared between two samples
#' @keywords internal
#' @noRd
.comparableAlleles <- function(g) {
  dt <- hlaCalls(g)
  v <- ifelse(is.na(dt$allele), dt$allele_raw, dt$allele)
  v[!is.na(v) & nzchar(v)]
}

#' Drop the source alleles the target already has
#' @keywords internal
#' @noRd
.restrictToForeign <- function(source, target, at_resolution) {
  src <- data.table::as.data.table(hlaCalls(source))
  tgt <- data.table::as.data.table(hlaCalls(target))

  src_val <- ifelse(is.na(src$allele), src$allele_raw, src$allele)
  tgt_val <- ifelse(is.na(tgt$allele), tgt$allele_raw, tgt$allele)
  src_cmp <- .truncateAllele(src_val, at_resolution)
  tgt_cmp <- .truncateAllele(tgt_val, at_resolution)

  # Shared is judged within a locus. The same two-field string cannot occur at
  # two loci, but comparing per locus keeps the rule true if it ever could.
  tgt_key <- paste0(tgt$locus, "|", tgt_cmp)
  src_key <- paste0(src$locus, "|", src_cmp)
  keep <- !is.na(src_val) & nzchar(src_val) & !src_key %in% tgt_key

  list(
    geno = .newHlaGenotype(
      calls = src[keep],
      loci = hlaLoci(source),
      metadata = source$metadata,
      typing = source$typing,
      imgt_version = source$imgt_version,
      provenance = source$provenance
    ),
    n_foreign = sum(keep)
  )
}

# --- the cohort engine -----------------------------------------------------

#' Score Every Pair With Any Mismatch Metric
#'
#' @description
#' Runs a mismatch metric across an `hla_pairs` cohort and returns one tidy
#' table. The metrics themselves are the existing single-pair functions; this
#' wraps them, applies direction in one place, and keeps one pair's failure
#' from killing the run.
#'
#' @param x An `hla_pairs` object from [pairHLA()].
#' @param metric Which load to compute:
#'   \itemize{
#'     \item `"eplet"` (default): [calculateEpletLoad()]. Offline -- it reads
#'       the bundled eplet registry and needs no sequences.
#'     \item `"aa"`: [calculateMismatchLoad()]. Retrieves allele sequences,
#'       so it needs network access on first use.
#'     \item `"pirche"`: [calculatePeptideBindingLoad()]. Needs sequences and a
#'       prediction backend, and reports a total only.
#'   }
#' @param direction `"HvG"`, `"GvH"`, `"both"` or `"symmetric"`. `NULL`
#'   (default) uses the direction stored on `x`.
#' @param loci Restrict to these loci. `NULL` uses every locus the two sides
#'   share.
#' @param at_resolution Field depth at which two alleles count as the same when
#'   deciding what is foreign: `2` makes `A*01:01:01:01` and `A*01:01` a match.
#'   `NULL` compares the strings as typed.
#' @param return `"per_locus"` (default) or `"total"`.
#' @param verbose Logical; report progress for a large cohort.
#' @param ... Passed to the underlying metric function, e.g. `evidence_level`
#'   for eplets or `filter_charge` for amino-acid mismatch.
#'
#' @return A `data.frame` with `pair_id`, `recipient_id`, `donor_id`,
#'   `direction`, `metric`, `value`, and `locus` when
#'   `return = "per_locus"`.
#'
#' @details
#' **Direction.** `"HvG"` scores the donor alleles the recipient does not
#' carry, which is the rejection-relevant direction and the solid-organ
#' default. `"GvH"` is the mirror image and the one that matters in stem cell
#' transplant. `"both"` returns both as separate rows.
#'
#' `"symmetric"` means different things to different metrics, deliberately:
#' \itemize{
#'   \item for `"aa"` it applies no restriction, which is exactly what
#'     [calculateMismatchLoad()] computes on its own -- the direction-free
#'     all-cross-pairs sum. This is the one setting that reproduces that
#'     function's own number;
#'   \item for `"eplet"` and `"pirche"` it is the sum of both directions,
#'     which for eplets is the size of the symmetric difference of the two
#'     eplet sets.
#' }
#'
#' **A perfectly matched pair scores 0, not an error.** When direction leaves
#' no foreign allele at all, the underlying functions have nothing to compare
#' and refuse; that case is intercepted and reported as 0, because a 12/12
#' match is an ordinary result and not a malformed input.
#'
#' **One bad pair does not stop the cohort.** A pair the metric cannot score
#' -- no shared loci, a missing sequence -- yields `NA` with a warning naming
#' it, so a run over hundreds of pairs returns what it could compute.
#'
#' **A locus one side was never typed at is `NA`, not 0.** The single-pair
#' functions report 0 there, because they find no alleles to differ; per locus
#' that is indistinguishable from a perfect match, so it is reported as unknown
#' instead. This is the one place a `per_locus` result deliberately departs
#' from calling the underlying function directly. Totals are unaffected.
#'
#' @seealso [pairHLA()] to build the object.
#'
#' @examples
#' rec <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*02:01",
#'                           B_1 = "B*07:02", B_2 = "B*08:01"))
#' don <- hlaGeno(data.frame(A_1 = "A*01:01", A_2 = "A*03:01",
#'                           B_1 = "B*07:02", B_2 = "B*44:02"))
#' p <- pairHLA(rec, don, verbose = FALSE)
#'
#' # host-versus-graft eplet load per locus
#' matchLoad(p, verbose = FALSE)
#'
#' # both directions, one row each
#' matchLoad(p, direction = "both", return = "total", verbose = FALSE)
#'
#' @export
matchLoad <- function(x,
                      metric = c("eplet", "aa", "pirche"),
                      direction = NULL,
                      loci = NULL,
                      at_resolution = NULL,
                      return = c("per_locus", "total"),
                      verbose = TRUE,
                      ...) {

  if (!inherits(x, "hla_pairs")) {
    stop("'x' must be an hla_pairs object from pairHLA().", call. = FALSE)
  }
  metric <- match.arg(metric)
  return <- match.arg(return)
  direction <- if (is.null(direction)) x$direction else direction
  direction <- match.arg(direction, c("HvG", "GvH", "both", "symmetric"))

  if (identical(metric, "pirche") && identical(return, "per_locus")) {
    stop("metric = \"pirche\" reports a total only; ",
         "calculatePeptideBindingLoad() has no per-locus decomposition. ",
         "Use return = \"total\".", call. = FALSE)
  }
  if (nrow(x$pairs) == 0L) {
    return(.emptyMatchTable(return))
  }

  dirs <- if (identical(direction, "both")) c("HvG", "GvH") else direction

  out <- list()
  for (i in seq_len(nrow(x$pairs))) {
    sp <- .splitPair(x, i)
    for (d in dirs) {
      val <- .scoreOneDirection(sp$recipient, sp$donor, d, metric, loci,
                                at_resolution, return, x$pairs$pair_id[i], ...)
      out[[length(out) + 1L]] <- data.frame(
        pair_id = x$pairs$pair_id[i],
        recipient_id = x$pairs$recipient_id[i],
        donor_id = x$pairs$donor_id[i],
        direction = d,
        metric = metric,
        locus = val$locus,
        value = val$value,
        stringsAsFactors = FALSE
      )
    }
    if (verbose && nrow(x$pairs) >= 20L && i %% 20L == 0L) {
      message("  scored ", i, " of ", nrow(x$pairs), " pairs")
    }
  }

  res <- do.call(rbind, out)
  if (identical(return, "total")) {
    res$locus <- NULL
  }
  rownames(res) <- NULL
  res
}

#' Empty result with the right columns
#' @keywords internal
#' @noRd
.emptyMatchTable <- function(return) {
  out <- data.frame(pair_id = character(0), recipient_id = character(0),
                    donor_id = character(0), direction = character(0),
                    metric = character(0), locus = character(0),
                    value = numeric(0), stringsAsFactors = FALSE)
  if (identical(return, "total")) {
    out$locus <- NULL
  }
  out
}

#' Score one pair in one direction
#'
#' @return A list with `locus` and `value`, recycled to the same length.
#' @keywords internal
#' @noRd
.scoreOneDirection <- function(rec, don, d, metric, loci, at_resolution,
                               return, pair_id, ...) {
  # "symmetric" for a metric that is itself directional is the sum of the two
  # directions; for the direction-free amino-acid sum it is the unrestricted
  # call, which is that function's own definition.
  if (identical(d, "symmetric") && !identical(metric, "aa")) {
    hvg <- .scoreOneDirection(rec, don, "HvG", metric, loci, at_resolution,
                              return, pair_id, ...)
    gvh <- .scoreOneDirection(rec, don, "GvH", metric, loci, at_resolution,
                              return, pair_id, ...)
    if (identical(return, "total")) {
      return(list(locus = NA_character_, value = hvg$value + gvh$value))
    }
    loci_all <- union(hvg$locus, gvh$locus)
    v <- vapply(loci_all, function(L) {
      sum(c(hvg$value[hvg$locus == L], gvh$value[gvh$locus == L]),
          na.rm = TRUE)
    }, numeric(1), USE.NAMES = FALSE)
    return(list(locus = loci_all, value = v))
  }

  sets <- .directionalSets(rec, don, d, at_resolution)

  # Nothing foreign: the metric functions refuse an empty allele set, but a
  # fully matched pair is a result, not a malformed input.
  if (sets$n_foreign == 0L) {
    if (identical(return, "total")) {
      return(list(locus = NA_character_, value = 0))
    }
    shared <- intersect(hlaLoci(sets$target), hlaLoci(sets$source))
    if (!is.null(loci)) {
      shared <- intersect(shared, loci)
    }
    if (length(shared) == 0L) {
      return(list(locus = NA_character_, value = NA_real_))
    }
    return(list(locus = shared, value = rep(0, length(shared))))
  }

  scored <- tryCatch(
    .callMetric(metric, sets$target, sets$source, loci, return, ...),
    error = function(e) {
      warning("Pair '", pair_id, "' (", d, ", ", metric, ") could not be ",
              "scored: ", conditionMessage(e), call. = FALSE)
      NULL
    }
  )
  if (is.null(scored)) {
    return(list(locus = NA_character_, value = NA_real_))
  }

  # A locus on the panel that one side was never typed at scores 0 in the
  # single-pair functions, which is indistinguishable from a perfect match at
  # that locus. Report it as unknown instead.
  if (!identical(return, "total") && length(scored$locus) > 0L) {
    blind <- setdiff(scored$locus, .typedLoci(rec, don))
    if (length(blind) > 0L) {
      scored$value[scored$locus %in% blind] <- NA_real_
    }
  }
  scored
}

#' Loci at which both sides carry something comparable
#' @keywords internal
#' @noRd
.typedLoci <- function(rec, don) {
  with_calls <- function(g) {
    dt <- hlaCalls(g)
    v <- ifelse(is.na(dt$allele), dt$allele_raw, dt$allele)
    unique(dt$locus[!is.na(v) & nzchar(v)])
  }
  intersect(with_calls(rec), with_calls(don))
}

#' Dispatch to the single-pair metric function
#' @keywords internal
#' @noRd
.callMetric <- function(metric, target, source, loci, return, ...) {
  if (identical(metric, "pirche")) {
    v <- calculatePeptideBindingLoad(recipient = target, donor = source,
                                     return = "total", ...)
    return(list(locus = NA_character_, value = as.numeric(v)))
  }

  fun <- if (identical(metric, "eplet")) calculateEpletLoad else
    calculateMismatchLoad
  if (identical(return, "total")) {
    v <- fun(target, source, loci = loci, return = "total", ...)
    return(list(locus = NA_character_, value = as.numeric(v)))
  }
  df <- fun(target, source, loci = loci, return = "per_locus", ...)
  list(locus = df$locus, value = as.numeric(df[[2L]]))
}

#' Calculate Mismatch Load Between Donor and Recipient Genotypes
#'
#' @description
#' Computes amino-acid mismatch burden between donor and recipient across HLA loci
#' by calling `quantifyMismatch()` on each recipient–donor allele pair per locus.
#' Can return (1) a single total, (2) a per-locus summary table, or
#' (3) a pairwise recipient-vs-donor allele matrix for one locus.
#'
#' @param recipient An `hla_genotype` object for the recipient, or an
#'   `hla_pairs` object to score a whole cohort through [matchLoad()].
#' @param donor An `hla_genotype` object for the donor. Not used when
#'   `recipient` is an `hla_pairs` object.
#' @param loci Character vector of loci to include (e.g., c("A","B","C")), or NULL
#'   to use all shared loci.
#' @param filter_charge NULL/TRUE/FALSE. Passed to [quantifyMismatch()].
#' @param filter_polarity NULL/TRUE/FALSE. Passed to [quantifyMismatch()].
#' @param na_action One of "exclude" (default), "error", "count". Passed through.
#' @param return What to return: "total" (default), "per_locus", or "pairwise".
#' @param pairwise_locus When `return = "pairwise"`, the locus to visualize
#'   (e.g., "A", "B", "C"). Ignored otherwise.
#' @param direction Which side's alleles are treated as foreign:
#'   `"symmetric"` (default) applies no restriction, `"HvG"` keeps the donor
#'   alleles the recipient does not carry, `"GvH"` the mirror image.
#' @param scoring How the foreign alleles are scored against the other side:
#'   `"legacy"` (default), `"all_pairs"` or `"min_recipient"`. See Details.
#' @param parallel Logical, whether to use parallel processing
#' @param n_cores Number of cores for parallel processing
#' @param ... Passed to the method, or to [matchLoad()] for an `hla_pairs`
#'   object.
#'
#' @details
#' **The defaults reproduce every earlier result.** `direction = "symmetric"`
#' with `scoring = "legacy"` is exactly what this function computed before
#' either argument existed, so nothing already published moves.
#'
#' `direction` chooses the source set; `scoring` chooses how each source allele
#' is scored against the target side. The two are independent.
#'
#' \describe{
#'   \item{`"legacy"`}{Every source-by-target allele pair at the locus, summed,
#'     with pairs of identical alleles dropped. Note what this means at a
#'     heterozygous locus: each donor allele is compared against *both*
#'     recipient alleles and both comparisons are added, so two of the four
#'     comparisons are between alleles that were never going to meet.}
#'   \item{`"all_pairs"`}{The same, without dropping identical pairs. The
#'     count is the same, because [quantifyMismatch()] counts only positions
#'     where the two residues differ and a sequence compared with itself has
#'     none. The one visible difference is `na_action = "error"`: the
#'     self-comparison is still inspected, so an unknown residue in a shared
#'     allele raises an error that `"legacy"` never reaches. Choose it when you
#'     want every allele the two sides carry to be checked.}
#'   \item{`"min_recipient"`}{Each source allele scored against the *most
#'     similar* target allele only, and those minima summed. With
#'     `direction = "HvG"` this is the published definition of amino-acid
#'     mismatch load: donor alleles absent from the recipient, each measured
#'     against the closest thing the recipient already has.}
#' }
#'
#' `"legacy"` is the default and the name says why: it exists so the default
#' can change in a later release without silently changing anyone's numbers.
#' `scoring` has no effect when `return = "pairwise"`, which is per-pair by
#' definition; `direction` there restricts which alleles appear, and the values
#' are unchanged because an amino-acid difference between two sequences is
#' symmetric.
#'
#' @return
#' - If `return = "total"`: single integer total mismatch load.
#' - If `return = "per_locus"`: data.frame with columns `locus`, `mismatch_load`.
#' - If `return = "pairwise"`: numeric matrix of pairwise counts (rows = recipient alleles,
#'   columns = donor alleles) for `pairwise_locus`.
#'
#' @examples
#' # Toy genotypes
#' recipient <- data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02", B_2 = "B*08:01"
#' )
#' donor <- data.frame(
#'   A_1 = "A*01:01", A_2 = "A*03:01",
#'   B_1 = "B*44:02", B_2 = "B*51:01"
#' )
#' rgeno <- hlaGeno(recipient)
#' dgeno <- hlaGeno(donor)
#'
#' # 1) Total load (all loci, all mismatches)
#' calculateMismatchLoad(rgeno, dgeno)
#'
#' # 2) Per-locus summary
#' calculateMismatchLoad(rgeno, 
#'                       dgeno, 
#'                       return = "per_locus")
#'
#' # 3) Pairwise matrix for B locus
#' mB <- calculateMismatchLoad(rgeno, 
#'                             dgeno, 
#'                             return = "pairwise", 
#'                             pairwise_locus = "B")
#' mB
#'
#' # 4) Apply biophysical filters
#' # charge-changing only
#' calculateMismatchLoad(rgeno, 
#'                       dgeno, 
#'                       filter_charge = TRUE)               
#' 
#' # polarity-changing only
#' calculateMismatchLoad(rgeno, 
#'                       dgeno, 
#'                       filter_polarity = TRUE)             
#' 
#' # Both polarity and charge-changing
#' calculateMismatchLoad(rgeno, 
#'                       dgeno, 
#'                       filter_charge = TRUE, 
#'                       filter_polarity = TRUE) 
#'
#' # 5) Host-versus-graft only: the donor alleles the recipient does not carry,
#' #    each scored against the closest allele the recipient already has
#' calculateMismatchLoad(rgeno,
#'                       dgeno,
#'                       direction = "HvG",
#'                       scoring = "min_recipient")
#'
#' # 6) The same, graft-versus-host
#' calculateMismatchLoad(rgeno,
#'                       dgeno,
#'                       direction = "GvH",
#'                       scoring = "min_recipient")
#' @importFrom stats xtabs 
#' @export
calculateMismatchLoad <- function(recipient, ...) {
  UseMethod("calculateMismatchLoad")
}

#' @rdname calculateMismatchLoad
#' @export
calculateMismatchLoad.default <- function(recipient, ...) {
  stop("calculateMismatchLoad() needs an hla_genotype or hla_pairs object; got ",
       class(recipient)[1], ".", call. = FALSE)
}

#' @rdname calculateMismatchLoad
#' @export
calculateMismatchLoad.hla_pairs <- function(recipient, ...) {
  matchLoad(recipient, metric = "aa", ...)
}

#' @rdname calculateMismatchLoad
#' @export
calculateMismatchLoad.hla_genotype <- function(recipient,
                                  donor,
                                  loci = NULL,
                                  filter_charge = NULL,
                                  filter_polarity = NULL,
                                  na_action = c("exclude", "error", "count"),
                                  direction = c("symmetric", "HvG", "GvH"),
                                  scoring = c("legacy", "all_pairs",
                                              "min_recipient"),
                                  return = c("total", "per_locus", "pairwise"),
                                  pairwise_locus = NULL,
                                  parallel = TRUE,
                                  n_cores = 2,
                                  ...) {

  na_action <- match.arg(na_action)
  return <- match.arg(return)
  direction <- match.arg(direction)
  scoring <- match.arg(scoring)

  # Validation (same as original)
  validateHlaGeno(recipient)
  validateHlaGeno(donor)
  .assertSingleSample(recipient, "recipient")
  .assertSingleSample(donor, "donor")
  
  shared_loci <- intersect(recipient$locus_present, donor$locus_present)
  if (!is.null(loci)) shared_loci <- intersect(shared_loci, loci)
  if (length(shared_loci) == 0) stop("No shared loci between donor and recipient.")
  
  # Extract alleles
  get_idx_for_loci <- function(g, loci_vec) {
    if (is.null(loci_vec)) return(seq_len(ncol(g$data)))
    pat <- paste0("^(", paste(loci_vec, collapse = "|"), ")_")
    grep(pat, colnames(g$data))
  }
  
  r_idx <- get_idx_for_loci(recipient, shared_loci)
  d_idx <- get_idx_for_loci(donor, shared_loci)
  
  r_alleles <- unlist(recipient$data[1, r_idx, drop = FALSE])
  d_alleles <- unlist(donor$data[1, d_idx, drop = FALSE])
  
  r_alleles <- r_alleles[!is.na(r_alleles) & nzchar(r_alleles)]
  d_alleles <- d_alleles[!is.na(d_alleles) & nzchar(d_alleles)]
  
  # Batch retrieve all sequences at once with caching
  all_alleles <- unique(c(r_alleles, d_alleles))
  seq_map <- batchGetSequences(all_alleles, n_cores = n_cores)
  
  # Create comparison matrix using data.table for efficiency
  if (return == "pairwise" && !is.null(pairwise_locus)) {
    L <- pairwise_locus
    rL <- r_alleles[grep(paste0("^", L, "_"), names(r_alleles))]
    dL <- d_alleles[grep(paste0("^", L, "_"), names(d_alleles))]
    # Direction restricts which alleles are shown, not what a cell contains:
    # the amino-acid difference between two sequences is symmetric.
    if (identical(direction, "HvG")) {
      dL <- dL[!dL %in% rL]
    } else if (identical(direction, "GvH")) {
      rL <- rL[!rL %in% dL]
    }
    if (length(rL) == 0L || length(dL) == 0L) {
      stop("No allele pairs remain at locus ", L, " for direction ",
           direction, ".", call. = FALSE)
    }
    
    # Vectorized comparison
    pairs <- data.table::CJ(recipient = rL, donor = dL)
    pairs[, mismatch := mapply(function(r, d) {
      if (identical(r, d)) return(0L)
      quantifyMismatch(
        sequence1 = seq_map[[r]],
        sequence2 = seq_map[[d]],
        filter_charge = filter_charge,
        filter_polarity = filter_polarity,
        na_action = na_action,
        return = "count"
      )
    }, recipient, donor)]
    
    mat <- as.matrix(xtabs(mismatch ~ recipient + donor,
                     data = pairs))
    return(mat)
  }
  
  one_pair <- function(a, b) {
    as.numeric(quantifyMismatch(
      sequence1 = a,
      sequence2 = b,
      filter_charge = filter_charge,
      filter_polarity = filter_polarity,
      na_action = na_action,
      return = "count"
    ))
  }

  # Calculate per-locus or total
  locus_calc <- function(L) {
    rL <- r_alleles[grep(paste0("^", L, "_"), names(r_alleles))]
    dL <- d_alleles[grep(paste0("^", L, "_"), names(d_alleles))]
    if (length(rL) == 0L || length(dL) == 0L) return(0L)

    sets <- .mismatchSets(as.character(rL), as.character(dL), direction)
    .scoreMismatchLocus(sets$source, sets$target, scoring, seq_map, one_pair)
  }
  
  # mclapply with mc.cores > 1 is not supported on Windows

  use_parallel <- parallel &&
                  length(shared_loci) > 1 &&
                  !is.null(n_cores) &&
                  n_cores > 1 &&
                  .Platform$OS.type != "windows"

  if (use_parallel) {
    loads <- unlist(parallel::mclapply(shared_loci, locus_calc, mc.cores = n_cores))
  } else {
    loads <- vapply(shared_loci, locus_calc, FUN.VALUE = integer(1))
  }
  
  if (return == "total") {
    return(as.integer(sum(loads)))
  }
  
  # return == "per_locus"
  data.frame(
    locus = shared_loci,
    mismatch_load = as.integer(loads),
    row.names = NULL, 
    check.names = FALSE
  )
}

#' The source and target allele sets for a direction
#'
#' @description
#' `source` supplies the foreign alleles, `target` is the side they are
#' measured against. `"symmetric"` applies no restriction, which is what this
#' function computed before the argument existed.
#'
#' @param rL,dL Character vectors of recipient and donor alleles at one locus.
#' @param direction `"symmetric"`, `"HvG"` or `"GvH"`.
#'
#' @return A list with `source` and `target`.
#' @keywords internal
#' @noRd
.mismatchSets <- function(rL, dL, direction) {
  switch(
    direction,
    symmetric = list(source = dL, target = rL),
    HvG = list(source = dL[!dL %in% rL], target = rL),
    GvH = list(source = rL[!rL %in% dL], target = dL),
    stop("Unknown direction '", direction, "'.", call. = FALSE)
  )
}

#' Aggregate the pairwise amino-acid differences at one locus
#'
#' @param source,target Character vectors of allele names.
#' @param scoring `"legacy"`, `"all_pairs"` or `"min_recipient"`.
#' @param seq_map Named list or vector of sequences, keyed by allele.
#' @param one_pair Function of two sequences returning a difference count.
#'
#' @return A length-1 integer.
#' @keywords internal
#' @noRd
.scoreMismatchLocus <- function(source, target, scoring, seq_map, one_pair) {
  if (length(source) == 0L || length(target) == 0L) {
    return(0L)
  }

  if (identical(scoring, "min_recipient")) {
    # Each foreign allele against the closest allele the other side has. The
    # published definition, and the one that does not double-count a
    # heterozygous locus.
    per_source <- vapply(source, function(a) {
      min(vapply(target, function(b) one_pair(seq_map[[a]], seq_map[[b]]),
                 numeric(1)))
    }, numeric(1))
    return(as.integer(sum(per_source)))
  }

  grid <- expand.grid(s = source, t = target, stringsAsFactors = FALSE,
                      KEEP.OUT.ATTRS = FALSE)
  if (identical(scoring, "legacy")) {
    # Identical pairs contribute nothing to differ about -- except under
    # na_action = "count", which is the whole difference between this and
    # "all_pairs".
    grid <- grid[grid$s != grid$t, , drop = FALSE]
  }
  if (nrow(grid) == 0L) {
    return(0L)
  }
  as.integer(sum(mapply(function(a, b) one_pair(seq_map[[a]], seq_map[[b]]),
                        grid$s, grid$t)))
}

#' Calculate Eplet Load Between Donor and Recipient Genotypes
#'
#' @description
#' Aggregates **donor-specific eplets** (present in donor, absent in recipient)
#' over loci. Can return a single total, a per-locus summary, or a pairwise
#' recipient-vs-donor allele matrix for a chosen locus. Supports filtering by
#' **evidence**, **exposition**, and **reactivity**.
#'
#' @param recipient An `hla_genotype` object for the recipient, or an
#'   `hla_pairs` object to score a whole cohort through [matchLoad()].
#' @param donor An `hla_genotype` object for the donor. Not used when
#'   `recipient` is an `hla_pairs` object.
#' @param direction Which side's eplets are foreign:
#'   \itemize{
#'     \item `"HvG"` (default): donor eplets the recipient does not have. The
#'       rejection-relevant direction, and what this function has always
#'       computed.
#'     \item `"GvH"`: recipient eplets the donor does not have, which is the
#'       direction that matters in stem cell transplant.
#'     \item `"symmetric"`: both, i.e. the symmetric difference of the two
#'       eplet sets.
#'   }
#' @param ... Passed to the method, or to [matchLoad()] for an `hla_pairs`
#'   object.
#' @param loci Character vector of loci to include (e.g. `c("A","B","C")`), or
#'   `NULL` (default) for all shared loci.
#' @param evidence_level Character vector of evidence levels to include
#'   (default `c("A1","A2")`). Use `NULL` for no evidence filter.
#' @param exposition_filter Character vector of exposition classes to include;
#'   `NULL` for no filter.
#' @param reactivity_filter Character vector of reactivity classes to include;
#'   `NULL` for no filter.
#' @param return What to return: `"total"` (default), `"per_locus"`, or `"pairwise"`.
#' @param pairwise_locus When `return = "pairwise"`, the single locus to compute
#'   (e.g., `"B"`). Ignored otherwise.
#'
#' @details
#' `direction = "HvG"` is the default because it is what the function computed
#' before the argument existed: `setdiff(donor_eplets, recipient_eplets)`,
#' per locus, over the union of each side's alleles. Existing results are
#' therefore unchanged.
#'
#' @return
#' - If `return="total"`: integer total donor-specific eplet load.
#' - If `return="per_locus"`: `data.frame` with columns `locus`, `eplet_load`.
#' - If `return="pairwise"`: numeric matrix where entry `[i,j]` is the count of
#'   donor-specific eplets for donor allele `j` vs recipient allele `i` at `pairwise_locus`.
#'
#' @examples
#' # Dummy genotypes
#' recipient <- data.frame(
#'   A_1 = "A*01:01", A_2 = "A*02:01",
#'   B_1 = "B*07:02", B_2 = "B*08:01"
#' )
#' donor <- data.frame(
#'   A_1 = "A*03:01", A_2 = "A*24:02",
#'   B_1 = "B*44:02", B_2 = "B*51:01"
#' )
#' rgeno <- hlaGeno(recipient); dgeno <- hlaGeno(donor)
#'
#' # Total donor-specific eplet load (A1/A2 evidence)
#' calculateEpletLoad(rgeno, dgeno)
#'
#' # Per locus
#' calculateEpletLoad(rgeno, dgeno, return = "per_locus")
#'
#' # Pairwise matrix for B locus (rows=recipient alleles, cols=donor alleles)
#' mB <- calculateEpletLoad(rgeno, dgeno, return = "pairwise", pairwise_locus = "B")
#' mB
#'
#' # Apply additional filters
#' calculateEpletLoad(rgeno, dgeno, exposition_filter = "High")
#' calculateEpletLoad(rgeno, dgeno, reactivity_filter = c("IgG"))
#'
#' # The other direction, and both at once
#' calculateEpletLoad(rgeno, dgeno, direction = "GvH")
#' calculateEpletLoad(rgeno, dgeno, direction = "symmetric")
#'
#' @importFrom data.table as.data.table setkey
#' @export
calculateEpletLoad <- function(recipient, ...) {
  UseMethod("calculateEpletLoad")
}

#' @rdname calculateEpletLoad
#' @export
calculateEpletLoad.default <- function(recipient, ...) {
  stop("calculateEpletLoad() needs an hla_genotype or hla_pairs object; got ",
       class(recipient)[1], ".", call. = FALSE)
}

#' @rdname calculateEpletLoad
#' @export
calculateEpletLoad.hla_pairs <- function(recipient, ...) {
  matchLoad(recipient, metric = "eplet", ...)
}

#' @rdname calculateEpletLoad
#' @export
calculateEpletLoad.hla_genotype <- function(recipient,
                               donor,
                               loci = NULL,
                               evidence_level    = c("A1", "A2"),
                               exposition_filter = NULL,
                               reactivity_filter = NULL,
                               direction = c("HvG", "GvH", "symmetric"),
                               return = c("total", "per_locus", "pairwise"),
                               pairwise_locus = NULL,
                               ...) {
  return <- match.arg(return)
  direction <- match.arg(direction)

  # Validate genotypes
  validateHlaGeno(recipient)
  validateHlaGeno(donor)
  .assertSingleSample(recipient, "recipient")
  .assertSingleSample(donor, "donor")
  
  # Determine loci
  shared_loci <- intersect(recipient$locus_present, donor$locus_present)
  if (!is.null(loci)) shared_loci <- intersect(shared_loci, loci)
  if (length(shared_loci) == 0L) stop("No shared loci between donor and recipient after filtering 'loci'.")
  
  # Extract allele strings (1st row), subset columns by loci
  pick_cols <- function(g, loci_vec) {
    if (is.null(loci_vec)) return(seq_len(ncol(g$data)))
    grep(paste0("^(", paste(loci_vec, collapse = "|"), ")_"), colnames(g$data))
  }
  r_idx <- pick_cols(recipient, shared_loci)
  d_idx <- pick_cols(donor,     shared_loci)
  
  r_alleles <- unlist(recipient$data[1, r_idx, drop = FALSE])
  d_alleles <- unlist(donor$data[1, d_idx, drop = FALSE])
  
  # Clean
  r_alleles <- r_alleles[!is.na(r_alleles) & nzchar(r_alleles)]
  d_alleles <- d_alleles[!is.na(d_alleles) & nzchar(d_alleles)]
  if (length(r_alleles) == 0L || length(d_alleles) == 0L) stop("No allele strings found in genotype data.")
  
  # Load eplet table & apply global filters once
  eplet_dt <- data.table::as.data.table(.pkgData("deepMatchR_eplets"))
  
  # Apply conjunctive filters if provided
  if (!is.null(evidence_level))    eplet_dt <- eplet_dt[evidence   %in% evidence_level]
  if (!is.null(exposition_filter)) eplet_dt <- eplet_dt[exposition %in% exposition_filter]
  if (!is.null(reactivity_filter)) eplet_dt <- eplet_dt[reactivity %in% reactivity_filter]
  
  # Index for fast lookup
  data.table::setkey(eplet_dt, allele)
  
  # Precompute eplet sets per allele (after filters)
  all_alleles <- unique(c(r_alleles, d_alleles))
  eplet_sets <- lapply(all_alleles, function(a)
    unique(eplet_dt[list(a), on = "allele", eplet, nomatch = 0L])
  )
  names(eplet_sets) <- all_alleles
  
  # Helper: directional eplet count for one pair (used for pairwise matrix)
  pair_count <- function(rec_a, don_a) {
    if (identical(rec_a, don_a)) return(0L)
    .epletDiff(eplet_sets[[rec_a]], eplet_sets[[don_a]], direction)
  }

 # Helper: total per locus, over the union of each side's alleles at that locus
  locus_total <- function(L) {
    rL <- r_alleles[grep(paste0("^", L, "_"), names(r_alleles))]
    dL <- d_alleles[grep(paste0("^", L, "_"), names(d_alleles))]
    if (length(rL) == 0L || length(dL) == 0L) return(0L)

    rec_union <- unique(unlist(eplet_sets[rL], use.names = FALSE))
    don_union <- unique(unlist(eplet_sets[dL], use.names = FALSE))
    .epletDiff(rec_union, don_union, direction)
  }
  
  if (return == "total") {
    loads <- vapply(shared_loci, locus_total, FUN.VALUE = integer(1))
    return(as.integer(sum(loads)))
  }
  
  if (return == "per_locus") {
    loads <- vapply(shared_loci, locus_total, FUN.VALUE = integer(1))
    return(data.frame(locus = shared_loci,
                      eplet_load = as.integer(loads),
                      row.names = NULL, check.names = FALSE))
  }
  
  # pairwise
  if (length(pairwise_locus) != 1L || !is.character(pairwise_locus))
    stop("When return = 'pairwise', provide pairwise_locus as a single character (e.g., 'B').")
  if (!(pairwise_locus %in% shared_loci))
    stop(sprintf("pairwise_locus '%s' is not shared; shared loci: %s",
                 pairwise_locus, paste(shared_loci, collapse = ", ")))
  
  rL <- r_alleles[grep(paste0("^", pairwise_locus, "_"), names(r_alleles))]
  dL <- d_alleles[grep(paste0("^", pairwise_locus, "_"), names(d_alleles))]
  if (length(rL) == 0L || length(dL) == 0L) stop("No alleles found for locus ", pairwise_locus)
  
  mat <- outer(
    rL, dL,
    Vectorize(function(ra, da) pair_count(ra, da))
  )
  dimnames(mat) <- list(recipient = rL, donor = dL)
  mat
}

#' Count the eplets that are foreign in a given direction
#'
#' @description
#' The one place the eplet direction is applied. `"symmetric"` is the size of
#' the symmetric difference, which is the sum of the two one-way counts because
#' the two set differences are disjoint by construction.
#'
#' @param rec_set,don_set Character vectors of eplet names.
#' @param direction `"HvG"`, `"GvH"` or `"symmetric"`.
#'
#' @return A length-1 integer.
#' @keywords internal
#' @noRd
.epletDiff <- function(rec_set, don_set, direction) {
  n <- switch(
    direction,
    HvG = length(setdiff(don_set, rec_set)),
    GvH = length(setdiff(rec_set, don_set)),
    symmetric = length(setdiff(don_set, rec_set)) +
      length(setdiff(rec_set, don_set)),
    stop("Unknown direction '", direction, "'.", call. = FALSE)
  )
  as.integer(n)
}

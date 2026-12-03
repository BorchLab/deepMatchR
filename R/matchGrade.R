#' Antigen and allele match grades
#'
#' @description
#' The "X of N" grade that donor selection actually runs on: 6/6 and 8/8 in
#' solid organ, 8/8, 10/10 and 12/12 in haematopoietic cell transplant. The
#' grade counts matched *slots*; the mismatch counts beside it are directional,
#' because a homozygous recipient against a heterozygous donor is a one-way
#' mismatch and the two directions mean different things clinically.
#'
#' @details
#' ## What is counted
#'
#' Three numbers come back per locus, and they answer different questions.
#'
#' * `matched` counts slots. It is the size of the largest pairing between the
#'   recipient's and the donor's resolved alleles, where each copy can be used
#'   once -- so for every distinct allele it adds the smaller of the two copy
#'   numbers. This is the numerator of the grade.
#' * `mm_hvg` counts the *distinct* donor alleles the recipient does not carry:
#'   the material a recipient immune system can see, which is what matters for
#'   rejection and de novo DSA.
#' * `mm_gvh` is the mirror image, the distinct recipient alleles the donor does
#'   not carry, which is what matters for graft-versus-host disease.
#'
#' The mismatch counts are over distinct alleles, not slots, and that is the
#' whole point of reporting them separately. A recipient typed `A*01:01`,
#' `A*01:01` against a donor typed `A*01:01`, `A*02:01` is the textbook one-way
#' mismatch: `matched` is 1, `mm_hvg` is 1 (the donor's `A*02:01` is foreign to
#' the recipient) and `mm_gvh` is 0 (the recipient carries nothing the donor
#' lacks). Reverse the two and the directions swap. Counting slots in both
#' directions would report 1 either way and lose the distinction.
#'
#' ## DRB3, DRB4 and DRB5
#'
#' These loci are the reason the grade cannot be a column count. Their copy
#' number follows the DRB1 haplotypes and runs 0, 1 or 2, so a fixed
#' denominator is wrong for most people. [copyNumber()] already separates the
#' three states, and this function uses them:
#'
#' * both sides typed and the gene genuinely absent -- nothing to compare, and
#'   under `denominator = "observed"` the locus contributes 0 to both numerator
#'   and denominator rather than a free match;
#' * one side carrying the gene and the other not -- one slot compared, not
#'   matched, and a mismatch in the direction of the side that carries it;
#' * a locus that was never on the panel -- absent from the result entirely,
#'   which is not the same as a locus that was typed and came back empty.
#'
#' ## Choosing a denominator
#'
#' `denominator = "observed"` compares as many slots per locus as the better
#' typed of the two sides has, so an incompletely typed locus lowers the
#' denominator instead of silently scoring as mismatched. `"panel"` fixes two
#' slots per locus, which is the conventional reading of "8/8" and assumes
#' complete two-copy typing at every locus in `loci`; under `"panel"` an
#' untyped locus reads as 0 of 2.
#'
#' ## Level
#'
#' `level = "allele"` compares the alleles themselves, truncated to
#' `at_resolution` fields. The default of two fields is deliberate: a clinical
#' allele-level grade is a two-field grade, and comparing four-field typings
#' verbatim would score `A*02:01:01:01` against `A*02:01:01:02` as a mismatch.
#' `level = "antigen"` compares serologic equivalents via [toSerology()], which
#' is the classic 6/6 kidney grade. An allele with no serologic equivalent
#' cannot be compared at that level; those slots are dropped from the
#' denominator and reported in `uncomparable`.
#'
#' @param x An `hla_pairs` object from [pairHLA()], or a single-sample
#'   `hla_genotype` acting as the recipient.
#' @param donor When `x` is an `hla_genotype`, the donor `hla_genotype`.
#' @param loci Loci to grade. `NULL` (default) uses every locus present in both
#'   sides. Ignored unless `panel` is `"auto"`.
#' @param panel A conventional panel in place of `loci`: `"6"` is A, B and DRB1,
#'   `"8"` adds C, `"10"` adds DQB1 and `"12"` adds DPB1. `"auto"` (default)
#'   defers to `loci`.
#' @param level `"allele"` (default) or `"antigen"`.
#' @param at_resolution Field depth at which two alleles count as the same,
#'   1 to 4. Defaults to 2. `NULL` compares the alleles exactly as typed.
#'   Unused when `level = "antigen"`.
#' @param denominator `"observed"` (default) or `"panel"`.
#' @param return `"summary"` (default), one row per pair, or `"per_locus"`.
#' @param verbose If `TRUE` (default), report the panel being graded.
#' @param ... Unused.
#'
#' @return A data frame. With `return = "summary"`, one row per pair carrying
#'   `matched`, `compared`, `grade` (the printable "7/8"), `mm_hvg`, `mm_gvh`
#'   and `uncomparable`. With `return = "per_locus"`, one row per pair and
#'   locus carrying `n_recipient`, `n_donor`, `matched`, `compared`, `mm_hvg`
#'   and `mm_gvh`.
#'
#' @examples
#' geno <- hlaGeno(data.frame(
#'   sample_id = c("recipient", "donor"),
#'   A_1    = c("A*01:01", "A*01:01"),
#'   A_2    = c("A*01:01", "A*02:01"),
#'   B_1    = c("B*07:02", "B*07:02"),
#'   B_2    = c("B*08:01", "B*08:01"),
#'   DRB1_1 = c("DRB1*03:01", "DRB1*03:01"),
#'   DRB1_2 = c("DRB1*04:01", "DRB1*04:01"),
#'   stringsAsFactors = FALSE
#' ))
#' pairs <- pairHLA(geno, recipient = "recipient", donor = "donor",
#'                  verbose = FALSE)
#'
#' # One-way mismatch at A: the grade is 5 of 6, foreign to the recipient only.
#' matchGrade(pairs, panel = "6", verbose = FALSE)
#'
#' matchGrade(pairs, panel = "6", return = "per_locus", verbose = FALSE)
#'
#' @seealso [matchLoad()] for mismatch load rather than a grade,
#'   [copyNumber()] for the DRB3/4/5 states this builds on.
#' @export
matchGrade <- function(x, ...) {
  UseMethod("matchGrade")
}

# The conventional panels. The numbers are slot counts assuming two copies per
# locus, which is where "6/6" and "12/12" come from.
.GRADE_PANELS <- list(
  "6"  = c("A", "B", "DRB1"),
  "8"  = c("A", "B", "C", "DRB1"),
  "10" = c("A", "B", "C", "DRB1", "DQB1"),
  "12" = c("A", "B", "C", "DRB1", "DQB1", "DPB1")
)

#' @rdname matchGrade
#' @export
matchGrade.hla_pairs <- function(x,
                                 loci = NULL,
                                 panel = c("auto", "6", "8", "10", "12"),
                                 level = c("allele", "antigen"),
                                 at_resolution = 2L,
                                 denominator = c("observed", "panel"),
                                 return = c("summary", "per_locus"),
                                 verbose = TRUE,
                                 ...) {
  panel <- match.arg(panel)
  level <- match.arg(level)
  denominator <- match.arg(denominator)
  return <- match.arg(return)

  if (!identical(panel, "auto")) {
    if (!is.null(loci)) {
      stop("Supply either 'loci' or 'panel', not both: panel = \"", panel,
           "\" already fixes the loci to ",
           paste(.GRADE_PANELS[[panel]], collapse = ", "), ".", call. = FALSE)
    }
    loci <- .GRADE_PANELS[[panel]]
  }

  edges <- x$pairs
  if (nrow(edges) == 0L) {
    return(.emptyGrade(return))
  }

  per_locus <- vector("list", nrow(edges))
  for (i in seq_len(nrow(edges))) {
    sides <- .splitPair(x, i)
    rows <- .gradeOnePair(sides$recipient, sides$donor, loci, level,
                          at_resolution, denominator)
    if (nrow(rows) > 0L) {
      rows <- cbind(
        data.frame(
          pair_id      = edges$pair_id[i],
          recipient_id = edges$recipient_id[i],
          donor_id     = edges$donor_id[i],
          stringsAsFactors = FALSE
        ),
        rows
      )
    }
    per_locus[[i]] <- rows
  }

  out <- do.call(rbind, per_locus)
  if (is.null(out) || nrow(out) == 0L) {
    return(.emptyGrade(return))
  }
  rownames(out) <- NULL

  if (verbose) {
    message("Graded ", length(unique(out$pair_id)),
            if (length(unique(out$pair_id)) == 1L) " pair" else " pairs",
            " at ", level, " level over ",
            paste(unique(out$locus), collapse = ", "), ".")
  }

  if (identical(return, "per_locus")) {
    return(out)
  }
  .summariseGrade(out)
}

#' @rdname matchGrade
#' @export
matchGrade.hla_genotype <- function(x,
                                    donor,
                                    loci = NULL,
                                    panel = c("auto", "6", "8", "10", "12"),
                                    level = c("allele", "antigen"),
                                    at_resolution = 2L,
                                    denominator = c("observed", "panel"),
                                    return = c("summary", "per_locus"),
                                    verbose = TRUE,
                                    ...) {
  if (missing(donor) || !inherits(donor, "hla_genotype")) {
    stop("'donor' must be an hla_genotype object.", call. = FALSE)
  }
  pairs <- pairHLA(x, donor, verbose = FALSE)
  matchGrade(pairs, loci = loci, panel = panel, level = level,
             at_resolution = at_resolution, denominator = denominator,
             return = return, verbose = verbose, ...)
}

#' Grade one recipient against one donor, locus by locus
#'
#' @param rec,don Single-sample `hla_genotype` objects.
#' @param loci Loci to grade, or `NULL` for every locus present in both.
#' @param level `"allele"` or `"antigen"`.
#' @param at_resolution Field depth, or `NULL`.
#' @param denominator `"observed"` or `"panel"`.
#' @return A data frame, one row per locus.
#' @keywords internal
#' @noRd
.gradeOnePair <- function(rec, don, loci, level, at_resolution, denominator) {
  r <- .gradeSets(rec, level, at_resolution)
  d <- .gradeSets(don, level, at_resolution)

  use <- if (is.null(loci)) {
    intersect(names(r$alleles), names(d$alleles))
  } else {
    loci
  }
  use <- unique(use)
  # A locus nobody was typed at never reaches the result: "not on the panel"
  # and "typed, came back empty" are different states and only the second is
  # gradeable. Under denominator = "panel" the caller asked for a fixed
  # denominator, so a requested locus is kept even when neither side has rows.
  if (!identical(denominator, "panel")) {
    use <- use[use %in% union(names(r$alleles), names(d$alleles))]
  }
  if (length(use) == 0L) {
    return(.emptyGrade("per_locus", with_ids = FALSE))
  }

  rows <- lapply(use, function(L) {
    ra <- r$alleles[[L]]
    da <- d$alleles[[L]]
    ra <- if (is.null(ra)) character(0) else ra
    da <- if (is.null(da)) character(0) else da

    matched <- .multisetOverlap(ra, da)
    compared <- if (identical(denominator, "panel")) {
      2L
    } else {
      max(length(ra), length(da))
    }

    data.frame(
      locus        = L,
      n_recipient  = length(ra),
      n_donor      = length(da),
      matched      = matched,
      compared     = as.integer(compared),
      mm_hvg       = length(setdiff(unique(da), unique(ra))),
      mm_gvh       = length(setdiff(unique(ra), unique(da))),
      uncomparable = .lengthOrZero(r$uncomparable[[L]]) +
                     .lengthOrZero(d$uncomparable[[L]]),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

#' The comparable values of one genotype, split by locus
#'
#' @description
#' Returns the values to compare at `level`, keyed by locus, alongside the
#' calls that could not be reduced to a comparable value. `absent` calls are
#' deliberately excluded from the allele sets: a gene that is genuinely not
#' there contributes no copy, which is what makes the DRB3/4/5 copy-number
#' states come out right.
#'
#' @param g A single-sample `hla_genotype`.
#' @param level `"allele"` or `"antigen"`.
#' @param at_resolution Field depth, or `NULL`.
#' @return A list with `alleles` and `uncomparable`, both lists keyed by locus.
#' @keywords internal
#' @noRd
.gradeSets <- function(g, level, at_resolution) {
  dt <- hlaCalls(g)
  if (nrow(dt) == 0L) {
    return(list(alleles = list(), uncomparable = list()))
  }

  value <- ifelse(is.na(dt$allele), dt$allele_raw, dt$allele)
  # "absent" is a confirmed missing gene and "untyped" is a missing result.
  # Neither is a copy, so neither can be matched; both still leave the locus
  # in the result, so a one-sided gene shows up as a mismatch.
  usable <- !(dt$call_type %in% c("absent", "untyped")) &
    !is.na(value) & nzchar(value)

  if (identical(level, "antigen")) {
    value[usable] <- .antigenOf(value[usable])
  } else {
    value[usable] <- .truncateAllele(value[usable], at_resolution)
  }
  # An allele with no serologic equivalent cannot be graded at antigen level.
  comparable <- usable & !is.na(value) & nzchar(value)

  loci <- unique(dt$locus)
  list(
    alleles = lapply(stats::setNames(loci, loci), function(L) {
      value[comparable & dt$locus == L]
    }),
    uncomparable = lapply(stats::setNames(loci, loci), function(L) {
      value[usable & !comparable & dt$locus == L]
    })
  )
}

#' Serologic equivalents, one call per vector rather than per allele
#' @keywords internal
#' @noRd
.antigenOf <- function(alleles) {
  if (length(alleles) == 0L) {
    return(character(0))
  }
  # Only alleles have a serologic equivalent to look up. Anything already
  # serologic -- a legacy typing loaded as an antigen -- is its own answer.
  is_allele <- grepl("*", alleles, fixed = TRUE)
  out <- alleles
  if (any(is_allele)) {
    out[is_allele] <- suppressWarnings(
      toSerology(alleles[is_allele], na_action = "NA")
    )
  }
  out
}

#' Size of the largest pairing between two allele multisets
#'
#' @description
#' Each copy can be used once, so the answer adds the smaller of the two copy
#' numbers for every distinct allele. This is what makes a homozygous side
#' score one matched slot, not two, against a donor carrying one copy.
#'
#' @param a,b Character vectors of comparable allele values.
#' @return A single integer.
#' @keywords internal
#' @noRd
.multisetOverlap <- function(a, b) {
  if (length(a) == 0L || length(b) == 0L) {
    return(0L)
  }
  ta <- table(a)
  tb <- table(b)
  shared <- intersect(names(ta), names(tb))
  if (length(shared) == 0L) {
    return(0L)
  }
  as.integer(sum(pmin(ta[shared], tb[shared])))
}

#' @keywords internal
#' @noRd
.lengthOrZero <- function(x) {
  if (is.null(x)) 0L else length(x)
}

#' Collapse a per-locus grade to one row per pair
#' @keywords internal
#' @noRd
.summariseGrade <- function(per_locus) {
  dt <- data.table::as.data.table(per_locus)
  out <- dt[, list(
    loci         = paste(locus, collapse = ","),
    matched      = sum(matched),
    compared     = sum(compared),
    mm_hvg       = sum(mm_hvg),
    mm_gvh       = sum(mm_gvh),
    uncomparable = sum(uncomparable)
  ), by = c("pair_id", "recipient_id", "donor_id")]

  out[, grade := paste0(matched, "/", compared)]
  data.table::setcolorder(out, c("pair_id", "recipient_id", "donor_id",
                                 "grade", "matched", "compared",
                                 "mm_hvg", "mm_gvh", "uncomparable", "loci"))
  as.data.frame(out)
}

#' @keywords internal
#' @noRd
.emptyGrade <- function(return, with_ids = TRUE) {
  ids <- data.frame(
    pair_id      = character(0),
    recipient_id = character(0),
    donor_id     = character(0),
    stringsAsFactors = FALSE
  )
  if (identical(return, "summary")) {
    return(cbind(ids, data.frame(
      grade = character(0), matched = integer(0), compared = integer(0),
      mm_hvg = integer(0), mm_gvh = integer(0), uncomparable = integer(0),
      loci = character(0), stringsAsFactors = FALSE
    )))
  }
  body <- data.frame(
    locus = character(0), n_recipient = integer(0), n_donor = integer(0),
    matched = integer(0), compared = integer(0), mm_hvg = integer(0),
    mm_gvh = integer(0), uncomparable = integer(0), stringsAsFactors = FALSE
  )
  if (with_ids) cbind(ids, body) else body
}

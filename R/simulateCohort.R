# ---------------------------------------------------------------------------
# Reference material for the simulator. Both tables below are structural facts
# about HLA, not population estimates.
# ---------------------------------------------------------------------------

#' Which secondary DRB gene a DRB1 allele group carries
#'
#' @description
#' The DR haplotype groups. A DRB1 haplotype carries at most one of DRB3,
#' DRB4 or DRB5, and which one is fixed by the DRB1 allele group:
#' DR51 (DRB5) with DRB1*15 and *16, DR52 (DRB3) with DRB1*03, *11, *12, *13
#' and *14, DR53 (DRB4) with DRB1*04, *07 and *09. DRB1*01, *08 and *10
#' haplotypes carry no secondary DRB gene at all.
#'
#' This is why copy number at DRB3/4/5 is 0, 1 or 2 depending on a person's
#' two DRB1 haplotypes, and why "absent" and "not typed" are different
#' statements about those genes.
#'
#' @keywords internal
#' @noRd
.DRB1_SECONDARY <- list(
  DRB5 = c("15", "16"),
  DRB3 = c("03", "11", "12", "13", "14"),
  DRB4 = c("04", "07", "09")
)

.SECONDARY_DRB <- c("DRB3", "DRB4", "DRB5")

#' The allele universe the simulator draws from by default
#'
#' @description
#' Every two-field allele that appears in [deepMatchR_eplets]. Chosen
#' deliberately: a cohort drawn from it is scorable by [calculateEpletLoad()]
#' and [matchLoad()] with no network access, which is the whole point of
#' having a simulator in the package.
#'
#' @param loci Character vector of loci.
#' @return A named list of character vectors, one per locus.
#' @keywords internal
#' @noRd
.alleleUniverse <- function(loci) {
  eplets <- data.table::as.data.table(.pkgData("deepMatchR_eplets"))
  alleles <- unique(as.character(eplets$allele))
  alleles <- alleles[!is.na(alleles) & nzchar(alleles)]
  locus_of <- sub("[*].*$", "", alleles)
  out <- lapply(loci, function(L) sort(alleles[locus_of == L]))
  names(out) <- loci
  out
}

#' Zipf weights over a pool of alleles
#'
#' @description
#' `shape = 0` is uniform; `shape = 1` is Zipf's law, where the commonest
#' allele is twice as frequent as the second and ten times the tenth. Real HLA
#' frequency spectra are skewed like this, which is what makes a simulated
#' cohort share alleles and produce homozygotes at all -- uniform draws over
#' thousands of alleles produce a cohort in which nothing is ever shared and
#' every pair is fully mismatched.
#'
#' @param k Pool size.
#' @param shape Non-negative exponent.
#' @return A probability vector of length `k`.
#' @keywords internal
#' @noRd
.zipfWeights <- function(k, shape) {
  w <- seq_len(k) ^ (-shape)
  w / sum(w)
}

#' Simulate a cohort of in silico HLA genotypes
#'
#' @description
#' Draws `n` individuals by sampling two alleles per locus from a frequency
#' table, independently per copy, which is Hardy-Weinberg sampling: homozygotes
#' appear at the expected rate rather than being inserted by hand.
#'
#' The simulator exists so that the rest of the package can be exercised,
#' taught and tested without a network connection and without patient data.
#' Allele frequencies are the one input it cannot invent responsibly, so there
#' are two modes, and which one you are in matters:
#'
#' @section Default frequencies are structural, not epidemiological:
#' With `frequencies = NULL` the simulator samples a pool of `n_alleles` real
#' alleles per locus and weights them by a Zipf distribution. The result is
#' *structurally* realistic: a skewed frequency spectrum, alleles shared
#' between individuals, homozygotes at the Hardy-Weinberg rate, and -- when
#' DRB3/4/5 are requested -- copy numbers that follow the DR haplotype groups.
#' It is **not** population-realistic. Which alleles come out common is an
#' artifact of the draw, so no allele identity in the output carries any
#' epidemiological meaning. Do not read allele frequencies, risk or
#' match-probability conclusions off a default cohort.
#'
#' For a population-realistic cohort, pass real frequencies in `frequencies`,
#' for example from a published reference set for the population you care
#' about. The simulator then draws from exactly what you gave it.
#'
#' @section DRB3, DRB4 and DRB5:
#' These are not drawn independently. A DRB1 haplotype carries at most one
#' secondary DRB gene, fixed by its allele group (DR51 -> DRB5, DR52 -> DRB3,
#' DR53 -> DRB4, and DRB1*01/*08/*10 carry none), so a person has 0, 1 or 2
#' copies of each. Copies that do not exist are written as the `DRBX*NNNN`
#' absence sentinel, which [hlaCalls()] records as `call_type = "absent"` --
#' a different statement from "not typed". Simulating any of DRB3/4/5
#' therefore requires DRB1 in `loci`.
#'
#' @param n Number of individuals.
#' @param loci Character vector of loci to simulate.
#' @param frequencies Optional allele frequencies. Either a data frame with
#'   columns `locus`, `allele` and (optionally) `freq`, or a named list of
#'   named numeric vectors, one per locus. Frequencies are normalized per
#'   locus and need not sum to 1. When `NULL`, the default draw described
#'   above is used.
#' @param n_alleles Size of the per-locus allele pool for the default draw.
#'   Ignored when `frequencies` is supplied. Small pools make a cohort with a
#'   lot of sharing; large pools make one with almost none.
#' @param shape Zipf exponent for the default draw. `0` is uniform.
#' @param missing_rate Proportion of allele slots to blank out, becoming
#'   `untyped` calls. Useful for testing how a verb handles incomplete typing.
#' @param ambiguity_rate Proportion of allele slots to turn into a
#'   two-candidate ambiguity string, becoming `ambiguity_list` calls. Applied
#'   to slots that survived `missing_rate`.
#' @param return `"genotype"` (default) for an `hla_genotype`, `"data.frame"`
#'   for the wide table, or `"pairs"` for an `hla_pairs` object built by
#'   pairing the individuals off as unrelated recipient-donor pairs.
#' @param seed Optional integer. Set for a reproducible cohort; the caller's
#'   random number state is restored afterwards, so this does not disturb a
#'   surrounding simulation.
#' @param verbose Logical; report what was drawn.
#'
#' @return An `hla_genotype`, a wide `data.frame`, or an `hla_pairs` object.
#'   For the genotype, `provenance$frequencies` holds the table actually drawn
#'   from, so a cohort can be reproduced or extended.
#'
#' @examples
#' # A small cohort, reproducible
#' cohort <- simulateCohort(n = 6, seed = 1, verbose = FALSE)
#' hlaLoci(cohort)
#' hlaSamples(cohort)
#'
#' # Eplet load works on it with no network access, which is the point
#' pairs <- simulateCohort(n = 4, loci = c("A", "B"), seed = 2,
#'                         return = "pairs", verbose = FALSE)
#' matchLoad(pairs, metric = "eplet", verbose = FALSE)
#'
#' # Incomplete typing and ambiguity, for testing how a verb copes
#' messy <- simulateCohort(n = 5, missing_rate = 0.1, ambiguity_rate = 0.1,
#'                         seed = 3, verbose = FALSE)
#' table(hlaCalls(messy)$call_type)
#'
#' # DRB3/4/5 copy number follows the DR haplotype groups: 0, 1 and 2 copies
#' # all occur, and a person can carry two different secondary DRB genes
#' dr <- simulateCohort(n = 6, loci = c("DRB1", "DRB3", "DRB4", "DRB5"),
#'                      seed = 1, verbose = FALSE)
#' copyNumber(dr)
#'
#' # Your own frequencies: the simulator draws from exactly these
#' freq <- data.frame(
#'   locus  = c("A", "A", "B", "B"),
#'   allele = c("A*01:01", "A*02:01", "B*07:02", "B*08:01"),
#'   freq   = c(0.7, 0.3, 0.5, 0.5)
#' )
#' hlaAlleles(simulateCohort(n = 4, loci = c("A", "B"),
#'                           frequencies = freq, seed = 5, verbose = FALSE))
#'
#' @seealso [loadHLA()] to read real typing data, [pairHLA()] to assemble
#'   pairs, [matchLoad()] to score a cohort.
#' @export
simulateCohort <- function(n = 10,
                           loci = c("A", "B", "C", "DRB1", "DQB1"),
                           frequencies = NULL,
                           n_alleles = 20,
                           shape = 1,
                           missing_rate = 0,
                           ambiguity_rate = 0,
                           return = c("genotype", "data.frame", "pairs"),
                           seed = NULL,
                           verbose = TRUE) {
  return <- match.arg(return)

  n <- .assertCount(n, "n", min = 1L)
  n_alleles <- .assertCount(n_alleles, "n_alleles", min = 1L)
  .assertProportion(missing_rate, "missing_rate")
  .assertProportion(ambiguity_rate, "ambiguity_rate")
  if (!is.numeric(shape) || length(shape) != 1L || is.na(shape) || shape < 0) {
    stop("'shape' must be a single non-negative number.", call. = FALSE)
  }
  if (!is.character(loci) || !length(loci)) {
    stop("'loci' must be a non-empty character vector of locus names.",
         call. = FALSE)
  }
  loci <- unique(sub("^HLA[-_]", "", toupper(trimws(loci))))

  secondary <- intersect(loci, .SECONDARY_DRB)
  if (length(secondary) && !"DRB1" %in% loci) {
    stop("Simulating ", paste(secondary, collapse = "/"),
         " needs 'DRB1' in 'loci': their copy number is fixed by the DRB1 ",
         "haplotype group, not drawn independently.", call. = FALSE)
  }
  if (return == "pairs" && n < 2L) {
    stop("'n' must be at least 2 to return pairs.", call. = FALSE)
  }

  if (!is.null(seed)) {
    .withSeed(seed)   # restores the caller's RNG state when this call returns
  }

  freq <- if (is.null(frequencies)) {
    .defaultFrequencies(loci, n_alleles = n_alleles, shape = shape,
                        verbose = verbose)
  } else {
    .normalizeFrequencies(frequencies, loci)
  }

  # --- draw the primary loci, two independent copies each (Hardy-Weinberg) ---
  primary <- setdiff(loci, .SECONDARY_DRB)
  draws <- list()
  for (L in primary) {
    f <- freq[[L]]
    for (copy in seq_len(2L)) {
      draws[[paste0(L, "_", copy)]] <-
        sample(names(f), size = n, replace = TRUE, prob = unname(f))
    }
  }

  # --- derive DRB3/4/5 from the DRB1 haplotypes ---
  for (L in secondary) {
    groups <- .DRB1_SECONDARY[[L]]
    carries <- vapply(seq_len(2L), function(copy) {
      .drb1Group(draws[[paste0("DRB1_", copy)]]) %in% groups
    }, logical(n))
    carries <- matrix(carries, nrow = n)       # keeps shape when n == 1
    n_copies <- rowSums(carries)
    f <- freq[[L]]
    pool <- sample(names(f), size = n * 2L, replace = TRUE, prob = unname(f))
    pool <- matrix(pool, nrow = n)
    for (copy in seq_len(2L)) {
      draws[[paste0(L, "_", copy)]] <- ifelse(n_copies >= copy,
                                              pool[, copy], .DRB_ABSENT)
    }
  }

  df <- as.data.frame(draws, stringsAsFactors = FALSE, check.names = FALSE)
  df <- df[, .simLocusOrder(names(draws), loci), drop = FALSE]

  # --- degrade the typing, if asked ---
  df <- .degradeTyping(df, missing_rate = missing_rate,
                       ambiguity_rate = ambiguity_rate, freq = freq)

  sample_ids <- sprintf("sim%0*d", max(2L, nchar(as.character(n))), seq_len(n))
  df <- cbind(sample_id = sample_ids, df, stringsAsFactors = FALSE)
  rownames(df) <- NULL

  if (verbose) {
    message("Simulated ", n, " individual", if (n == 1L) "" else "s", " at ",
            length(loci), if (length(loci) == 1L) " locus: " else " loci: ",
            paste(loci, collapse = ", "), ".")
  }

  if (return == "data.frame") {
    return(df)
  }

  geno <- .newHlaGenotype(
    data = df,
    loci = .orderLoci(loci),
    typing = list(resolution = 2L, method = "simulated", panel = .orderLoci(loci)),
    provenance = list(
      loader = "simulateCohort",
      source = if (is.null(frequencies)) "default Zipf draw" else "user frequencies",
      created = Sys.time(),
      package_version = as.character(utils::packageVersion("deepMatchR")),
      frequencies = freq,
      seed = seed
    )
  )
  if (return == "genotype") {
    return(geno)
  }

  # --- pairs: hand the individuals off two at a time ---
  n_pairs <- n %/% 2L
  edges <- data.frame(
    pair_id = sprintf("pair%0*d", max(2L, nchar(as.character(n_pairs))),
                      seq_len(n_pairs)),
    recipient_id = sample_ids[seq(1L, by = 2L, length.out = n_pairs)],
    donor_id = sample_ids[seq(2L, by = 2L, length.out = n_pairs)],
    relationship = "unrelated",
    stringsAsFactors = FALSE
  )
  if (verbose && n %% 2L == 1L) {
    message("Odd cohort size: individual ", sample_ids[n],
            " is left unpaired.")
  }
  pairHLA(geno, pairs = edges, verbose = verbose)
}

#' Which DRB1 allele group a call belongs to
#'
#' @param x Character vector of DRB1 allele names.
#' @return Two-digit group strings, `NA` where the input is not a DRB1 allele.
#' @keywords internal
#' @noRd
.drb1Group <- function(x) {
  g <- sub("^DRB1\\*(\\d+).*$", "\\1", x)
  g[g == x] <- NA_character_          # no substitution happened
  sprintf("%02d", suppressWarnings(as.integer(g)))
}

.DRB_ABSENT <- "DRBX*NNNN"

#' Order simulated columns by locus panel, then copy
#' @keywords internal
#' @noRd
.simLocusOrder <- function(cols, loci) {
  locus <- sub("_[0-9]+$", "", cols)
  copy <- as.integer(sub("^.*_([0-9]+)$", "\\1", cols))
  order(match(locus, .orderLoci(loci)), copy)
}

#' Blank out and muddle a proportion of allele slots
#'
#' @description
#' `missing_rate` produces `untyped` calls; `ambiguity_rate` produces
#' two-candidate `ambiguity_list` calls, drawn from the same locus so the
#' candidates are plausible. The absence sentinels are never degraded: a gene
#' known to be absent is a result, not a slot waiting to be filled.
#'
#' @keywords internal
#' @noRd
.degradeTyping <- function(df, missing_rate, ambiguity_rate, freq) {
  if (missing_rate == 0 && ambiguity_rate == 0) {
    return(df)
  }
  for (cn in names(df)) {
    L <- sub("_[0-9]+$", "", cn)
    v <- df[[cn]]
    eligible <- which(v != .DRB_ABSENT)
    if (!length(eligible)) next

    if (missing_rate > 0) {
      hit <- eligible[stats::runif(length(eligible)) < missing_rate]
      v[hit] <- NA_character_
      eligible <- setdiff(eligible, hit)
    }
    if (ambiguity_rate > 0 && length(eligible)) {
      hit <- eligible[stats::runif(length(eligible)) < ambiguity_rate]
      if (length(hit)) {
        pool <- names(freq[[L]])
        others <- vapply(v[hit], function(a) {
          alt <- setdiff(pool, a)
          if (!length(alt)) NA_character_ else sample(alt, 1L)
        }, character(1), USE.NAMES = FALSE)
        keep <- !is.na(others)
        v[hit[keep]] <- paste0(v[hit[keep]], "/", others[keep])
      }
    }
    df[[cn]] <- v
  }
  df
}

#' Build the default per-locus frequency table
#' @keywords internal
#' @noRd
.defaultFrequencies <- function(loci, n_alleles, shape, verbose) {
  universe <- .alleleUniverse(loci)
  empty <- loci[lengths(universe) == 0L]
  if (length(empty)) {
    stop("No alleles are available for ", paste(empty, collapse = ", "),
         ". The default allele universe is drawn from deepMatchR_eplets; ",
         "supply 'frequencies' to simulate a locus it does not cover.",
         call. = FALSE)
  }
  if (verbose) {
    message("Drawing default frequencies: a pool of up to ", n_alleles,
            " alleles per locus, Zipf-weighted at shape ", shape,
            ". Structurally realistic, not population-realistic -- see ",
            "?simulateCohort.")
  }
  out <- lapply(loci, function(L) {
    pool <- .establishedFirst(universe[[L]], n_alleles)
    k <- min(n_alleles, length(pool))
    picked <- sample(pool, size = k)
    stats::setNames(.zipfWeights(k, shape), picked)
  })
  names(out) <- loci
  out
}

#' Validate and normalize a user-supplied frequency table
#' @keywords internal
#' @noRd
.normalizeFrequencies <- function(frequencies, loci) {
  if (is.data.frame(frequencies)) {
    cols <- colnames(frequencies)
    if (!all(c("locus", "allele") %in% cols)) {
      stop("A 'frequencies' data frame needs 'locus' and 'allele' columns",
           if ("freq" %in% cols) "" else " (and optionally 'freq')", ".",
           call. = FALSE)
    }
    f <- if ("freq" %in% cols) as.numeric(frequencies$freq) else
      rep(1, nrow(frequencies))
    split_by <- as.character(frequencies$locus)
    frequencies <- lapply(split(
      stats::setNames(f, as.character(frequencies$allele)), split_by), identity)
  }
  if (!is.list(frequencies) || is.null(names(frequencies))) {
    stop("'frequencies' must be a data frame with 'locus'/'allele' columns, ",
         "or a named list of named numeric vectors.", call. = FALSE)
  }
  names(frequencies) <- sub("^HLA[-_]", "", toupper(trimws(names(frequencies))))

  missing <- setdiff(loci, names(frequencies))
  if (length(missing)) {
    stop("'frequencies' has no entry for ", paste(missing, collapse = ", "),
         ".", call. = FALSE)
  }

  out <- lapply(loci, function(L) {
    v <- frequencies[[L]]
    if (!is.numeric(v) || is.null(names(v)) || !length(v)) {
      stop("The 'frequencies' entry for ", L,
           " must be a non-empty named numeric vector.", call. = FALSE)
    }
    if (anyNA(v) || any(v < 0) || all(v == 0)) {
      stop("The frequencies for ", L,
           " must be non-negative, not missing, and not all zero.",
           call. = FALSE)
    }
    bad <- names(v)[!grepl(paste0("^", L, "\\*"), names(v))]
    if (length(bad)) {
      stop("These alleles are not at locus ", L, ": ",
           paste(utils::head(bad, 5), collapse = ", "),
           if (length(bad) > 5) ", ..." else "", ".", call. = FALSE)
    }
    v / sum(v)
  })
  names(out) <- loci
  out
}

#' Set the seed for the duration of the calling function
#'
#' @description
#' Saves the caller's `.Random.seed` and restores it when the calling frame
#' exits, so a seeded simulation does not shift the random stream of whatever
#' called it. Avoids a dependency on `withr`, which is Suggests.
#'
#' @param seed A single integer.
#' @return `NULL`, invisibly.
#' @keywords internal
#' @noRd
.withSeed <- function(seed, envir = parent.frame()) {
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) {
    stop("'seed' must be a single number, or NULL.", call. = FALSE)
  }
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL

  # The restorer closes over `old`, and the call installed in the caller's
  # on.exit holds the closure object itself rather than its name -- there is
  # no binding for it in that frame to look up.
  restore <- function() {
    if (is.null(old)) {
      suppressWarnings(rm(".Random.seed", envir = globalenv()))
    } else {
      assign(".Random.seed", old, envir = globalenv())
    }
  }
  do.call(on.exit, list(as.call(list(restore)), add = TRUE), envir = envir)

  set.seed(as.integer(seed))
  invisible(NULL)
}

#' Assert a single positive whole number
#' @keywords internal
#' @noRd
.assertCount <- function(x, arg_name, min = 0L) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != as.integer(x) ||
      x < min) {
    stop("'", arg_name, "' must be a single whole number >= ", min, ".",
         call. = FALSE)
  }
  as.integer(x)
}

#' Assert a single proportion in [0, 1]
#' @keywords internal
#' @noRd
.assertProportion <- function(x, arg_name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 0 || x > 1) {
    stop("'", arg_name, "' must be a single number between 0 and 1.",
         call. = FALSE)
  }
  invisible(TRUE)
}

#' Restrict an allele pool to the long-established alleles, when possible
#'
#' @description
#' IMGT assigns allele numbers roughly in order of description, so a short
#' second field marks an allele that has been known and typed for a long time:
#' `A*02:01` rather than `A*02:604`. Drawing the default pool from those makes
#' a simulated cohort legible -- the alleles are ones a reader recognizes --
#' and keeps it inside the range of alleles a real lab would report.
#'
#' This is about which alleles are *plausible to see*, not how frequent any of
#' them is. It makes no frequency claim; see the note in [simulateCohort()].
#' If the restriction leaves too few alleles to fill the requested pool, the
#' full set is used instead.
#'
#' @param pool Character vector of allele names.
#' @param n_alleles Requested pool size.
#' @return `pool`, possibly restricted.
#' @keywords internal
#' @noRd
.establishedFirst <- function(pool, n_alleles) {
  second <- sub("^[^*]*\\*[^:]*:([0-9]+).*$", "\\1", pool)
  short <- nchar(second) <= 2L & second != pool
  if (sum(short) >= n_alleles) pool[short] else pool
}

#' @importFrom ggplot2 %+replace% rel coord_flip element_blank theme scale_fill_manual
#' @importFrom data.table data.table set setorder fifelse rbindlist setcolorder setnames shift uniqueN as.data.table
#' @importFrom utils head read.csv globalVariables data
#' @importFrom tools file_ext R_user_dir
#' @importFrom stats as.formula reorder setNames
NULL

# Quiet R CMD check notes about non-standard evaluation in data.table
if (getRversion() >= "2.15.1") {
 utils::globalVariables(c(
    # data.table special symbols
    ".", ".N", ".I", ".data",
    # SAB/PRA processing columns (utils.R)
    "BeadID", "SpecAbbr", "Specificity", "NormalValue",
    "antigen_vec", "allele_vec", "rid", "position",
    "is_bw", "antigen", "is_cant", "allele", "prev_antigen",
    "allele_locus", "loci_family0", "loci_family", "bw_label",
    "bw46", "mfi_min", "pairs", "Specificity_truncated",
    # AUC calculation columns (calculateAuc.R)
    "count", "subtotal", "positive_count", "percent_positive",
    "pp_max", "loci", "AUC", "norm_AUC", "cut",
    # Eplet columns
    "eplet", "evidence", "creg", "exposition", "reactivity",
    # Package data
    "deepMatchR_eplets",
    # Plotting columns
    "max_val", "sample_date", "highlight", "category",
    "group", "sizing", "positive.bead", "count_above", "count_total",
    "uniqueID",
    # spiDeconvolute columns
    "concordant", "positive", "positiveBeads", "praOnly", "sabOnly",
    "sab_cutoff", "sab_mfi", "sab_reactive", "supportFraction", "totalBeads",
    # Class column for spiDeconvolute
    "class",
    # toSerology columns
    "allele_2f", "serology", "serology_full", "broad", "splits", "ser_locus",
    # matchGrade.R
    "matched", "compared", "mm_hvg", "mm_gvh", "uncomparable", "grade",
    "p_group", "reference_2f", "unambiguous", "possible", "assumed", "expert",
    # updateWmdaData columns
    "locus",
    # calculateMismatchLoad columns
    "mismatch", "recipient", "donor", "r", "d",
    # visualizePeptideBinding columns
    "donor_allele", "recipient_allele", "binding", "binding_rate",
    "n_peptides", "recipient_locus", "mhc_class", "total", "donor_locus",
    "n_recipient_alleles", "ic50"
  ))
}


# Basic theme for all plots
.themeMatchR <- function(base_size = 12,
                         base_family = "sans",
                         grid_lines = "Y",
                         axis_lines = FALSE,
                         legend_position = "right") {
  
  t <- ggplot2::theme_bw(base_size = base_size, base_family = base_family)
  t <- t %+replace%
    ggplot2::theme(
      # Plot titles and caption
      plot.title = ggplot2::element_text(
        size = rel(1.2), hjust = 0, face = "bold",
        margin = ggplot2::margin(b = base_size / 2)
      ),
      plot.subtitle = ggplot2::element_text(
        size = rel(1.0), hjust = 0,
        margin = ggplot2::margin(b = base_size)
      ),
      plot.caption = ggplot2::element_text(
        size = rel(0.8), hjust = 1, color = "grey50",
        margin = ggplot2::margin(t = base_size / 2)
      ),
      
      # Backgrounds and borders
      plot.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.background = ggplot2::element_rect(fill = "white", color = NA),
      panel.border = ggplot2::element_rect(fill = NA, color = "black", linewidth = 0.75),
      
      # Remove all grid lines by default; they will be added back conditionally
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      
      # Axis text, titles, and ticks
      axis.title = ggplot2::element_text(size = rel(1.0)),
      axis.text = ggplot2::element_text(size = rel(0.9), color = "black"),
      axis.ticks = ggplot2::element_line(color = "black", linewidth = 0.5),
      
      # Legend customization
      legend.background = ggplot2::element_blank(),
      legend.key = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(size = rel(0.9), face = "bold"),
      legend.text = ggplot2::element_text(size = rel(0.85)),
      legend.position = legend_position,
      
      # Facet (strip) customization
      strip.background = ggplot2::element_rect(fill = "grey90", color = "black", linewidth = 0.75),
      strip.text = ggplot2::element_text(
        size = rel(1.0), face = "bold", color = "black",
        margin = ggplot2::margin(t = base_size / 4, b = base_size / 4)
      )
    )
  
  # Conditionally add major grid lines based on the 'grid_lines' parameter
  grid_lines <- toupper(grid_lines)
  if (grid_lines %in% c("Y", "XY")) {
    t <- t + ggplot2::theme(panel.grid.major.y = ggplot2::element_line(color = "grey85", linewidth = 0.5))
  }
  if (grid_lines %in% c("X", "XY")) {
    t <- t + ggplot2::theme(panel.grid.major.x = ggplot2::element_line(color = "grey85", linewidth = 0.5))
  }
  
  # Conditionally add axis lines
  if (axis_lines) {
    t <- t + ggplot2::theme(axis.line = ggplot2::element_line(color = "black", linewidth = 0.5))
  }
  
  return(t)
}

# Check if nessecary columns are present in SAB results
.checkSAB <- function(file) {
  if(!all(c("BeadID", "SpecAbbr", "Specificity", "NormalValue") %in% colnames(file))) {
    stop("Please ensure the SAB file includes the 'BeadID', 'SpecAbbr', 'Specificity', 'NormalValue'")
  }
}

# Loading csv or xls/xlsx data
.loadData <- function(file_path) {
  # Ensure the file exists
  if (!file.exists(file_path)) {
    stop("The specified file does not exist.")
  }
  
  # Extract file extension
  file_ext <- tools::file_ext(file_path)
  
  # Load the appropriate library
  if (file_ext == "csv") {
    return(read.csv(file_path, stringsAsFactors = FALSE))
  } else if (file_ext %in% c("xls", "xlsx")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Reading '", file_ext, "' files needs the 'readxl' package. ",
           "Install it with: install.packages('readxl'), or save the file ",
           "as .csv.", call. = FALSE)
    }
    return(readxl::read_excel(file_path))
  } else {
    stop("Unsupported file format. Please provide a .csv, .xls, or .xlsx file.")
  }
}

.strExtract <- function(string, pattern) {
  # regexpr finds the match position and length
  match_info <- regexpr(pattern, string)
  
  # Extract the substring using the start position and length
  # substr preserves vector length, returning "" for non-matches (where match_info is -1)
  extracted <- substr(
    string,
    match_info,
    match_info + attr(match_info, "match.length") - 1
  )
  
  # Replace the empty strings from non-matches with NA
  ifelse(extracted == "", NA_character_, extracted)
}

#Pulling a color palette for visualizations
#' @importFrom grDevices hcl.colors
#' @keywords internal
.colorizer <- function(palette = "spectral", 
                       n= NULL) {
  colors <- hcl.colors(n=n, palette = palette, fixup = TRUE)
  return(colors)
}

.processSAB <- function(result0) {
  dt <- data.table::as.data.table(result0)

  # Ensure we only have the columns we need
  dt <- dt[, .(BeadID, SpecAbbr, Specificity, NormalValue)]

  # Keep only the first occurrence of each Specificity
  dt <- unique(dt, by = "Specificity")

  # Extract information using string patterns
  dt[, antigen := .strExtract(SpecAbbr, '[ABCDRQP][[:alnum:]]+')]
  dt[, bw46 := .strExtract(SpecAbbr, 'Bw[46]')]
  dt[, Specificity_truncated := .strExtract(Specificity, '[ABCD][^ ()]*[0-9]')]

  # Split the allele strings
  dt[, allele := strsplit(gsub(",-,", "_", Specificity_truncated, fixed = TRUE), "_")]

  # Remove columns that are no longer needed
  dt[, c("SpecAbbr", "Specificity", "Specificity_truncated") := NULL]

  # Unnest the allele list column
  dt <- dt[, .(allele = unlist(allele)), by = .(BeadID, antigen, bw46, NormalValue)]

  # Extract locus from allele
  dt[, loci := sub("\\*.*", "", allele)]

  # Calculate the minimum MFI for each allele
  dt[, mfi_min := min(NormalValue), by = allele]

  # Order the results
  data.table::setorder(dt, allele, -NormalValue)

  # Remove rows with no allele
  dt <- dt[!is.na(allele)]

  # Set the final column order
  data.table::setcolorder(dt, c("BeadID", "antigen", "bw46", "allele", "NormalValue", "loci", "mfi_min"))

  # Return as a data.frame to maintain compatibility with other functions
  return(as.data.frame(dt))
}

# Helper function to replicate stringr::str_pad(side = "right")
.padRightBase <- function(vec, len, pad = "-") {
  pad_lengths <- pmax(0, len - nchar(vec))
  padding <- vapply(pad_lengths, function(n) paste(rep(pad, n), collapse = ""),
                    character(1), USE.NAMES = FALSE)
  paste0(vec, padding)
}

#' @importFrom data.table as.data.table `:=`
.processPRA <- function(result0, class = "I") {
  
  #Remove Empty Cells
  result0 <- result0[!result0$SpecAbbr == "",]
  
  # --- Split incoming table into Class I vs II based on first SpecAbbr token ---
  Spec.pattern <- do.call(rbind, strsplit(result0$SpecAbbr, ",", fixed = TRUE))
  classI.pos   <- grep("A", Spec.pattern[, 1])  # "A" for HLA-A at first slot
  
  if (class == "I") {
    result <- result0[classI.pos, ]
    string.pattern <- "--------"    # original placeholder for Class I
  } else {
    result <- result0[-classI.pos, ]
    string.pattern <- "------------" # original placeholder for Class II
  }
  
  # --- Expand rows into positions, padding with class-specific placeholder ---
  dt <- as.data.table(result)[, .(BeadID, SpecAbbr, Specificity, NormalValue)]
  dt[, antigen_vec := strsplit(SpecAbbr, ",", fixed = TRUE)]
  dt[, allele_vec  := strsplit(Specificity, ",", fixed = TRUE)]
  dt[, rid := .I]  # stable row id per bead
  
  expanded <- dt[, {
    ant <- trimws(antigen_vec[[1]])
    all <- trimws(allele_vec[[1]])
    max_len <- max(length(ant), length(all))
    if (length(ant) < max_len) ant <- c(ant, rep(string.pattern, max_len - length(ant)))
    if (length(all) < max_len) all <- c(all, rep(string.pattern, max_len - length(all)))
    
    # If antigen is a literal "-", mark BOTH sides as placeholder so the row drops later
    idx_dash <- ant == "-"
    if (any(idx_dash)) {
      ant[idx_dash] <- string.pattern
      all[idx_dash] <- string.pattern
    }
    
    data.table(position = seq_len(max_len),
               antigen  = ant,
               allele   = all)
  }, by = .(BeadID, NormalValue, rid)]
  
  # --- Class-specific position rules (mirror original dplyr logic) ---
  if (class != "I") {
    dup <- expanded[position >= 5][, position := position + 2]
    expanded[position %in% c(7, 8), position := position + 4]
    expanded <- rbindlist(list(expanded, dup), use.names = TRUE)
  } else {
    expanded[position > 4, position := position - 2]
  }
  
  # --- Class I only: move C* alleles from Bw rows onto C antigen rows (by order), then clear Bw alleles
  if (class == "I") {
    expanded[, is_bw := grepl("^Bw[46]$", antigen)]
    expanded[, is_cant := grepl("^(Cw|C)", antigen)]
    
    expanded[, {
      # indexes local to this group
      rows <- .I
      bw_idx <- which(is_bw & grepl("^C\\*", allele))
      c_idx  <- which(is_cant & allele == string.pattern)
      if (length(bw_idx) && length(c_idx)) {
        bw_idx <- bw_idx[order(position[bw_idx])]
        c_idx  <- c_idx[order(position[c_idx])]
        k <- min(length(bw_idx), length(c_idx))
        # move alleles from Bw -> C; clear Bw alleles
        set(expanded, i = rows[c_idx[seq_len(k)]], j = "allele", value = expanded$allele[rows[bw_idx[seq_len(k)]]])
        set(expanded, i = rows[bw_idx[seq_len(k)]], j = "allele", value = string.pattern)
      }
      NULL
    }, by = .(BeadID, rid)]
  }
  
  # --- Impute antigen ONLY when placeholder is present (not "-") ---
  setorder(expanded, BeadID, rid, position)
  expanded[, prev_antigen := shift(antigen), by = .(BeadID, rid)]
  expanded[antigen == string.pattern & allele != string.pattern, antigen := prev_antigen]
  expanded[, prev_antigen := NULL]
  
  # --- Keep valid rows; strip hyphens and trim; keep rid to help synthesize BW later ---
  out <- expanded[
    antigen != string.pattern & allele != string.pattern &
      antigen != "-" & allele != "-" &
      antigen != ""  & allele != "",
    .(BeadID,
      rid,
      antigen = trimws(gsub("-", "", antigen)),
      allele  = trimws(gsub("-", "", allele)),
      NormalValue)
  ]
  
  # --- Locus annotations ---
  out[, allele_locus := sub("\\*.*", "", allele)]                # e.g., DRB1, DQA1, B, C, etc.
  out[, loci_family0 := toupper(sub("[0-9].*", "", antigen))]    # e.g., DR, DQ, DP, A, B, Cw, Bw...
  # normalize "CW" -> "C", keep "BW" as "BW"
  out[, loci_family := fifelse(loci_family0 == "CW", "C", loci_family0)]
  out[, loci_family0 := NULL]
  
  # --- Class II guard-rails + DR5 mapping ---
  if (class != "I") {
    # Map DR52/DR53 (DRB3/4/5) into DR5 family
    is_dr5_antigen <- grepl("^DR(51|52|53)$", toupper(out[,antigen])) | grepl("^DR5(1|2|3)$", toupper(out[,antigen]))
    is_dr5_allele  <- grepl("^DRB[345]$", out[,allele_locus])
    out[is_dr5_antigen | is_dr5_allele, loci_family := "DR5"]
    
    # Guard-rails
    out[loci_family == "DQ"  & !grepl("^(DQA1|DQB1)$", allele_locus),
        c("allele","allele_locus") := .(NA_character_, NA_character_)]
    out[loci_family == "DP"  & !grepl("^(DPA1|DPB1)$", allele_locus),
        c("allele","allele_locus") := .(NA_character_, NA_character_)]
    out[loci_family %in% c("DR","DR5") & !grepl("^DRB", allele_locus),
        c("allele","allele_locus") := .(NA_character_, NA_character_)]
    out <- out[!is.na(allele) & allele != ""]
  }
  
  # --- BW synthesis for Class I ---
  if (class == "I") {
    # Collect Bw labels present per bead from expanded (post-shift)
    bw_map <- unique(expanded[grepl("^Bw[46]$", antigen), .(BeadID, rid, bw_label = antigen)])
    # Remove vendor Bw rows (they had their C* alleles already moved off)
    out <- out[!grepl("^Bw[46]$", antigen)]
    # For each bead/rid with a Bw label, add a clean BW row (do not touch A/B/C)
    if (nrow(bw_map)) {
      # Build one BW row per label using the bead's NormalValue (take max per bead/rid for safety)
      nv_map <- out[, .(NormalValue = max(NormalValue, na.rm = TRUE)), by = .(BeadID, rid)]
      bw_synth <- merge(bw_map, nv_map, by = c("BeadID","rid"), all.x = TRUE)
      bw_synth[, `:=`(
        antigen      = bw_label,       # "Bw4" / "Bw6"
        allele       = bw_label,       # simple label for plotting
        allele_locus = "BW",
        loci_family  = "BW",
        bw46         = bw_label
      )]
      bw_synth <- bw_synth[, .(BeadID, rid, antigen, allele, NormalValue, allele_locus, loci_family, bw46)]
      # rbind to out (align columns)
      missing_cols <- setdiff(names(out), names(bw_synth))
      if (length(missing_cols)) bw_synth[, (missing_cols) := NA]
      out <- rbindlist(list(out, bw_synth), use.names = TRUE, fill = TRUE)
    }
  }
  
  # --- Metrics ---
  out[, bw46 := fifelse(grepl("^Bw[46]$", antigen), antigen, NA_character_)]
  out[, mfi_min := min(NormalValue, na.rm = TRUE), by = allele]
  
  # --- Pairs assignment ---
  if (class == "I") {
    setorder(out, BeadID, loci_family, antigen, allele)
    out[, pairs := rep(c(1, 2), length.out = .N), by = .(BeadID, loci_family)]
  } else {
    setorder(out, BeadID, loci_family, antigen, allele_locus)
    out[, pairs := as.integer(factor(antigen, levels = unique(antigen))), by = .(BeadID, loci_family)]
  }
  
  # De-dup like dplyr::distinct(BeadID, antigen, allele, .keep_all = TRUE)
  out <- unique(out, by = c("BeadID", "antigen", "allele"))
  
  # Final column order; drop helper 'rid'
  setcolorder(out, c("BeadID","antigen","bw46","allele","allele_locus","loci_family","NormalValue","mfi_min","pairs","rid"))
  out[, rid := NULL]
  return(as.data.frame(out))
}


# Base R trapezoidal integration (fallback for pracma::trapz)
.trapz <- function(x, y) {
  if (!is.numeric(x) || !is.numeric(y)) stop("x and y must be numeric")
  if (length(x) != length(y)) stop("x and y must have same length")
  n <- length(x)
  if (n < 2) return(0)
  sum(diff(x) * (y[-n] + y[-1]) / 2)
}

.alphanumericalSort <- function(x, ignore.case = TRUE) {
  if (!is.character(x)) {
    message("Input 'x' is not a character vector. Attempting to convert.")
    x <- as.character(x)
  }
  unique_elements <- unique(x)
  alpha_part <- gsub("[0-9]+", "", unique_elements, perl = TRUE)
  if (ignore.case) {
    alpha_part <- tolower(alpha_part)
  }
  numeric_part <- suppressWarnings(as.numeric(gsub("[^0-9]", "", unique_elements)))
  sorted_levels <- unique_elements[
    order(alpha_part, numeric_part)
  ]
  
  return(sorted_levels)
}
#' Assert that a genotype object holds exactly one sample
#'
#' @description
#' Several pairwise functions (`calculateMismatchLoad()`, `calculateEpletLoad()`,
#' `calculatePeptideBindingLoad()`) analyze a single donor-recipient pair and read
#' only the first row of the genotype data. Passing a multi-sample genotype would
#' silently return a result computed from the first individual alone. This helper
#' turns that into an explicit error.
#'
#' Kept as a standalone function rather than folded into [validateHlaGeno()],
#' because the test suite mocks `validateHlaGeno` away in several files and any
#' check placed inside it would not execute there.
#'
#' @param x An object; only `hla_genotype` objects are checked.
#' @param arg_name Name of the calling argument, used in the error message.
#'
#' @return Invisibly `TRUE`, or throws an error.
#' @keywords internal
#' @noRd
.assertSingleSample <- function(x, arg_name = "genotype") {
  if (!inherits(x, "hla_genotype")) {
    return(invisible(TRUE))
  }
  if (!is.data.frame(x$data)) {
    return(invisible(TRUE))
  }
  n <- nrow(x$data)
  if (n > 1L) {
    stop("'", arg_name, "' contains ", n, " samples. This function compares a single ",
         "donor-recipient pair and would otherwise use only the first row. Subset to ",
         "one sample before calling.", call. = FALSE)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------------------
# Allele column identification
#
# Three mutually inconsistent schemes existed for locating allele columns in a
# wide genotype data frame:
#   * grep("^(A|B|C)_")              in calculateMismatchLoad() / calculateEpletLoad()
#   * seq_len(ncol(df))              the "all columns" branch of both of the above
#   * grep("^[A-Z]+[0-9]*_[12]$")    in .toSerologyGenotype()
# They disagreed on DRB3/4/5, on the `A_ser_1` columns that toSerology() itself
# adds, and on non-allele metadata columns such as `sample_id`. The helpers
# below are the single shared implementation.
# ---------------------------------------------------------------------------

#' Known HLA loci recognized in wide-format column names
#'
#' @keywords internal
#' @noRd
.HLA_LOCI <- c(
  # classical class I
  "A", "B", "C",
  # non-classical class I
  "E", "F", "G",
  # class II
  "DRA", paste0("DRB", seq_len(9)),
  "DQA1", "DQA2", "DQB1", "DQB2",
  "DPA1", "DPA2", "DPB1", "DPB2",
  "DMA", "DMB", "DOA", "DOB",
  # MHC class I chain-related
  "MICA", "MICB"
)

#' Regular expression matching an allele column in a wide genotype data frame
#'
#' @description
#' Matches `<locus>_<copy>`, optionally prefixed with `HLA-` or `HLA_`, where
#' `<locus>` is one of [.HLA_LOCI] and `<copy>` is one or more digits. Anchored at
#' both ends, so `sample_id` and the `A_ser_1` serology columns added by
#' [toSerology()] are both correctly excluded.
#'
#' @keywords internal
#' @noRd
.locusRegex <- function() {
  paste0("^(HLA[-_])?(", paste(.HLA_LOCI, collapse = "|"), ")_[0-9]+$")
}

#' Test whether column names are allele columns
#'
#' @param cols Character vector of column names.
#' @return Logical vector the same length as `cols`.
#' @keywords internal
#' @noRd
.isLocusColumn <- function(cols) {
  grepl(.locusRegex(), cols)
}

#' Extract the locus from allele column names
#'
#' @param cols Character vector of column names.
#' @return Character vector of locus names, `NA` where `cols` is not an allele
#'   column.
#' @keywords internal
#' @noRd
.locusOf <- function(cols) {
  out <- rep(NA_character_, length(cols))
  hit <- .isLocusColumn(cols)
  if (any(hit)) {
    stripped <- sub("^HLA[-_]", "", cols[hit])
    out[hit] <- sub("_[0-9]+$", "", stripped)
  }
  out
}

#' Locate allele columns in a wide genotype data frame
#'
#' @param df A wide data frame of HLA calls.
#' @param loci Optional character vector of loci to restrict to. `NULL` returns
#'   every allele column.
#' @param value If `TRUE` return column names, otherwise integer indices.
#' @return Column names or indices, in the order they appear in `df`.
#' @keywords internal
#' @noRd
.alleleCols <- function(df, loci = NULL, value = FALSE) {
  cols <- colnames(df)
  keep <- .isLocusColumn(cols)
  if (!is.null(loci)) {
    keep <- keep & (.locusOf(cols) %in% loci)
  }
  if (value) cols[keep] else which(keep)
}

#' Loci present in a wide genotype data frame
#'
#' @description
#' Replacement for `unique(sub("_.*", "", colnames(df)))`, which mis-reads any
#' non-allele column: a `sample_id` column yields a spurious locus named
#' `"sample"`.
#'
#' @param df A wide data frame of HLA calls.
#' @return Character vector of unique loci, in column order.
#' @keywords internal
#' @noRd
.lociFromWide <- function(df) {
  unique(stats::na.omit(.locusOf(colnames(df))))
}

#' Locate an allele in IMGT/HLA FASTA sequence names
#'
#' @description
#' IMGT/HLA FASTA headers have the form
#' `"HLA:HLA00001 A*01:01:01:01 365 bp"`, and [immReferent::getIMGT()] returns
#' them verbatim as the names of the sequence set. Matching the allele as a plain
#' substring of the whole header is wrong in several ways: it also matches the
#' accession and the length field (so `"365"` and `"HLA00001"` both "find" an
#' allele), it ignores field boundaries (so `"A*02:1"` matches `A*02:10`), and it
#' ignores expression suffixes (so `"A*01:01:01:02"` matches the null allele
#' `A*01:01:01:02N`, whose sequence is truncated to 200 aa rather than 365).
#'
#' This helper matches against the allele field only, and only at field
#' boundaries.
#'
#' @details
#' Resolution order:
#' \enumerate{
#'   \item an exact match on the allele field;
#'   \item otherwise a higher-resolution extension of the query, i.e. the query
#'     followed by `":"`. Among those, alleles carrying an expression suffix
#'     (`N`, `Q`, `L`, `S`, `A`, `C`) are deprioritized, because null and
#'     low-expression alleles have truncated sequences and should never be
#'     returned for a query that did not name them.
#' }
#'
#' @param allele_name Allele string, e.g. `"A*01:01"`.
#' @param seq_names Character vector of IMGT FASTA header lines.
#'
#' @return Integer index into `seq_names`, or `NA_integer_` if nothing matched.
#' @keywords internal
#' @noRd
.matchAlleleIndex <- function(allele_name, seq_names) {
  if (length(seq_names) == 0L) {
    return(NA_integer_)
  }
  hdr_allele <- .imgtHeaderAllele(seq_names)

  exact <- which(hdr_allele == allele_name)
  if (length(exact) > 0L) {
    return(exact[1L])
  }

  ext <- which(startsWith(hdr_allele, paste0(allele_name, ":")))
  if (length(ext) == 0L) {
    return(NA_integer_)
  }
  # prefer fully expressed alleles over null / low-expression ones
  plain <- ext[!grepl("[A-Z]$", hdr_allele[ext])]
  if (length(plain) > 0L) {
    return(plain[1L])
  }
  ext[1L]
}

#' Extract the allele field from IMGT/HLA FASTA headers
#'
#' @param seq_names Character vector of IMGT FASTA header lines, e.g.
#'   `"HLA:HLA00001 A*01:01:01:01 365 bp"`.
#' @return Character vector of allele strings, e.g. `"A*01:01:01:01"`.
#' @keywords internal
#' @noRd
.imgtHeaderAllele <- function(seq_names) {
  # second whitespace-delimited field; headers without one fall back to the
  # whole string so that an already-bare allele name still matches
  sub("^[^[:space:]]+[[:space:]]+([^[:space:]]+).*$", "\\1", seq_names)
}

#' Null-coalescing operator
#'
#' @description
#' Returns `y` when `x` is `NULL` or empty, otherwise `x`.
#'
#' Defined here rather than relied upon from base R: `%||%` was only added to
#' base in R 4.4.0, while this package declares `R (>= 4.1.0)`. It was already
#' used in `R/basilisk.R` without a definition, which would fail on R 4.1-4.3.
#'
#' @param x,y Values; `y` is the fallback.
#' @return `x` or `y`.
#' @keywords internal
#' @noRd
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

#' Truncate an allele string to a number of fields
#'
#' @description
#' `"A*01:01:01:01"` at two fields is `"A*01:01"`. A value that is not an
#' allele -- a serologic antigen, an absence sentinel, `NA` -- is returned
#' unchanged, so this can be applied to a whole column without first
#' partitioning it by call type.
#'
#' Expression suffixes are dropped along with the fields they sit on, which is
#' the point: `A*24:02:01:02L` and `A*24:02` are the same call at two fields,
#' and a comparison at that depth must treat them as equal.
#'
#' @param x Character vector of allele strings.
#' @param fields Integer, 1 to 4. `NULL` returns `x` unchanged.
#'
#' @return A character vector the same length as `x`.
#' @keywords internal
#' @noRd
.truncateAllele <- function(x, fields = NULL) {
  if (is.null(fields)) {
    return(x)
  }
  fields <- as.integer(fields)
  if (length(fields) != 1L || is.na(fields) || fields < 1L || fields > 4L) {
    stop("'at_resolution' must be a single integer between 1 and 4.",
         call. = FALSE)
  }
  # Truncate each DISTINCT value once and index back. Truncation depends only
  # on the string, and the callers pass columns with far fewer distinct
  # alleles than rows: the eplet registry is 680,000 rows over 22,000 alleles,
  # where per-row parsing took 20 seconds and this takes under one.
  uniq <- unique(x)
  cut <- vapply(uniq, function(a) {
    if (is.na(a) || !nzchar(a)) {
      return(a)
    }
    p <- .parseAllele(a)
    if (is.null(p) || p$n_fields <= fields) {
      return(a)
    }
    paste0(p$locus, "*", paste(p$digits[seq_len(fields)], collapse = ":"))
  }, character(1), USE.NAMES = FALSE)
  cut[match(x, uniq)]
}

#' Parse an HLA allele string
#'
#' @description
#' The package-wide allele parser. It was written for [toSerology()] and lived
#' there, but `callsSchema.R`, `glstring.R` and `fromSerology.R` all depend on
#' it, so it belongs with the other shared helpers. No alias is left behind:
#' the name is internal and every caller resolves it in this namespace.
#'
#' Returns `NULL` for anything without a `*`, which is how a serologic antigen
#' is told apart from an allele throughout the package.
#'
#' @keywords internal
#' @noRd
.parseAllele <- function(allele) {
  allele <- trimws(allele)

  # Handle format: A*01:01 or A*01:01:01 or A*01:01:01:01
  if (!grepl("\\*", allele)) {
    return(NULL)
  }

  parts <- strsplit(allele, "\\*")[[1]]
  if (length(parts) != 2) {
    return(NULL)
  }

  locus <- parts[1]
  fields <- parts[2]

  # Extract two-field (first two colon-separated fields)
  field_parts <- strsplit(fields, ":")[[1]]
  if (length(field_parts) < 1) {
    return(NULL)
  }

  # Handle P-group notation (e.g., "01:01P")
  if (length(field_parts) >= 2) {
    allele_2f <- paste(field_parts[seq_len(2)], collapse = ":")
  } else {
    # Single field (e.g., just "01")
    allele_2f <- field_parts[1]
  }

  # Split any trailing letters off the final field. IMGT uses "P" and "G" to mark
  # P-group and G-group designations, and N/Q/L/S/A/C as expression suffixes; the
  # two mean different things and must not be conflated. A final field that is all
  # letters (e.g. the "AB" of an NMDP code "A*01:AB") is neither.
  last <- field_parts[length(field_parts)]
  m <- regmatches(last, regexec("^([0-9]+)([A-Za-z]*)$", last))[[1]]
  tail_letters <- if (length(m) == 3L) m[3] else ""
  group <- NA_character_
  suffix <- NA_character_
  if (nzchar(tail_letters)) {
    if (toupper(tail_letters) %in% c("P", "G")) {
      group <- toupper(tail_letters)
    } else {
      suffix <- tail_letters
    }
  }
  digits <- field_parts
  if (length(m) == 3L) {
    digits[length(digits)] <- m[2]
  }

  list(
    locus     = locus,
    allele_2f = allele_2f,
    fields    = field_parts,
    n_fields  = length(field_parts),
    digits    = digits,
    suffix    = suffix,
    group     = group
  )
}


# Session cache for datasets loaded out of data/. With LazyData on, each
# dataset was bound once in the namespace and every reference was free. With it
# off, utils::data() re-reads the .rda on every call, and deepMatchR_eplets is
# 683,612 rows -- reloading it per call to calculateEpletLoad(),
# quantifyEpletMismatch(), plotEplets(), calculateAUC() and simulateCohort()
# turns a free lookup into disk I/O. The dataset is loaded at most once per
# session instead.
.dataEnv <- new.env(parent = emptyenv())

#' Load a dataset shipped in `data/`
#'
#' `LazyData` is off, as Bioconductor asks, so the datasets in `data/` are not
#' bound in the package namespace and a bare `deepMatchR_eplets` or a
#' `deepMatchR::deepMatchR_eplets` would not resolve. This looks in the session
#' cache, then in the namespace -- which is where the object lives if a
#' lazy-load database is present -- and falls back to reading it from `data/`.
#'
#' The returned object is the cached one, so callers must not modify it in
#' place. Every current caller wraps it in `data.table::as.data.table()`, which
#' copies a data.frame; a caller handed a `data.table` should `copy()` it.
#'
#' @param name Name of the dataset, e.g. `"deepMatchR_eplets"`.
#' @return The dataset.
#' @keywords internal
#' @noRd
.pkgData <- function(name) {
  hit <- get0(name, envir = .dataEnv, ifnotfound = NULL)
  if (!is.null(hit)) {
    return(hit)
  }
  obj <- tryCatch(
    get0(name, envir = asNamespace("deepMatchR"), ifnotfound = NULL),
    error = function(e) NULL
  )
  if (is.null(obj)) {
    env <- new.env(parent = emptyenv())
    ok <- tryCatch({
      utils::data(list = name, package = "deepMatchR", envir = env)
      TRUE
    }, error = function(e) FALSE)
    obj <- if (ok) get0(name, envir = env, ifnotfound = NULL) else NULL
  }
  if (is.null(obj)) {
    stop("Dataset '", name, "' could not be loaded. The package data may not ",
         "be installed correctly.", call. = FALSE)
  }
  assign(name, obj, envir = .dataEnv)
  obj
}

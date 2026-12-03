# Build the bundled HLA-DPB1 T-cell-epitope group table.
#
# Source: IPD-IMGT/HLA, tce/dpb_tce.csv in the ANHIG/IMGTHLA repository. That
# file is the reference assignment -- the groups are not derivable from the
# allele name or from the sequence by any rule in the public literature, so
# they are read from IPD and never inferred here.
#
# The file carries three assignment columns. Version 1 is sunsetted and is
# empty in the current release. Version 2 and version 3 agree on the group
# number except for a single allele that version 2 writes as "2a" and version
# 3 resolves to 2, so the group is taken from version 3, which also carries
# the core / non-core annotation on group 3.
#
# Null alleles (an "N" expression suffix) have no protein and are assigned 0.
# They are dropped here: dpb1TCE() recognises a non-expressed allele from its
# suffix, which keeps working for null alleles added after this snapshot.
#
# Run from the package root:
#   source("data-raw/build-dpb1-tce.R")

library(data.table)

TCE_URL <- "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/tce/dpb_tce.csv"

message("Downloading: ", TCE_URL)
raw <- readLines(TCE_URL, warn = FALSE)

# The header comments carry the IPD release the file was cut from.
header <- grep("^#", raw, value = TRUE)
version <- sub("^#\\s*version:\\s*IPD-IMGT/HLA\\s*", "",
               grep("^#\\s*version:", header, value = TRUE)[1L])
file_date <- sub("^#\\s*date:\\s*", "",
                 grep("^#\\s*date:", header, value = TRUE)[1L])
message("  IPD-IMGT/HLA release: ", version, " (", file_date, ")")

dt <- data.table::fread(text = paste(raw[!grepl("^#", raw)], collapse = "\n"),
                        colClasses = "character", na.strings = "")

stopifnot(all(c("Allele", "Protein", "V3_Assignment") %in% names(dt)))

# Drop the null alleles: Protein is "NA" and the assignment is 0.
dt <- dt[!is.na(Protein) & Protein != "NA"]

# V3 is "1", "2", "3 (core)" or "3 (non-core)".
dt[, tce_group := as.integer(sub("^([0-9]+).*$", "\\1", V3_Assignment))]
dt[, core := NA_character_]
dt[grepl("\\(core\\)", V3_Assignment), core := "core"]
dt[grepl("\\(non-core\\)", V3_Assignment), core := "non-core"]

stopifnot(!anyNA(dt$tce_group))
stopifnot(all(dt$tce_group %in% 1:3))
# Core / non-core is a group 3 annotation only.
stopifnot(all(is.na(dt$core[dt$tce_group != 3L])))
stopifnot(!anyNA(dt$core[dt$tce_group == 3L]))

# The assignment is constant within a two-field protein, which is what makes a
# protein-level table lossless. Check rather than assume.
per_protein <- unique(dt[, .(Protein, tce_group, core)])
stopifnot(!anyDuplicated(per_protein$Protein))

deepMatchR_dpb1_tce <- data.table::data.table(
  allele = per_protein$Protein,
  tce_group = per_protein$tce_group,
  core = per_protein$core
)
data.table::setorder(deepMatchR_dpb1_tce, allele)
data.table::setkey(deepMatchR_dpb1_tce, allele)

attr(deepMatchR_dpb1_tce, "imgt_version") <- version
attr(deepMatchR_dpb1_tce, "source_date") <- file_date

message("  ", nrow(deepMatchR_dpb1_tce), " proteins; group counts:")
print(table(deepMatchR_dpb1_tce$tce_group, deepMatchR_dpb1_tce$core,
            useNA = "ifany"))

if (!dir.exists("data")) dir.create("data")
save(deepMatchR_dpb1_tce, file = "data/deepMatchR_dpb1_tce.rda", compress = "xz")
message("Done! Created data/deepMatchR_dpb1_tce.rda")

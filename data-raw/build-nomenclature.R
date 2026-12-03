# data-raw/build-nomenclature.R
#
# Builds the three nomenclature tables that back hlaResolution(),
# validateAllele(), toPGroup() and toGGroup():
#
#   deepMatchR_wmda_groups   allele -> P-group / G-group membership
#   deepMatchR_wmda_alleles  every currently valid allele name
#   deepMatchR_wmda_deleted  every withdrawn name, its replacement and why
#
# All three come from the same IPD-IMGT/HLA wmda directory that
# updateWmdaData() already reads, so a user who refreshes gets newer copies of
# these alongside the serology tables. The bundled snapshots are the offline
# fallback, not the authority.
#
# hla_nom_p.txt and hla_nom_g.txt share one format:
#
#   A*;01:01:01:01/01:01:01:02N/.../01:01:533;01:01:01G
#   A*;01:01:02;
#
# field 1 is the locus, field 2 is a "/"-separated member list, field 3 is the
# group name. A row whose third field is empty is an allele that belongs to no
# group -- it is its own protein, or its own nucleotide sequence -- and is
# dropped, because "no group" is the absence of a row, not a group named "".
#
# hla_nom.txt is the allele history:
#
#   Locus;Allele;DateAssigned;DateDeleted;ReplacedBy;Reason
#
# A row with a DateDeleted is a name that is no longer valid. "Never assigned"
# rows carry a deletion date and no replacement, which is a real state: the
# name was reserved and withdrawn without ever naming a sequence.
#
# Run from the package root with the working tree clean:
#   Rscript data-raw/build-nomenclature.R

library(data.table)

base <- "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/wmda/"

fetch <- function(file) {
  dest <- tempfile(fileext = ".txt")
  utils::download.file(paste0(base, file), dest, quiet = TRUE)
  readLines(dest, warn = FALSE)
}

# The version lives in the header of every one of these files; take it from
# hla_nom.txt and check the others agree, so the three tables can never be
# stamped with a release they did not all come from.
imgtVersionOf <- function(lines) {
  v <- grep("^# version:", lines, value = TRUE)[1L]
  sub("^# version:\\s*IPD-IMGT/HLA\\s*", "", v)
}

nom_lines <- fetch("hla_nom.txt")
nom_p_lines <- fetch("hla_nom_p.txt")
nom_g_lines <- fetch("hla_nom_g.txt")

version <- imgtVersionOf(nom_lines)
stopifnot(
  nzchar(version),
  identical(imgtVersionOf(nom_p_lines), version),
  identical(imgtVersionOf(nom_g_lines), version)
)
message("IPD-IMGT/HLA ", version)

dropComments <- function(x) x[!startsWith(x, "#") & nzchar(trimws(x))]

# --- Group membership -------------------------------------------------------

parseGroups <- function(lines, type) {
  rows <- strsplit(dropComments(lines), ";", fixed = TRUE)
  locus <- vapply(rows, function(x) x[1L], character(1))
  members <- vapply(rows, function(x) if (length(x) >= 2L) x[2L] else "",
                    character(1))
  group <- vapply(rows, function(x) if (length(x) >= 3L) x[3L] else "",
                  character(1))
  keep <- nzchar(group)
  out <- rbindlist(lapply(which(keep), function(i) {
    m <- strsplit(members[i], "/", fixed = TRUE)[[1L]]
    data.table(locus = sub("[*]$", "", locus[i]), allele = m,
               group = group[i], type = type)
  }))
  # A member list is specific to one locus, so the pair (locus, allele) is the
  # key and must be unique within a type: an allele cannot sit in two P-groups.
  stopifnot(!anyDuplicated(out[, .(locus, allele, type)]))
  out
}

p_members <- parseGroups(nom_p_lines, "P")
g_members <- parseGroups(nom_g_lines, "G")

deepMatchR_wmda_groups <- rbindlist(list(p_members, g_members))
setcolorder(deepMatchR_wmda_groups, c("locus", "allele", "group", "type"))
setkey(deepMatchR_wmda_groups, locus, allele, type)
attr(deepMatchR_wmda_groups, "imgt_version") <- version
attr(deepMatchR_wmda_groups, "source_date") <- as.character(Sys.Date())

message("P-group members: ", nrow(p_members),
        " in ", uniqueN(p_members$group), " groups")
message("G-group members: ", nrow(g_members),
        " in ", uniqueN(g_members$group), " groups")

# A group name is itself a valid designation a lab may report, so the group
# names have to round-trip: "A*01:01:01G" truncated to two fields is the
# 2-field stem, and the group's own name must parse as an allele name.
stopifnot(all(grepl("^[0-9]+(:[0-9]+)+[PG]$", unique(deepMatchR_wmda_groups$group))))

# --- Allele history ---------------------------------------------------------

rows <- strsplit(dropComments(nom_lines), ";", fixed = TRUE)
field <- function(i) {
  v <- vapply(rows, function(x) if (length(x) >= i) x[i] else "", character(1))
  v[!nzchar(v)] <- NA_character_
  v
}

history <- data.table(
  locus       = sub("[*]$", "", field(1L)),
  allele      = field(2L),
  assigned    = field(3L),
  deleted     = field(4L),
  replaced_by = field(5L),
  reason      = field(6L)
)
stopifnot(!anyNA(history$allele), !anyNA(history$locus))

# hla_nom.txt carries serological specificities too -- rows whose "locus" has
# no asterisk, such as "A;1;19680101". Those are antigens, not allele names,
# and validateAllele() is about allele names, so they are dropped. The
# asterisk is gone by now, so the test is on the original field.
is_allele <- grepl("[*]$", field(1L))
history <- history[is_allele]

deepMatchR_wmda_deleted <- history[!is.na(deleted)]
setkey(deepMatchR_wmda_deleted, locus, allele)
attr(deepMatchR_wmda_deleted, "imgt_version") <- version
attr(deepMatchR_wmda_deleted, "source_date") <- as.character(Sys.Date())

deepMatchR_wmda_alleles <- history[is.na(deleted), .(locus, allele, assigned)]
setkey(deepMatchR_wmda_alleles, locus, allele)
attr(deepMatchR_wmda_alleles, "imgt_version") <- version
attr(deepMatchR_wmda_alleles, "source_date") <- as.character(Sys.Date())

message("current alleles: ", nrow(deepMatchR_wmda_alleles),
        "; withdrawn: ", nrow(deepMatchR_wmda_deleted))

# A withdrawn name must not also be current, or validateAllele() would have to
# choose between two answers for the same name.
stopifnot(!any(paste(deepMatchR_wmda_deleted$locus,
                     deepMatchR_wmda_deleted$allele) %in%
                paste(deepMatchR_wmda_alleles$locus,
                      deepMatchR_wmda_alleles$allele)))

# Every allele named in a group must be a name the history knows, otherwise
# the group tables and the validity table disagree about what exists.
known <- paste(deepMatchR_wmda_alleles$locus, deepMatchR_wmda_alleles$allele)
in_groups <- paste(deepMatchR_wmda_groups$locus, deepMatchR_wmda_groups$allele)
unknown <- setdiff(unique(in_groups), known)
if (length(unknown)) {
  message("group members absent from the current allele list: ",
          length(unknown), " (", paste(utils::head(unknown, 5), collapse = ", "),
          ")")
}

save(deepMatchR_wmda_groups, file = "data/deepMatchR_wmda_groups.rda",
     compress = "xz")
save(deepMatchR_wmda_alleles, file = "data/deepMatchR_wmda_alleles.rda",
     compress = "xz")
save(deepMatchR_wmda_deleted, file = "data/deepMatchR_wmda_deleted.rda",
     compress = "xz")

for (f in c("groups", "alleles", "deleted")) {
  p <- file.path("data", paste0("deepMatchR_wmda_", f, ".rda"))
  message(p, ": ", file.size(p), " bytes")
}

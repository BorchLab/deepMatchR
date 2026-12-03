# R/hml.R
#
# HML (Histoimmunogenetics Markup Language) reader, registered as the "hml"
# input format for loadHLA().
#
# HML is the NMDP's XML container for typing results. The reader is thin on
# purpose: the part of HML that carries the typing is a GL String, so once the
# XML is unwrapped parseGLString() does the work. Two spellings appear in the
# wild and both are read here:
#
#   <allele-assignment>
#     <glstring>HLA-A*02:01+HLA-A*03:01^HLA-B*08:01+HLA-B*44:02</glstring>
#   </allele-assignment>
#
#   <allele-assignment>
#     <haploid locus="HLA-DRB1" method="DNA" type="16:02:01"/>
#     <haploid locus="HLA-DRB1" method="DNA" type="04:HTWY"/>
#   </allele-assignment>
#
# The haploid spelling is where NMDP multiple-allele codes turn up -- "04:HTWY"
# above -- so an HML file read here commonly needs expandMAC() afterwards.
#
# A <glstring uri="..."> element names a GL Service resource instead of
# carrying the typing. Resolving it would mean a network call to a third-party
# service during a file read, so it is reported and skipped, not fetched.
#
# xml2 is in Suggests. HML is a minority input and an XML parser is a large
# dependency to impose on every user for it.


#' Score how much an input looks like HML
#'
#' @param x Input as read from disk.
#' @return A score in `[0, 1]`.
#' @keywords internal
#' @noRd
.detectHML <- function(x) {
  if (!is.character(x) || length(x) == 0L) {
    return(0)
  }
  head_txt <- paste(utils::head(x, 50L), collapse = "\n")
  if (!grepl("<hml", head_txt, fixed = TRUE)) {
    return(0)
  }
  # The namespace is what separates HML from any other XML whose root happens
  # to be called hml.
  if (grepl("schemas.nmdp.org/spec/hml", head_txt, fixed = TRUE)) {
    return(1)
  }
  0.6
}


#' Parse HML into the normalized calls schema
#'
#' @param x Lines of an HML document.
#' @param colmap Ignored; HML is self-describing.
#' @return A calls data.table.
#' @keywords internal
#' @noRd
.parseHML <- function(x, colmap = NULL) {
  if (!requireNamespace("xml2", quietly = TRUE)) {
    stop("Reading HML needs the 'xml2' package. Install it with ",
         "install.packages(\"xml2\"), or export the typing as GL Strings.",
         call. = FALSE)
  }
  doc <- xml2::read_xml(paste(x, collapse = "\n"))
  # Every element in an HML document sits in the NMDP namespace, and the
  # namespace prefix differs between files. Dropping namespaces lets one set
  # of paths read 0.9.x and 1.0.x alike.
  xml2::xml_ns_strip(doc)

  samples <- xml2::xml_find_all(doc, "//sample")
  if (length(samples) == 0L) {
    stop("No <sample> elements found: this does not look like an HML ",
         "document.", call. = FALSE)
  }

  n_uri <- 0L
  pieces <- list()

  for (i in seq_along(samples)) {
    s <- samples[[i]]
    sid <- xml2::xml_attr(s, "id")
    if (is.na(sid) || !nzchar(sid)) {
      sid <- paste0("sample", i)
    }

    gl_parts <- character(0)

    for (asg in xml2::xml_find_all(s, ".//allele-assignment")) {
      gls <- xml2::xml_find_all(asg, "./glstring")
      inline <- trimws(xml2::xml_text(gls))
      has_text <- nzchar(inline)
      n_uri <- n_uri + sum(!has_text &
                             !is.na(xml2::xml_attr(gls, "uri")))
      inline <- inline[has_text]
      if (length(inline) > 0L) {
        # More than one inline GL String in one assignment is more than one
        # reading of the same data. Take the first and say so, rather than
        # silently merging two interpretations into one genotype.
        if (length(inline) > 1L) {
          message("Sample ", sid, ": <allele-assignment> carries ",
                  length(inline), " GL Strings; using the first.")
        }
        gl_parts <- c(gl_parts, inline[1L])
        next
      }

      hap <- xml2::xml_find_all(asg, "./haploid")
      if (length(hap) == 0L) {
        next
      }
      loc <- sub("^HLA-", "", xml2::xml_attr(hap, "locus"))
      typ <- xml2::xml_attr(hap, "type")
      ok <- !is.na(loc) & nzchar(loc) & !is.na(typ) & nzchar(typ)
      if (!any(ok)) {
        next
      }
      loc <- loc[ok]
      typ <- typ[ok]
      # One <haploid> per copy, in document order: join a locus's copies with
      # "+" and the loci with "^", which is the GL String the same information
      # would have been written as.
      per_locus <- vapply(unique(loc), function(L) {
        paste0(paste0("HLA-", L, "*", typ[loc == L]), collapse = "+")
      }, character(1), USE.NAMES = FALSE)
      gl_parts <- c(gl_parts, paste(per_locus, collapse = "^"))
    }

    if (length(gl_parts) == 0L) {
      next
    }
    # Separate <typing> blocks cover separate loci, so the sample's blocks
    # concatenate into one multilocus GL String.
    gl <- paste(gl_parts, collapse = "^")
    pieces[[length(pieces) + 1L]] <-
      parseGLString(stats::setNames(gl, sid))
  }

  if (n_uri > 0L) {
    message(n_uri, " <glstring> element", if (n_uri == 1L) "" else "s",
            " named a GL Service URI instead of carrying the typing; ",
            "skipped, because reading a file should not call out to a ",
            "network service.")
  }

  if (length(pieces) == 0L) {
    stop("No allele assignments found in the HML document. Every <sample> ",
         "either had no <allele-assignment> or carried only GL Service URIs.",
         call. = FALSE)
  }

  data.table::rbindlist(pieces, use.names = TRUE)
}

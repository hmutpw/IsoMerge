# =============================================================================
# Internal helper functions for IsoMerge
# =============================================================================

#' Null-coalescing operator
#' @keywords internal
`%||%` <- function(x, y) if (is.null(x)) y else x

#' Get TSS position based on strand
#' @keywords internal
get_tss <- function(strand, start, end) {
  ifelse(strand == "-", end, start)
}

#' Get TES position based on strand
#' @keywords internal
get_tes <- function(strand, start, end) {
  ifelse(strand == "-", start, end)
}

#' Calculate representative coordinate
#' @keywords internal
calc_rep_coord <- function(values, strand, method, type = "tss") {
  if (length(values) == 0L) return(NA_integer_)
  if (length(values) == 1L) return(values)
  if (method == "longest") {
    if (type == "tss") {
      if (strand[1] == "+") min(values) else max(values)
    } else {
      if (strand[1] == "+") max(values) else min(values)
    }
  } else {
    tt <- table(values)
    as.integer(names(tt)[which.max(tt)])
  }
}

#' Reliability-aware representative coordinate selection
#'
#' @param values Numeric vector of coordinates
#' @param strand Strand character
#' @param method Method: "auto", "longest", or "common"
#' @param type Coordinate type: "tss" or "tes"
#' @param reliable_flags Integer vector of reliability flags (0 or 1)
#' @keywords internal
calc_rep_coord_v5 <- function(values, strand, method, type, reliable_flags) {
  if (length(values) == 0L) return(NA_integer_)
  if (length(values) == 1L) return(values)
  if (method == "auto") {
    rel_idx <- which(reliable_flags == 1L)
    if (length(rel_idx) > 0) {
      return(calc_rep_coord(values[rel_idx], strand[1], "common", type))
    }
    fallback <- if (type == "tss") "longest" else "common"
    return(calc_rep_coord(values, strand[1], fallback, type))
  }
  calc_rep_coord(values, strand[1], method, type)
}

#' Canonical chromosome ordering
#' @keywords internal
chr_order <- function(chrs) {
  num <- suppressWarnings(as.integer(sub("^chr", "", chrs)))
  num[chrs == "chrX"] <- 100L
  num[chrs == "chrY"] <- 101L
  num[chrs == "chrM"] <- 102L
  num[is.na(num)] <- 200L
  num
}

#' Binary search for nearest seed within range
#' @keywords internal
find_nearest_in_range <- function(qt, qe, s_tss, s_tes, s_ord,
                                   tss_range, tes_range) {
  if (length(s_ord) == 0) return(NA_integer_)
  lo <- findInterval(qt - tss_range, s_tss[s_ord]) + 1L
  hi <- findInterval(qt + tss_range, s_tss[s_ord])
  if (lo > hi || lo > length(s_ord)) return(NA_integer_)
  best_si <- NA_integer_; best_d <- Inf
  for (ci in lo:hi) {
    si <- s_ord[ci]
    if (abs(qe - s_tes[si]) <= tes_range) {
      d <- abs(qt - s_tss[si]) + abs(qe - s_tes[si])
      if (d < best_d) { best_d <- d; best_si <- si }
    }
  }
  best_si
}

#' Collapse list column to comma-separated string
#' @keywords internal
collapse_list <- function(lst) {
  vapply(lst, function(x) {
    if (length(x) == 0) NA_character_ else paste(x, collapse = ",")
  }, character(1), USE.NAMES = FALSE)
}

#' Detect GTF vs GFF3 format
#' @keywords internal
detect_format <- function(filepath) {
  ext <- tolower(tools::file_ext(filepath))
  if (ext %in% c("gff", "gff3")) return("gff3")
  if (ext == "gtf") return("gtf")
  con <- file(filepath, "r")
  on.exit(close(con))
  while (TRUE) {
    line <- readLines(con, n = 1)
    if (length(line) == 0) return("gtf")
    if (grepl("^##gff-version", line)) return("gff3")
    if (!grepl("^#", line)) {
      if (grepl("ID=|Parent=", line)) return("gff3")
      return("gtf")
    }
  }
}

#' Safe GTF attribute extraction (returns NA if not found)
#' @keywords internal
extract_gtf_attr <- function(attrs, key) {
  pattern <- paste0(key, ' "([^"]+)"')
  ifelse(grepl(pattern, attrs),
         sub(paste0('.*', pattern, '.*'), "\\1", attrs),
         NA_character_)
}

#' Safe GFF3 attribute extraction (returns NA if not found)
#' @keywords internal
extract_gff3_attr <- function(attrs, key) {
  pattern <- paste0(key, '=([^;]+)')
  ifelse(grepl(pattern, attrs),
         sub(paste0('.*', pattern, '.*'), "\\1", attrs),
         NA_character_)
}

#' SQANTI-style class code descriptions
#' @keywords internal
CLASS_DESC <- data.table::data.table(
  class_code = c("=", "~", "c", "k", "j", "m", "n", "e", "o", "i",
                  "p", "x", "s", "y", "r", "u", "."),
  class_description = c("FSM", "FSM_antisense", "ISM", "NIC", "NNC",
                          "Retained_Intron", "Novel_Intronic",
                          "Mono-exon_Overlap", "Exonic_Overlap", "Intronic",
                          "Polymerase_Run-on", "Antisense", "Antisense_Intronic",
                          "Intron_Retention", "Repeat_Associated",
                          "Intergenic", "Unclassified")
)

#' Resolve file path from result object or string
#' @keywords internal
resolve_path <- function(x, slot_name) {
  if (is.character(x)) return(x)
  if (is(x, "IsoMergeResult") || is(x, "ExpressionResult") || is(x, "CompareResult"))
    return(slot(x, slot_name))
  stop("Expected file path or result object")
}

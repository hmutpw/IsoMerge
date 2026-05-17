# =============================================================================
# gtf_filter — Filter transcripts by expression and class code
# =============================================================================

#' @rdname gtf_filter
#' @importFrom data.table fread fwrite data.table merge.data.table setorder
#' @export
setMethod("gtf_filter",
  signature(tracking = "character", expression = "character"),
  function(tracking, expression, query_map = NULL,
           min_samples = 2L, keep_class = NULL, remove_class = NULL,
           samples = NULL) {

  message("IsoMerge::gtf_filter")
  min_samples <- as.integer(min_samples)

  # 1. Read tracking
  track_dt <- fread(tracking)
  message("  Tracking: ", nrow(track_dt), " transcripts")

  # 2. Compute expression summary using awk (memory-efficient)
  expr_header <- strsplit(readLines(expression, n = 1), "\t")[[1]]
  col_tid  <- which(expr_header == "final_id")
  col_ec   <- which(expr_header == "em_count")
  col_samp <- which(expr_header == "sample")
  if (length(col_tid) == 0 || length(col_ec) == 0 || length(col_samp) == 0)
    stop("Expression file must have 'final_id', 'em_count', 'sample' columns")

  # Determine samples
  selected_samples <- NULL
  if (!is.null(samples)) {
    selected_samples <- if (is.character(samples) && length(samples) == 1)
      unlist(strsplit(samples, ",")) else samples
    sample_file <- tempfile()
    writeLines(selected_samples, sample_file)
    awk_cmd <- paste0(
      "awk -F'\\t' 'BEGIN{while((getline s < \"", sample_file, "\")>0) sel[s]=1} ",
      "NR==1{next} {tid=$", col_tid, "; samp=$", col_samp, "; ec=$", col_ec, "+0; ",
      "if(samp in sel && ec>=1) {n[tid]++; tc[tid]+=ec}} ",
      "END{for(t in n) print t \"\\t\" n[t] \"\\t\" tc[t]}' ", shQuote(expression))
    on.exit(unlink(sample_file), add = TRUE)
  } else {
    awk_cmd <- paste0(
      "awk -F'\\t' 'NR==1{next} {tid=$", col_tid, "; samp=$", col_samp, "; ec=$", col_ec, "+0; ",
      "if(ec>=1) {n[tid]++; tc[tid]+=ec}} ",
      "END{for(t in n) print t \"\\t\" n[t] \"\\t\" tc[t]}' ", shQuote(expression))
  }

  expr_summary <- fread(cmd = awk_cmd, header = FALSE,
                         col.names = c("final_id", "n_expressed", "total_em_count"))

  track_dt <- merge(track_dt, expr_summary, by = "final_id", all.x = TRUE)
  track_dt[is.na(n_expressed), `:=`(n_expressed = 0L, total_em_count = 0)]

  message("  With expression: ", sum(track_dt$n_expressed > 0),
          "  Zero: ", sum(track_dt$n_expressed == 0))

  # 3. Classify transcripts
  track_dt[, tx_class := "novel"]
  track_dt[grepl("^ENSMUST|^ENST|^NM_|^XM_|^NR_|^XR_", final_id), tx_class := "known"]
  track_dt[!is.na(known_ids) & known_ids != "" & known_ids != "NA" & tx_class == "novel",
           tx_class := "known"]
  track_dt[grepl("^SIRV|^ERCC|^DQ|^EF", final_id), tx_class := "spikein"]

  # 4. Load class codes (optional)
  if (!is.null(query_map)) {
    qmap_path <- if (is.character(query_map)) query_map else query_map
    qmap <- fread(qmap_path, select = c("query_id", "class_code", "class_description"))
    track_dt <- merge(track_dt, qmap, by.x = "final_id", by.y = "query_id", all.x = TRUE)
    message("  Class codes loaded: ", sum(!is.na(track_dt$class_code)))
  }

  # 5. Apply filters
  track_dt[, keep := FALSE]
  track_dt[tx_class == "spikein", keep := TRUE]
  track_dt[tx_class == "known" & n_expressed >= 1, keep := TRUE]
  track_dt[tx_class == "novel" & n_expressed >= min_samples, keep := TRUE]

  # Class code filters
  if (!is.null(keep_class) && "class_code" %in% names(track_dt)) {
    track_dt[keep == TRUE & !is.na(class_code) & !class_code %in% keep_class, keep := FALSE]
  }
  if (!is.null(remove_class) && "class_code" %in% names(track_dt)) {
    track_dt[keep == TRUE & !is.na(class_code) & class_code %in% remove_class, keep := FALSE]
  }

  keep_ids <- track_dt[keep == TRUE, final_id]

  # Summary
  summary_dt <- track_dt[, .(total = .N, kept = sum(keep), removed = sum(!keep)),
                          by = tx_class]
  summary_dt[, pct_kept := round(kept / total * 100, 1)]
  summary_dt <- rbind(summary_dt,
    data.table(tx_class = "TOTAL", total = nrow(track_dt),
               kept = length(keep_ids), removed = nrow(track_dt) - length(keep_ids),
               pct_kept = round(length(keep_ids) / nrow(track_dt) * 100, 1)))

  message("  Kept: ", length(keep_ids), " / ", nrow(track_dt),
          " (", round(length(keep_ids) / nrow(track_dt) * 100, 1), "%)")

  new("FilterResult",
      keep_ids = keep_ids,
      summary = summary_dt,
      n_input = as.integer(nrow(track_dt)),
      n_kept = as.integer(length(keep_ids)),
      min_samples = min_samples)
})

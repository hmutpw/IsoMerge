# =============================================================================
# gtf_extract — Extract GTF and expression for selected transcript IDs
# =============================================================================

#' @rdname gtf_extract
#' @importFrom data.table fread fwrite data.table
#' @importFrom Matrix sparseMatrix writeMM
#' @export
setMethod("gtf_extract",
  signature(merged_gtf = "character", keep_ids = "character",
            expression = "character", out_dir = "character"),
  function(merged_gtf, keep_ids, expression, out_dir, n_total_samples = NULL) {

  message("IsoMerge::gtf_extract")
  message("  IDs to extract: ", length(keep_ids))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # Determine n_total_samples for pct_detected
  if (is.null(n_total_samples)) {
    expr_header <- strsplit(readLines(expression, n = 1), "\t")[[1]]
    col_samp <- which(expr_header == "sample")
    all_samples <- system(paste0("awk -F'\\t' 'NR>1 {print $", col_samp, "}' ",
                                  shQuote(expression), " | sort -u"), intern = TRUE)
    n_total_samples <- length(all_samples)
  }
  message("  Total samples: ", n_total_samples)

  # Compute pct_detected per transcript
  expr_header <- strsplit(readLines(expression, n = 1), "\t")[[1]]
  col_tid  <- which(expr_header == "final_id")
  col_ec   <- which(expr_header == "em_count")
  col_samp <- which(expr_header == "sample")

  awk_cmd <- paste0(
    "awk -F'\\t' 'NR==1{next} {tid=$", col_tid, "; ec=$", col_ec, "+0; ",
    "if(ec>=1) n[tid]++} ",
    "END{for(t in n) print t \"\\t\" n[t]}' ", shQuote(expression))
  n_det <- fread(cmd = awk_cmd, header = FALSE, col.names = c("final_id", "n_detected"))
  n_det[, pct_detected := round(n_detected / n_total_samples * 100, 1)]

  # Write keep_ids + pct_detected for awk
  keep_file <- tempfile()
  keep_pct <- merge(data.table(final_id = keep_ids), n_det, by = "final_id", all.x = TRUE)
  keep_pct[is.na(pct_detected), pct_detected := 0]
  fwrite(keep_pct[, .(final_id, pct_detected)], keep_file,
         sep = "\t", quote = FALSE, col.names = FALSE)
  on.exit(unlink(keep_file), add = TRUE)

  # 1. Filter GTF (awk streaming)
  message("  Filtering GTF ...")
  out_gtf <- file.path(out_dir, "filtered.gtf")
  awk_cmd <- paste0(
    "awk -F'\\t' -v OFS='\\t' '",
    "BEGIN {while((getline line < \"", keep_file, "\") > 0) {",
    "split(line,a,\"\\t\"); keep[a[1]]=1; pct[a[1]]=a[2]}} ",
    "/^#/ {print; next} ",
    "{match($9, /transcript_id \"([^\"]+)\"/, m); tid=m[1]; ",
    "if(tid in keep) {",
    "if($3==\"transcript\") $9 = $9 \" pct_detected \" pct[tid] \";\"; ",
    "print}}' ", shQuote(merged_gtf), " > ", shQuote(out_gtf))
  system(awk_cmd)
  n_features <- as.integer(system(paste("grep -cv '^#'", shQuote(out_gtf)), intern = TRUE))
  message("  ", out_gtf, " (", n_features, " features)")

  # 2. Filter expression (awk streaming)
  message("  Filtering expression ...")
  out_expr <- file.path(out_dir, "filtered_counts_long.tsv")
  system(paste0(
    "awk -F'\\t' 'BEGIN{while((getline line < \"", keep_file, "\")>0) {",
    "split(line,a,\"\\t\"); keep[a[1]]=1}} ",
    "NR==1{print;next} ($1 in keep){print}' ",
    shQuote(expression), " > ", shQuote(out_expr)))
  n_expr <- as.integer(system(paste("tail -n +2", shQuote(out_expr), "| wc -l"), intern = TRUE))
  message("  ", out_expr, " (", n_expr, " entries)")

  # 3. Filter TPM if available
  tpm_file <- file.path(dirname(expression), "EM_TPM_long.tsv")
  if (file.exists(tpm_file)) {
    out_tpm <- file.path(out_dir, "filtered_tpm_long.tsv")
    system(paste0(
      "awk -F'\\t' 'BEGIN{while((getline line < \"", keep_file, "\")>0) {",
      "split(line,a,\"\\t\"); keep[a[1]]=1}} ",
      "NR==1{print;next} ($1 in keep){print}' ",
      shQuote(tpm_file), " > ", shQuote(out_tpm)))
    message("  ", out_tpm)
  }

  message("  Done: ", length(keep_ids), " transcripts extracted")
  invisible(out_gtf)
})

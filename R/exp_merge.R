# =============================================================================
# exp_merge — Collapse expression values to merged transcript IDs
# =============================================================================

#' @rdname exp_merge
#' @importFrom data.table fread fwrite data.table setkey setorder uniqueN rbindlist
#' @importFrom parallel mclapply
#' @importFrom Matrix sparseMatrix writeMM
#' @export
setMethod("exp_merge",
  signature(count_list = "character", id_map_long = "character",
            out_dir = "character"),
  function(count_list, id_map_long, out_dir,
           tx_col = "transcript_id", count_col = "em_count",
           threads = 4L) {

  message("IsoMerge::exp_merge")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  threads <- as.integer(threads)

  # 1. Read count list
  message("\n[1] Reading count list ...")
  count_tbl <- fread(count_list, header = FALSE, sep = "\t",
                      col.names = c("sample", "count_path"))
  if (any(duplicated(count_tbl$sample)))
    stop("Duplicate sample names")
  count_tbl[, exists := file.exists(count_path)]
  n_total <- nrow(count_tbl)
  n_found <- sum(count_tbl$exists)
  if (n_found == 0) stop("No count files found")
  message("  Samples: ", n_total, " (", n_found, " found)")

  # 2. Read id_map_long
  message("\n[2] Reading id_map_long ...")
  t_start <- proc.time()
  id_map <- fread(id_map_long)
  n_merged <- id_map[, uniqueN(final_id)]
  message("  Entries: ", nrow(id_map), " (", n_merged, " final_ids)")

  lookup <- id_map[, .(orig_id = unlist(strsplit(tx_ids, ",", fixed = TRUE))),
                    by = .(final_id, sample)]
  rm(id_map); gc()
  lookup <- lookup[sample %in% count_tbl$sample]
  setkey(lookup, sample, orig_id)
  t_lookup <- (proc.time() - t_start)[3]
  message("  Lookup: ", nrow(lookup), " mappings (", round(t_lookup, 1), "s)")

  lookup_by_sample <- split(lookup, by = "sample", keep.by = FALSE)
  rm(lookup); gc()

  # 3. Read & map IsoEM counts (parallel)
  message("\n[3] Reading and mapping counts ...")
  t_start <- proc.time()

  process_one <- function(i) {
    if (!count_tbl$exists[i]) return(NULL)
    sname <- count_tbl$sample[i]
    expr <- tryCatch(
      fread(count_tbl$count_path[i], header = TRUE, sep = "\t"),
      error = function(e) NULL)
    if (is.null(expr) || nrow(expr) == 0) return(NULL)

    # Auto-detect columns
    tc <- if (tx_col %in% names(expr)) tx_col else names(expr)[1]
    cc <- if (count_col %in% names(expr)) count_col else {
      ec_cols <- intersect(c("em_count", "NumReads", "count", "counts"), names(expr))
      if (length(ec_cols) > 0) ec_cols[1] else names(expr)[2]
    }

    # Standardize column names
    setnames(expr, c(tc, cc), c("transcript_id", "em_count"), skip_absent = TRUE)
    if (!"em_count" %in% names(expr)) return(NULL)
    expr[, em_count := as.numeric(em_count)]

    # Optional columns
    if (!"tpm" %in% names(expr)) expr[, tpm := NA_real_]
    if (!"total_count" %in% names(expr)) expr[, total_count := NA_real_]
    if (!"unique_count" %in% names(expr)) expr[, unique_count := NA_real_]
    if (!"certainty" %in% names(expr)) expr[, certainty := NA_real_]
    if (!"multimapping_rate" %in% names(expr)) expr[, multimapping_rate := NA_real_]

    expr <- expr[em_count > 0]
    n_input <- nrow(expr)
    if (n_input == 0) return(NULL)

    # Map to final_id
    slookup <- lookup_by_sample[[sname]]
    if (is.null(slookup) || nrow(slookup) == 0) return(NULL)
    expr[, final_id := slookup$final_id[match(transcript_id, slookup$orig_id)]]
    n_mapped <- sum(!is.na(expr$final_id))
    expr <- expr[!is.na(final_id)]
    if (nrow(expr) == 0) return(NULL)

    # Aggregate
    agg <- expr[, {
      ec <- sum(em_count)
      list(em_count = ec, tpm = sum(tpm, na.rm = TRUE),
           total_count = if (all(is.na(total_count))) NA_real_
                         else sum(total_count, na.rm = TRUE),
           unique_count = if (all(is.na(unique_count))) NA_real_
                          else sum(unique_count, na.rm = TRUE),
           certainty = if (all(is.na(certainty)) || ec == 0) NA_real_
                       else weighted.mean(certainty[!is.na(certainty)],
                                          em_count[!is.na(certainty)]),
           multimapping_rate = if (all(is.na(multimapping_rate)) || ec == 0) NA_real_
                               else weighted.mean(multimapping_rate[!is.na(multimapping_rate)],
                                                  em_count[!is.na(multimapping_rate)]),
           n_source_tx = .N)
    }, by = final_id]
    agg[, sample := sname]

    list(agg = agg,
         stats = data.table(sample = sname, n_input_tx = n_input,
           n_mapped = n_mapped, n_unmapped = n_input - n_mapped,
           pct_mapped = round(n_mapped / n_input * 100, 1),
           n_final_ids = nrow(agg),
           total_em_count = sum(agg$em_count),
           total_tpm = round(sum(agg$tpm, na.rm = TRUE), 2)))
  }

  n_cores <- min(threads, n_found)
  if (n_cores > 1 && .Platform$OS.type == "unix") {
    results <- mclapply(seq_len(n_total), process_one, mc.cores = n_cores)
  } else {
    results <- lapply(seq_len(n_total), process_one)
  }
  results <- Filter(function(x) !is.null(x) && !inherits(x, "try-error"), results)
  t_proc <- (proc.time() - t_start)[3]
  message("  Processed ", length(results), " samples in ", round(t_proc, 1), "s")

  # 4. Combine
  message("\n[4] Combining results ...")
  expr_agg <- rbindlist(lapply(results, `[[`, "agg"))
  stats_dt <- rbindlist(lapply(results, `[[`, "stats"))
  rm(results, lookup_by_sample); gc()

  overall_pct <- round(sum(stats_dt$n_mapped) / sum(stats_dt$n_input_tx) * 100, 1)
  message("  Entries: ", nrow(expr_agg), "  Final IDs: ", expr_agg[, uniqueN(final_id)])
  message("  Mapping rate: ", overall_pct, "%")

  # 5. Write outputs
  message("\n[5] Writing outputs ...")

  out_counts <- file.path(out_dir, "EM_counts_long.tsv")
  fwrite(expr_agg, out_counts, sep = "\t", quote = FALSE)
  message("  ", out_counts)

  out_tpm <- file.path(out_dir, "EM_TPM_long.tsv")
  fwrite(expr_agg[, .(final_id, sample, tpm)], out_tpm, sep = "\t", quote = FALSE)
  message("  ", out_tpm)

  out_stats <- file.path(out_dir, "mapping_summary.tsv")
  fwrite(stats_dt, out_stats, sep = "\t", quote = FALSE)

  # 6. Sparse matrices
  message("\n[6] Writing Matrix format ...")
  requireNamespace("Matrix", quietly = TRUE)
  mtx_dir <- file.path(out_dir, "matrix")
  dir.create(mtx_dir, showWarnings = FALSE, recursive = TRUE)

  fids <- sort(unique(expr_agg$final_id))
  sids <- count_tbl$sample
  fi <- match(expr_agg$final_id, fids)
  si <- match(expr_agg$sample, sids)

  writeMM(sparseMatrix(i = fi, j = si, x = expr_agg$em_count,
    dims = c(length(fids), length(sids))), file.path(mtx_dir, "counts.mtx"))
  writeMM(sparseMatrix(i = fi, j = si, x = expr_agg$tpm,
    dims = c(length(fids), length(sids))), file.path(mtx_dir, "tpm.mtx"))
  writeLines(fids, file.path(mtx_dir, "features.tsv"))
  writeLines(sids, file.path(mtx_dir, "samples.tsv"))
  message("  Matrix: ", length(fids), " x ", length(sids))

  t_total <- t_lookup + (proc.time() - t_start)[3]
  message("\nDone. Total time: ", round(t_total, 1), "s")

  new("ExpressionResult",
      out_dir = out_dir,
      counts_file = out_counts,
      tpm_file = out_tpm,
      matrix_dir = mtx_dir,
      summary_file = out_stats,
      n_final_ids = as.integer(expr_agg[, uniqueN(final_id)]),
      n_samples = as.integer(nrow(stats_dt)),
      mapping_rate = overall_pct)
})

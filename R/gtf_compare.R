# =============================================================================
# gtf_compare — Compare two GTF/GFF files and build ID-to-ID mapping
# =============================================================================

#' @rdname gtf_compare
#' @importFrom data.table fread fwrite data.table setorder setcolorder merge.data.table
#' @export
setMethod("gtf_compare",
  signature(query = "character", target = "character", out_dir = "character"),
  function(query, target, out_dir, gffcompare = "gffcompare",
           gffcompare_opts = "", add_to_gtf = TRUE, bidirectional = FALSE) {

  message("IsoMerge::gtf_compare")
  message("  Query:  ", query)
  message("  Target: ", target)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  if (!file.exists(query)) stop("Query not found: ", query)
  if (!file.exists(target)) stop("Target not found: ", target)

  # 1. Build annotation lookup from target
  message("\n[1] Building annotation lookup from target ...")
  fmt <- detect_format(target)
  message("  Format: ", fmt)

  if (fmt == "gtf") {
    dt <- fread(cmd = paste0("grep -P '\\ttranscript\\t' ", shQuote(target)),
                header = FALSE, sep = "\t", quote = "", select = c(9),
                col.names = c("attributes"))
  } else {
    dt <- fread(cmd = paste0("grep -P '\\t(transcript|mRNA)\\t' ", shQuote(target)),
                header = FALSE, sep = "\t", quote = "", select = c(9),
                col.names = c("attributes"))
  }

  if (nrow(dt) > 0) {
    if (fmt == "gtf") {
      dt[, transcript_id := extract_gtf_attr(attributes, "transcript_id")]
      dt[, gene_id := extract_gtf_attr(attributes, "gene_id")]
      dt[, gene_name := extract_gtf_attr(attributes, "gene_name")]
      dt[, gene_type := extract_gtf_attr(attributes, "gene_type")]
      dt[, transcript_name := extract_gtf_attr(attributes, "transcript_name")]
      dt[, transcript_type := extract_gtf_attr(attributes, "transcript_type")]
      dt[, tsl := extract_gtf_attr(attributes, "transcript_support_level")]
    } else {
      dt[, transcript_id := extract_gff3_attr(attributes, "ID")]
      dt[, gene_id := extract_gff3_attr(attributes, "Parent")]
      dt[, gene_name := extract_gff3_attr(attributes, "gene_name")]
      dt[, gene_type := extract_gff3_attr(attributes, "gene_type")]
      dt[is.na(gene_type), gene_type := extract_gff3_attr(
        attributes[is.na(gene_type)], "gene_biotype")]
      dt[, transcript_name := extract_gff3_attr(attributes, "transcript_name")]
      dt[, transcript_type := extract_gff3_attr(attributes, "transcript_type")]
      dt[is.na(transcript_type), transcript_type := extract_gff3_attr(
        attributes[is.na(transcript_type)], "transcript_biotype")]
      dt[, tsl := NA_character_]
    }
    dt[, attributes := NULL]
  }

  tx_lookup <- unique(dt[, .(transcript_id, gene_id, gene_name, gene_type,
                              transcript_name, transcript_type, tsl)])
  gene_lookup <- unique(dt[!is.na(gene_name), .(gene_id, gene_name, gene_type)])
  message("  Transcripts: ", nrow(tx_lookup), "  Genes: ", nrow(gene_lookup))

  # 2. Run gffcompare forward
  message("\n[2] Running gffcompare ...")
  .run_gffcompare <- function(q, t, prefix, gffcmp, opts) {
    cmd <- paste(shQuote(gffcmp), "-r", shQuote(t), opts,
                 "-o", shQuote(prefix), shQuote(q), "2>/dev/null")
    ret <- system(cmd)
    if (ret != 0) stop("gffcompare failed with exit code ", ret)

    # Parse stats
    stats_lines <- readLines(paste0(prefix, ".stats"))
    stats_dt <- data.table(level = character(0), sensitivity = numeric(0),
                            precision = numeric(0))
    for (line in stats_lines) {
      if (grepl("level:", line)) {
        parts <- strsplit(gsub("\\|", "", line), "\\s+")[[1]]
        parts <- parts[parts != ""]
        lv <- paste(parts[1:(length(parts)-2)], collapse = " ")
        stats_dt <- rbind(stats_dt, data.table(
          level = lv,
          sensitivity = as.numeric(parts[length(parts)-1]),
          precision = as.numeric(parts[length(parts)])))
      }
    }

    # Parse annotated GTF
    annot_dt <- fread(cmd = paste0("grep -P '\\ttranscript\\t' ",
                                    shQuote(paste0(prefix, ".annotated.gtf"))),
                       header = FALSE, sep = "\t", quote = "",
                       select = c(9), col.names = c("attributes"))
    annot_dt[, query_id := extract_gtf_attr(attributes, "transcript_id")]
    annot_dt[, class_code := extract_gtf_attr(attributes, "class_code")]
    annot_dt[, ref_transcript_id := extract_gtf_attr(attributes, "cmp_ref")]
    annot_dt[, ref_gene_id := extract_gtf_attr(attributes, "ref_gene_id")]
    annot_dt[, attributes := NULL]

    list(stats = stats_dt, mapping = unique(annot_dt, by = "query_id"))
  }

  fwd_prefix <- file.path(out_dir, "fwd")
  fwd <- .run_gffcompare(query, target, fwd_prefix, gffcompare, gffcompare_opts)
  message("  Transcripts compared: ", nrow(fwd$mapping))

  # 3. Build query_map
  message("\n[3] Building query map ...")
  query_map <- merge(fwd$mapping, CLASS_DESC, by = "class_code", all.x = TRUE)
  query_map[is.na(class_description), class_description := "Unclassified"]

  tx_annot <- tx_lookup[, .(transcript_id, gene_name, gene_type,
                             transcript_name, transcript_type, tsl)]
  query_map <- merge(query_map, tx_annot, by.x = "ref_transcript_id",
                      by.y = "transcript_id", all.x = TRUE)

  # Gene-level fallback
  no_gn <- is.na(query_map$gene_name) & !is.na(query_map$ref_gene_id)
  if (any(no_gn)) {
    idx <- which(no_gn)
    gm <- match(query_map$ref_gene_id[idx], gene_lookup$gene_id)
    query_map[idx[!is.na(gm)], gene_name := gene_lookup$gene_name[gm[!is.na(gm)]]]
    query_map[idx[!is.na(gm)], gene_type := gene_lookup$gene_type[gm[!is.na(gm)]]]
  }

  out_cols <- intersect(c("query_id", "class_code", "class_description",
                           "ref_transcript_id", "ref_gene_id",
                           "gene_name", "gene_type",
                           "transcript_name", "transcript_type", "tsl"),
                         names(query_map))
  setcolorder(query_map, out_cols)
  setorder(query_map, query_id)

  # 4. Build target_map
  message("\n[4] Building target map ...")
  all_ref <- tx_lookup[, .(ref_transcript_id = transcript_id, gene_id,
                            gene_name, gene_type, transcript_name,
                            transcript_type, tsl)]
  matched <- query_map[!is.na(ref_transcript_id),
    .(n_query_matches = .N,
      matched_by = paste(query_id, collapse = ","),
      best_class = class_code[1]), by = ref_transcript_id]
  target_map <- merge(all_ref, matched, by = "ref_transcript_id", all.x = TRUE)
  target_map[is.na(n_query_matches), `:=`(n_query_matches = 0L,
    matched_by = NA_character_, best_class = NA_character_)]
  target_map[, status := ifelse(n_query_matches > 0, "recovered", "missing")]
  target_map <- merge(target_map, CLASS_DESC, by.x = "best_class",
                       by.y = "class_code", all.x = TRUE)
  target_map[is.na(class_description) & status == "missing",
             class_description := "Not_Found"]
  setorder(target_map, -n_query_matches, ref_transcript_id)

  n_recovered <- sum(target_map$status == "recovered")
  message("  Recovered: ", n_recovered, " / ", nrow(target_map),
          " (", round(n_recovered / nrow(target_map) * 100, 1), "%)")

  # 5. Bidirectional
  if (bidirectional) {
    message("\n[5] Reverse comparison ...")
    rev_prefix <- file.path(out_dir, "rev")
    rev <- .run_gffcompare(target, query, rev_prefix, gffcompare, gffcompare_opts)
    rev_map <- merge(rev$mapping, CLASS_DESC, by = "class_code", all.x = TRUE)
    fwrite(rev_map, file.path(out_dir, "reverse_map.tsv"),
           sep = "\t", quote = FALSE, na = "NA")
  }

  # 6. Stats
  message("\n[6] Computing statistics ...")
  class_dist <- query_map[, .(count = .N), by = .(class_code, class_description)]
  class_dist[, ratio := round(count / nrow(query_map) * 100, 1)]
  setorder(class_dist, -count)

  comp_stats <- rbind(
    data.table(metric = "query_transcripts", value = as.character(nrow(query_map))),
    data.table(metric = "target_transcripts", value = as.character(nrow(target_map))),
    data.table(metric = "target_recovered", value = as.character(n_recovered)),
    data.table(metric = "target_recovered_pct",
               value = paste0(round(n_recovered / nrow(target_map) * 100, 1), "%")),
    data.table(metric = "", value = ""),
    class_dist[, .(metric = paste0("class_", class_code, " (", class_description, ")"),
                    value = paste0(count, " (", ratio, "%)"))],
    data.table(metric = "", value = ""),
    fwd$stats[, .(metric = paste0(level, "_sensitivity"),
                   value = as.character(sensitivity))],
    fwd$stats[, .(metric = paste0(level, "_precision"),
                   value = as.character(precision))])

  # 7. Write outputs
  message("\n[7] Writing outputs ...")
  fwrite(query_map, file.path(out_dir, "query_map.tsv"),
         sep = "\t", quote = FALSE, na = "NA")
  fwrite(target_map, file.path(out_dir, "target_map.tsv"),
         sep = "\t", quote = FALSE, na = "NA")
  fwrite(comp_stats, file.path(out_dir, "comparison_stats.tsv"),
         sep = "\t", quote = FALSE)

  # Annotated GTF
  out_annot <- file.path(out_dir, "annotated.gtf")
  if (add_to_gtf) {
    message("  Writing annotated GTF ...")
    lkp_file <- tempfile()
    awk_lkp <- query_map[, .(query_id, class_code, class_description,
                              ref_transcript_id, gene_name, transcript_type, tsl)]
    for (col in names(awk_lkp)) awk_lkp[is.na(get(col)), (col) := ""]
    fwrite(awk_lkp, lkp_file, sep = "\t", quote = FALSE, col.names = FALSE)

    awk_cmd <- paste0(
      "awk -F'\\t' -v OFS='\\t' '",
      "BEGIN {while((getline line < \"", lkp_file, "\") > 0) {",
      "split(line,a,\"\\t\"); cc[a[1]]=a[2]; cd[a[1]]=a[3]; ri[a[1]]=a[4]; ",
      "gn[a[1]]=a[5]; tt[a[1]]=a[6]; ts[a[1]]=a[7]}} ",
      "/^#/ {print; next} ",
      "{match($9, /transcript_id \"([^\"]+)\"/, m); tid=m[1]; ",
      "if($3==\"transcript\" && tid in cc) {",
      "$9 = $9 \" class_code \\\"\" cc[tid] \"\\\"; class_description \\\"\" cd[tid] \"\\\";\"; ",
      "if(ri[tid]!=\"\") $9 = $9 \" ref_transcript_id \\\"\" ri[tid] \"\\\";\"; ",
      "if(gn[tid]!=\"\") $9 = $9 \" gene_name \\\"\" gn[tid] \"\\\";\"; ",
      "if(tt[tid]!=\"\") $9 = $9 \" transcript_type \\\"\" tt[tid] \"\\\";\"; ",
      "if(ts[tid]!=\"\") $9 = $9 \" transcript_support_level \\\"\" ts[tid] \"\\\";\"; ",
      "}; print}' ", shQuote(query), " > ", shQuote(out_annot))
    system(awk_cmd)
    unlink(lkp_file)
  } else {
    out_annot <- NA_character_
  }

  # Cleanup
  unlink(list.files(out_dir, pattern = "^(fwd|rev)\\.", full.names = TRUE))

  message("\n=== Summary ===")
  message("  Query: ", nrow(query_map), "  Target: ", nrow(target_map))
  message("  Recovered: ", n_recovered, " (", round(n_recovered/nrow(target_map)*100,1), "%)")
  for (r in seq_len(min(nrow(class_dist), 5)))
    message("    ", class_dist$class_code[r], " (", class_dist$class_description[r], "): ",
            class_dist$count[r], " (", class_dist$ratio[r], "%)")

  new("CompareResult",
      out_dir = out_dir,
      query_map_file = file.path(out_dir, "query_map.tsv"),
      target_map_file = file.path(out_dir, "target_map.tsv"),
      annotated_gtf = if (is.na(out_annot)) "" else out_annot,
      stats_file = file.path(out_dir, "comparison_stats.tsv"),
      n_query = as.integer(nrow(query_map)),
      n_target = as.integer(nrow(target_map)),
      n_recovered = as.integer(n_recovered),
      recovery_rate = round(n_recovered / nrow(target_map) * 100, 1))
})

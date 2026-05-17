# =============================================================================
# gtf_merge.R — S4 method for merging per-sample GTFs (V5.2 logic)
#
# V5.2 features:
#   - Hybrid architecture: one mclapply for all chr, then per-chr write+free
#   - Peak memory ~40GB (vs V5.1 64GB), runtime similar to V5.1
#   - Scales to 1500+ samples / 10M+ transcripts
#   - All outputs identical to V5 / V5.1
#
# V5 features (inherited):
#   - 3-col input: sample\tpath\ttss_reliable,tes_reliable (default 0,1)
#   - Smart coordinate selection: reliable->common, unreliable->longest
#   - Enriched exact_map.tsv with suggested coordinates + annotation comparison
#   - suggested_id with ~tss/~tes/~tss_tes tag when annotation modified
#
# Architecture: hybrid -- parallel merge (mclapply), sequential per-chr output
# =============================================================================

#' @importFrom data.table fread fwrite data.table setorder setkey setcolorder
#'   rbindlist melt merge.data.table uniqueN setDTthreads
#' @importFrom parallel mclapply
#' @importFrom methods new is slot

# ── Internal: process a single chromosome (runs in forked worker) ────────────

#' Process one chromosome for GTF merging
#'
#' This is an internal function called by \code{gtf_merge}. It performs
#' exact-merge, seed-based clustering, and coordinate selection for a single
#' chromosome. Designed to run inside mclapply forked workers.
#'
#' @param chr Chromosome name.
#' @param tmp_dir Path to temporary per-chromosome split directory.
#' @param sample_names Character vector of sample names.
#' @param params A list-like object with all merge parameters.
#' @param min_samp_threshold Integer. Minimum samples for seed eligibility.
#' @param n_total_samples Integer. Total number of samples.
#' @param sample_rel data.table with columns sample, tss_reliable, tes_reliable.
#' @return A list with final_grps, exon_dt, tx_dt, fp_to_cid, or NULL on failure.
#' @keywords internal
process_chromosome <- function(chr, tmp_dir, sample_names, params,
                               min_samp_threshold, n_total_samples,
                               sample_rel) {
  requireNamespace("data.table", quietly = TRUE)
  data.table::setDTthreads(1)  # each thread uses 1 DT thread

  chr_dir <- file.path(tmp_dir, chr)
  merged_file <- file.path(chr_dir, "merged.gtf")
  if (!file.exists(merged_file)) return(NULL)

  # --- Import merged per-chr GTF (sample is col1, GTF fields are col2-10) ---
  all_dt <- tryCatch(
    fread(merged_file, header = FALSE, sep = "\t", quote = "",
          col.names = c("sample", "chr", "source", "type", "start", "end",
                        "score", "strand", "frame", "attributes")),
    error = function(e) NULL
  )
  if (is.null(all_dt) || nrow(all_dt) == 0) return(NULL)

  # Parse transcript_id and gene_id from attributes
  all_dt[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attributes)]
  all_dt[, gene_id := sub('.*gene_id "([^"]+)".*', "\\1", attributes)]
  all_dt[, attributes := NULL]

  tx_dt <- all_dt[type == "transcript"]
  exon_dt <- all_dt[type == "exon"]
  rm(all_dt); gc()

  if (nrow(tx_dt) == 0) return(NULL)

  # --- Build metadata ---
  tx_dt[, uid := paste0(sample, "::", transcript_id)]
  # Detect novel transcripts: IsoQuant uses "transcript\d+.chr..." format
  # Known transcripts typically have ENST/ENSMUST/NM_/XM_ or other annotation prefixes
  # Treat as novel if matches IsoQuant pattern OR does not match known annotation patterns
  tx_dt[, is_novel := grepl("^transcript\\d+\\.", transcript_id)]
  tx_dt[, `:=`(tss = get_tss(strand, start, end),
               tes = get_tes(strand, start, end))]
  # Join per-sample reliability flags
  tx_dt <- merge(tx_dt, sample_rel, by = "sample", all.x = TRUE)
  tx_dt[is.na(tss_reliable), tss_reliable := 0L]
  tx_dt[is.na(tes_reliable), tes_reliable := 1L]

  exon_dt[, uid := paste0(sample, "::", transcript_id)]
  setorder(exon_dt, uid, start)

  # --- Intron chains ---
  ic_dt <- exon_dt[, {
    n <- .N
    if (n == 1L) list(intron_chain = "", n_exons = 1L)
    else list(intron_chain = paste(end[-.N] + 1L, start[-1L] - 1L,
                                   sep = "-", collapse = "|"), n_exons = n)
  }, by = uid]

  tx_dt <- merge(tx_dt, ic_dt, by = "uid", all.x = TRUE)
  tx_dt[is.na(intron_chain), intron_chain := ""]
  tx_dt[is.na(n_exons), n_exons := 1L]
  rm(ic_dt)

  # --- Fingerprints ---
  tx_dt[, structure_fp := paste(chr, strand, intron_chain, sep = "|")]
  tx_dt[, exact_fp := paste(chr, strand, tss, tes, intron_chain, sep = "|")]

  # --- Exact merge ---
  exact_grps <- tx_dt[, {
    rtss <- calc_rep_coord_v5(tss, strand, params$tss_method, "tss", tss_reliable)
    rtes <- calc_rep_coord_v5(tes, strand, params$tes_method, "tes", tes_reliable)
    dists <- abs(tss - rtss) + abs(tes - rtes)
    list(chr = chr[1], strand = strand[1],
         rep_tss = rtss, rep_tes = rtes,
         intron_chain = intron_chain[1], n_exons = n_exons[1],
         structure_fp = structure_fp[1], gene_id = gene_id[1],
         n_samples = uniqueN(sample),
         n_tss_reliable = sum(tss_reliable[!duplicated(sample)]),
         n_tes_reliable = sum(tes_reliable[!duplicated(sample)]),
         sample_list = paste(unique(sample), collapse = ","),
         src_tx_ids = paste(unique(transcript_id), collapse = ","),
         has_annotated = any(!is_novel),
         is_novel_grp = all(is_novel),
         rep_uid = uid[which.min(dists)])
  }, by = exact_fp]

  # --- Seed eligibility ---
  exact_grps[, seed_eligible := has_annotated | (n_samples >= min_samp_threshold)]
  exact_grps[, cluster_id := NA_character_]
  exact_grps[, match_type := "exact"]
  exact_grps[, is_seed := FALSE]
  exact_grps[, parent_exact_fp := NA_character_]  # points to seed's exact_fp
  exact_grps[, tss_diff_to_parent := NA_integer_]
  exact_grps[, tes_diff_to_parent := NA_integer_]

  # Singletons
  sfp_counts <- exact_grps[, .N, by = structure_fp]
  exact_grps[structure_fp %in% sfp_counts[N == 1, structure_fp],
             cluster_id := paste0("SINGLE:", exact_fp)]
  multi_sfps <- sfp_counts[N > 1, structure_fp]

  # --- Seed-based clustering (optimized: pre-extract vectors + binary search) ---
  # Pre-extract vectors to avoid repeated DT subsetting
  eg_tss    <- exact_grps$rep_tss
  eg_tes    <- exact_grps$rep_tes
  eg_ann    <- exact_grps$has_annotated
  eg_nsamp  <- exact_grps$n_samples
  eg_elig   <- exact_grps$seed_eligible
  eg_ic     <- exact_grps$intron_chain
  eg_cid    <- exact_grps$cluster_id
  eg_mt     <- exact_grps$match_type
  eg_seed   <- exact_grps$is_seed
  eg_parent <- exact_grps$parent_exact_fp
  eg_tss_d  <- exact_grps$tss_diff_to_parent
  eg_tes_d  <- exact_grps$tes_diff_to_parent
  eg_efp    <- exact_grps$exact_fp

  for (sfp in multi_sfps) {
    gi <- which(exact_grps$structure_fp == sfp)
    is_mono <- eg_ic[gi[1]] == ""

    mdt <- if (is_mono) params$mono_min_diff_tss else params$min_diff_tss
    mde <- if (is_mono) params$mono_min_diff_tes else params$min_diff_tes
    if (is_mono) {
      # Length-proportional merge_tss for mono-exon:
      # Use median transcript length in this structure group to compute merge distance
      # Clamped to [100, 3000] as safety bounds
      grp_lengths <- abs(eg_tss[gi] - eg_tes[gi])
      median_len <- median(grp_lengths)
      mt <- min(max(median_len * params$mono_merge_tss_frac, 100), 3000)
    } else {
      mt <- params$merge_tss
    }
    me <- if (is_mono) params$mono_merge_tes else params$merge_tes

    # Phase 1: seed selection
    elig_mask <- eg_elig[gi]
    elig_local <- which(elig_mask)
    if (length(elig_local) > 0) {
      elig_local <- elig_local[order(-eg_ann[gi[elig_local]],
                                      -eg_nsamp[gi[elig_local]])]
    }

    # Pre-allocate seed arrays
    max_seeds <- length(elig_local) + 1L
    s_tss <- numeric(max_seeds); s_tes <- numeric(max_seeds)
    s_ann <- logical(max_seeds); s_local <- integer(max_seeds)
    ns <- 0L

    for (eli in elig_local) {
      et <- eg_tss[gi[eli]]; ee <- eg_tes[gi[eli]]; ea <- eg_ann[gi[eli]]
      if (ns == 0L) {
        ns <- 1L; s_tss[1] <- et; s_tes[1] <- ee
        s_ann[1] <- ea; s_local[1] <- eli; next
      }
      # Binary search among existing seeds
      s_ord <- order(s_tss[1:ns])
      hit <- find_nearest_in_range(et, ee, s_tss[1:ns], s_tes[1:ns],
                                    s_ord, 2 * mdt, 2 * mde)
      if (!is.na(hit)) {
        if (ea && s_ann[hit]) {
          ns <- ns + 1L; s_tss[ns] <- et; s_tes[ns] <- ee
          s_ann[ns] <- ea; s_local[ns] <- eli
        }
      } else {
        ns <- ns + 1L; s_tss[ns] <- et; s_tes[ns] <- ee
        s_ann[ns] <- ea; s_local[ns] <- eli
      }
    }

    # Assign seed cluster IDs and mark as seeds (self-parent)
    if (ns > 0) {
      for (si in 1:ns) {
        idx <- gi[s_local[si]]
        eg_cid[idx] <- paste0("SEED:", sfp, ":", si)
        eg_seed[idx] <- TRUE
        eg_parent[idx] <- eg_efp[idx]  # seed is its own parent
        eg_tss_d[idx] <- 0L
        eg_tes_d[idx] <- 0L
      }
      # Sort seeds by TSS for binary search in phase 2
      seed_ord <- order(s_tss[1:ns])
    }

    # Phase 2: assign non-seeds (binary search)
    non_seeds <- setdiff(seq_along(gi), s_local[1:ns])
    for (nli in non_seeds) {
      nt <- eg_tss[gi[nli]]; ne <- eg_tes[gi[nli]]

      # Check zone (binary search)
      bs <- if (ns > 0) find_nearest_in_range(nt, ne, s_tss[1:ns], s_tes[1:ns],
                                                seed_ord, 2 * mdt, 2 * mde) else NA
      if (!is.na(bs)) {
        eg_cid[gi[nli]] <- eg_cid[gi[s_local[bs]]]
        eg_mt[gi[nli]] <- "fuzzy"
        eg_parent[gi[nli]] <- eg_efp[gi[s_local[bs]]]
        eg_tss_d[gi[nli]] <- as.integer(abs(nt - s_tss[bs]))
        eg_tes_d[gi[nli]] <- as.integer(abs(ne - s_tes[bs]))
        next
      }

      # Check merge range (binary search with wider range)
      bs <- if (ns > 0) find_nearest_in_range(nt, ne, s_tss[1:ns], s_tes[1:ns],
                                                seed_ord, mt, me) else NA
      if (!is.na(bs)) {
        eg_cid[gi[nli]] <- eg_cid[gi[s_local[bs]]]
        eg_mt[gi[nli]] <- "fuzzy"
        eg_parent[gi[nli]] <- eg_efp[gi[s_local[bs]]]
        eg_tss_d[gi[nli]] <- as.integer(abs(nt - s_tss[bs]))
        eg_tes_d[gi[nli]] <- as.integer(abs(ne - s_tes[bs]))
      }
    }

    # Phase 3: independents (binary search)
    indep_local <- which(is.na(eg_cid[gi]))
    if (length(indep_local) > 1) {
      indep_local <- indep_local[order(-eg_nsamp[gi[indep_local]])]
      max_i <- length(indep_local)
      it <- numeric(max_i); ie <- numeric(max_i)
      i_local <- integer(max_i); ni_s <- 0L

      for (ili in indep_local) {
        iit <- eg_tss[gi[ili]]; iie <- eg_tes[gi[ili]]
        if (ni_s > 0) {
          i_ord <- order(it[1:ni_s])
          hit <- find_nearest_in_range(iit, iie, it[1:ni_s], ie[1:ni_s],
                                        i_ord, 2 * mdt, 2 * mde)
          if (!is.na(hit)) {
            eg_cid[gi[ili]] <- eg_cid[gi[i_local[hit]]]
            eg_mt[gi[ili]] <- "fuzzy"
            eg_parent[gi[ili]] <- eg_efp[gi[i_local[hit]]]
            eg_tss_d[gi[ili]] <- as.integer(abs(iit - it[hit]))
            eg_tes_d[gi[ili]] <- as.integer(abs(iie - ie[hit]))
            next
          }
        }
        ni_s <- ni_s + 1L
        it[ni_s] <- iit; ie[ni_s] <- iie; i_local[ni_s] <- ili
        eg_cid[gi[ili]] <- paste0("INDEP:", sfp, ":", ni_s)
        eg_seed[gi[ili]] <- TRUE
        eg_parent[gi[ili]] <- eg_efp[gi[ili]]
        eg_tss_d[gi[ili]] <- 0L; eg_tes_d[gi[ili]] <- 0L
      }
    } else if (length(indep_local) == 1) {
      eg_cid[gi[indep_local]] <- paste0("INDEP:", sfp, ":1")
      eg_seed[gi[indep_local]] <- TRUE
      eg_parent[gi[indep_local]] <- eg_efp[gi[indep_local]]
      eg_tss_d[gi[indep_local]] <- 0L; eg_tes_d[gi[indep_local]] <- 0L
    }
  }

  # Write back to exact_grps
  exact_grps[, cluster_id := eg_cid]
  exact_grps[, match_type := eg_mt]
  exact_grps[, is_seed := eg_seed]
  exact_grps[, parent_exact_fp := eg_parent]
  exact_grps[, tss_diff_to_parent := eg_tss_d]
  exact_grps[, tes_diff_to_parent := eg_tes_d]

  # For singletons: they are their own parent
  exact_grps[grepl("^SINGLE:", cluster_id) & is.na(parent_exact_fp),
             `:=`(is_seed = TRUE, parent_exact_fp = exact_fp,
                  tss_diff_to_parent = 0L, tes_diff_to_parent = 0L)]

  exact_grps[is.na(cluster_id), cluster_id := paste0("SINGLE:", exact_fp)]

  # --- Aggregate from flat tx_dt ---
  fp_to_cid <- exact_grps[, .(exact_fp, cluster_id, match_type,
                                is_seed, parent_exact_fp,
                                tss_diff_to_parent, tes_diff_to_parent,
                                n_samples, n_tss_reliable, n_tes_reliable,
                                rep_tss, rep_tes, n_exons,
                                sample_list, src_tx_ids, gene_id,
                                has_annotated, is_novel_grp)]
  tx_dt[, cluster_id := fp_to_cid$cluster_id[match(exact_fp, fp_to_cid$exact_fp)]]

  final_grps <- tx_dt[!is.na(cluster_id), {
    aids <- unique(transcript_id)
    kids <- unique(transcript_id[!is_novel])
    rtss <- calc_rep_coord_v5(tss, strand, params$tss_method, "tss", tss_reliable)
    rtes <- calc_rep_coord_v5(tes, strand, params$tes_method, "tes", tes_reliable)
    dists <- abs(tss - rtss) + abs(tes - rtes)
    # Annotated TSS/TES: use most common among annotated transcripts
    annot_idx <- which(!is_novel)
    if (length(annot_idx) > 0) {
      at <- table(tss[annot_idx]); a_tss <- as.integer(names(at)[which.max(at)])
      ae <- table(tes[annot_idx]); a_tes <- as.integer(names(ae)[which.max(ae)])
    } else { a_tss <- NA_integer_; a_tes <- NA_integer_ }
    list(src_ids = list(aids), known_ids = list(kids),
         has_known = length(kids) > 0,
         chr = chr[1], strand = strand[1],
         rep_tss = rtss, rep_tes = rtes,
         annotated_tss = a_tss, annotated_tes = a_tes,
         intron_chain = intron_chain[1], n_exons = n_exons[1],
         gene_id = if (length(annot_idx) > 0) gene_id[annot_idx[1]] else gene_id[1],
         samples = list(unique(sample)), n_samples = uniqueN(sample),
         n_tss_reliable = sum(tss_reliable[!duplicated(sample)]),
         n_tes_reliable = sum(tes_reliable[!duplicated(sample)]),
         rep_uid = uid[which.min(dists)])
  }, by = cluster_id]

  # match_type
  cid_mt <- fp_to_cid[, .(match_type = if (any(match_type == "fuzzy")) "fuzzy"
                           else "exact"), by = cluster_id]
  final_grps <- merge(final_grps, cid_mt, by = "cluster_id", all.x = TRUE)

  # Filter exon_dt to only representative UIDs (massive memory saving)
  rep_uids <- unique(final_grps$rep_uid)
  exon_dt <- exon_dt[uid %in% rep_uids]

  # Return results + filtered exon data + parent mapping
  list(
    final_grps = final_grps,
    exon_dt = exon_dt,
    tx_dt = tx_dt[, .(uid, transcript_id, sample, exact_fp, cluster_id)],
    fp_to_cid = fp_to_cid
  )
}


# ── S4 Method: gtf_merge ────────────────────────────────────────────────────

#' Merge per-sample GTF files into a unified transcriptome
#'
#' Reads a GTF list file (sample, path, reliability), splits by chromosome,
#' performs intron-chain fingerprinting, seed-based clustering with
#' reliability-aware coordinate selection, and writes a merged GTF with
#' tracking, id_map, and exact_map outputs.
#'
#' @details
#' The GTF list file has up to 3 tab-separated columns:
#' \enumerate{
#'   \item Sample name
#'   \item Path to GTF file
#'   \item TSS/TES reliability flags (e.g., "0,1" for standard PacBio)
#' }
#'
#' V5.2 hybrid architecture: one \code{mclapply} call processes all
#' chromosomes in parallel, then each chromosome's output is written
#' sequentially and its data freed. Peak memory is approximately 40 GB
#' for 1500+ samples.
#'
#' @param gtf_list Character. Path to 2-3 column TSV: sample, gtf_path,
#'   tss_reliable,tes_reliable.
#' @param out_dir Character. Output directory (created if needed).
#' @param params An \code{\link{IsoMergeParams}} object, or NULL for defaults.
#' @param genome_version Character. Genome version (default "mm39").
#' @param threads Integer. Number of parallel threads (default 4L).
#' @param ... Additional arguments passed to \code{\link{IsoMergeParams}}
#'   constructor when \code{params} is NULL.
#' @return An \code{\link{IsoMergeResult}} object.
#'
#' @examples
#' \dontrun{
#' result <- gtf_merge("samples.tsv", "output/", genome_version = "mm39",
#'                     threads = 8L, min_diff_tss = 100, merge_tss = 500)
#' show(result)
#' }
#'
#' @export
setMethod("gtf_merge",
  signature(gtf_list = "character", out_dir = "character"),
  function(gtf_list, out_dir, params = NULL, genome_version = "mm39",
           threads = 4L, ...) {

  # ── 0. Build params from IsoMergeParams ────────────────────────────────────
  if (is.null(params)) {
    dots <- list(...)
    params <- new("IsoMergeParams",
      genome_version     = genome_version,
      min_diff_tss       = dots$min_diff_tss       %||% 100,
      min_diff_tes       = dots$min_diff_tes       %||% 20,
      merge_tss          = dots$merge_tss          %||% 500,
      merge_tes          = dots$merge_tes          %||% 200,
      mono_min_diff_tss  = dots$mono_min_diff_tss  %||% 200,
      mono_min_diff_tes  = dots$mono_min_diff_tes  %||% 20,
      mono_merge_tss_frac = dots$mono_merge_tss_frac %||% 0.3,
      mono_merge_tes     = dots$mono_merge_tes     %||% 200,
      min_samples        = as.integer(dots$min_samples %||% 3L),
      min_sample_frac    = dots$min_sample_frac    %||% 0.05,
      tss_method         = dots$tss_method         %||% "auto",
      tes_method         = dots$tes_method         %||% "auto",
      correct_annotation = if (!is.null(dots$correct_annotation))
                             dots$correct_annotation else TRUE,
      novel_prefix       = dots$novel_prefix       %||% NA_character_,
      threads            = as.integer(threads)
    )
  }

  # Convert params object to list for internal use (easier access in workers)
  p <- list(
    genome_version     = params@genome_version,
    min_diff_tss       = params@min_diff_tss,
    min_diff_tes       = params@min_diff_tes,
    merge_tss          = params@merge_tss,
    merge_tes          = params@merge_tes,
    mono_min_diff_tss  = params@mono_min_diff_tss,
    mono_min_diff_tes  = params@mono_min_diff_tes,
    mono_merge_tss_frac = params@mono_merge_tss_frac,
    mono_merge_tes     = params@mono_merge_tes,
    min_samples        = params@min_samples,
    min_sample_frac    = params@min_sample_frac,
    tss_method         = params@tss_method,
    tes_method         = params@tes_method,
    correct_annotation = params@correct_annotation,
    novel_prefix       = if (is.na(params@novel_prefix)) NULL
                         else params@novel_prefix,
    threads            = params@threads
  )

  n_threads <- p$threads
  data.table::setDTthreads(n_threads)

  message("Parameters:")
  for (nm in names(p)) message("  ", nm, " = ", p[[nm]])
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # Null-coalesce operator
  `%||%` <- function(x, y) if (is.null(x)) y else x

  # ── 1. Read GTF file list ──────────────────────────────────────────────────
  message("\n[1] Reading GTF file list ...")
  gtf_tbl <- data.table::fread(gtf_list, header = FALSE, sep = "\t", fill = TRUE)
  if (ncol(gtf_tbl) >= 2) {
    sample_names <- gtf_tbl[[1]]; gtf_paths <- gtf_tbl[[2]]
  } else {
    gtf_paths <- gtf_tbl[[1]]
    parts <- strsplit(gtf_paths, "/")
    sample_names <- vapply(parts, function(x) {
      n <- length(x); if (n >= 3) x[n - 2] else x[n]
    }, character(1))
  }
  # Parse 3rd column: tss_reliable,tes_reliable (default 0,1)
  if (ncol(gtf_tbl) >= 3) {
    rel_str <- gtf_tbl[[3]]
    rel_str[is.na(rel_str) | rel_str == ""] <- "0,1"
  } else {
    rel_str <- rep("0,1", length(gtf_paths))
  }
  rel_parts <- strsplit(rel_str, ",")
  sample_tss_reliable <- suppressWarnings(
    as.integer(vapply(rel_parts, `[`, character(1), 1L)))
  sample_tes_reliable <- suppressWarnings(
    as.integer(vapply(rel_parts, `[`, character(1), 2L)))
  # Validate: must be 0 or 1, default NA -> 0 for TSS, 1 for TES
  sample_tss_reliable[is.na(sample_tss_reliable) |
                      !sample_tss_reliable %in% c(0L, 1L)] <- 0L
  sample_tes_reliable[is.na(sample_tes_reliable) |
                      !sample_tes_reliable %in% c(0L, 1L)] <- 1L
  # Build lookup: sample_name -> reliability
  sample_rel <- data.table::data.table(
    sample       = sample_names,
    tss_reliable = sample_tss_reliable,
    tes_reliable = sample_tes_reliable
  )

  missing_f <- gtf_paths[!file.exists(gtf_paths)]
  if (length(missing_f)) {
    warning("Missing: ", paste(missing_f, collapse = ", "))
    keep <- file.exists(gtf_paths)
    gtf_paths <- gtf_paths[keep]; sample_names <- sample_names[keep]
    sample_rel <- sample_rel[keep]
  }
  # Validate sample names
  if (any(duplicated(sample_names)))
    stop("Duplicate sample names: ",
         paste(sample_names[duplicated(sample_names)], collapse = ", "))
  n_total_samples <- length(gtf_paths)
  if (n_total_samples == 0) stop("No valid GTF files found")
  n_tss_rel <- sum(sample_rel$tss_reliable)
  n_tes_rel <- sum(sample_rel$tes_reliable)
  message("  Samples: ", n_total_samples)
  message("  TSS reliable: ", n_tss_rel, " (",
          round(n_tss_rel / n_total_samples * 100, 1), "%)")
  message("  TES reliable: ", n_tes_rel, " (",
          round(n_tes_rel / n_total_samples * 100, 1), "%)")

  min_samp_threshold <- max(p$min_samples,
                            ceiling(n_total_samples * p$min_sample_frac))
  message("  Seed threshold: ", min_samp_threshold, " samples")

  # ── 2. Pre-split GTFs by chromosome (bash) ────────────────────────────────
  message("\n[2] Pre-splitting GTFs by chromosome ...")
  tmp_dir <- file.path(out_dir, ".tmp_chr_split")
  unlink(tmp_dir, recursive = TRUE)  # Clean any previous run (awk >> appends)
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

  # First pass: find all chromosomes across all GTFs
  t_start <- proc.time()
  # Write paths to temp file to avoid command line length limit
  chr_list_tmp <- tempfile()
  writeLines(gtf_paths, chr_list_tmp)
  all_chrs_cmd <- paste0(
    "cat ", shQuote(chr_list_tmp),
    " | xargs -I{} awk -F'\\t' '$0 !~ /^#/ {print $1}' {}",
    " | sort -u"
  )
  all_chrs <- system(all_chrs_cmd, intern = TRUE)
  unlink(chr_list_tmp)
  all_chrs <- all_chrs[nchar(all_chrs) > 0]
  message("  Chromosomes found: ", length(all_chrs))

  # Create chr directories
  for (chr in all_chrs) {
    dir.create(file.path(tmp_dir, chr), showWarnings = FALSE)
  }

  # Split each GTF by chromosome, prepend sample name as column 1
  # Sequential: each sample appends to per-chr merged.gtf directly
  message("  Splitting ", n_total_samples, " GTF files ...")

  for (i in seq_along(gtf_paths)) {
    gtf <- gtf_paths[i]
    sname <- sample_names[i]
    cmd <- paste0(
      "awk -F'\\t' -v OFS='\\t' -v sname=", shQuote(sname),
      " '$0 ~ /^#/ {next} {",
      "print sname, $0 >> \"", tmp_dir, "/\" $1 \"/merged.gtf\"",
      "}' ", shQuote(gtf)
    )
    system(cmd)
    if (i %% 100 == 0)
      message("  Processed ", i, "/", n_total_samples, " samples")
  }

  t_split <- (proc.time() - t_start)[3]
  message("  Split time: ", round(t_split, 1), "s")

  # ── 3. Process all chromosomes (parallel) then write per-chr (sequential) ─
  message("\n[3] Processing chromosomes ...")
  t_pass2 <- proc.time()

  pfx <- if (!is.null(p$novel_prefix)) p$novel_prefix else
    paste0("Tx_", p$genome_version)

  # Sort chromosomes in canonical order
  sorted_chrs <- all_chrs[order(chr_order(all_chrs))]

  # Per-chromosome novel ID counter
  chr_counter <- list()

  # collapsed_known will be collected during processing
  collapsed_known <- list()

  # Process ALL chromosomes in one mclapply call (parallel merge/clustering)
  message("  Processing ", length(all_chrs), " chromosomes with ",
          n_threads, " threads ...")
  t_mclapply <- proc.time()

  if (n_threads > 1 && .Platform$OS.type == "unix") {
    chr_results <- parallel::mclapply(all_chrs, process_chromosome,
      tmp_dir = tmp_dir, sample_names = sample_names,
      params = p, min_samp_threshold = min_samp_threshold,
      n_total_samples = n_total_samples, sample_rel = sample_rel,
      mc.cores = min(n_threads, length(all_chrs)))
  } else {
    chr_results <- lapply(all_chrs, process_chromosome,
      tmp_dir = tmp_dir, sample_names = sample_names,
      params = p, min_samp_threshold = min_samp_threshold,
      n_total_samples = n_total_samples, sample_rel = sample_rel)
  }
  names(chr_results) <- all_chrs

  # Check for failures
  failed <- vapply(chr_results, function(x) {
    inherits(x, "try-error") || is.null(x)
  }, logical(1))
  if (any(failed))
    message("  WARNING: ", sum(failed), " chromosome(s) failed")

  t_mclapply_elapsed <- (proc.time() - t_mclapply)[3]
  message("  Merge time: ", round(t_mclapply_elapsed / 60, 1), " min")
  message("  Writing outputs per chromosome ...")

  # ── 4. Initialize output files ────────────────────────────────────────────
  out_gtf <- file.path(out_dir,
    paste0(p$genome_version, ".merged.gtf"))
  out_track <- file.path(out_dir,
    paste0(p$genome_version, ".id_tracking.tsv"))
  out_map_long <- file.path(out_dir,
    paste0(p$genome_version, ".id_map_long.tsv"))
  out_expmap <- file.path(out_dir,
    paste0(p$genome_version, ".exact_map.tsv"))

  # Write GTF header
  writeLines("##gtf-version 2", out_gtf)

  # Write tracking header
  tracking_header <- data.table::data.table(
    final_id = character(0), match_type = character(0),
    n_samples = integer(0), samples = character(0),
    src_ids = character(0), known_ids = character(0),
    chr = character(0), strand = character(0),
    tss = integer(0), tes = integer(0),
    n_exons = integer(0), intron_chain = character(0))
  data.table::fwrite(tracking_header, out_track, sep = "\t",
                     na = "NA", quote = FALSE)

  # Write id_map_long header
  map_header <- data.table::data.table(
    final_id = character(0), sample = character(0),
    tx_ids = character(0))
  data.table::fwrite(map_header, out_map_long, sep = "\t", quote = FALSE)

  # Write exact_map header
  expmap_header <- data.table::data.table(
    exact_fp = character(0), final_id = character(0),
    suggested_id = character(0), annotation_status = character(0),
    gene_id = character(0), src_tx_ids = character(0),
    n_samples = integer(0), samples = character(0),
    n_tss_reliable = integer(0), n_tes_reliable = integer(0),
    suggested_tss = integer(0), suggested_tes = integer(0),
    annotated_tss = integer(0), annotated_tes = integer(0),
    tss_evidence = character(0), tes_evidence = character(0),
    tss_diff = integer(0), tes_diff = integer(0),
    group_n_exact = integer(0))
  data.table::fwrite(expmap_header, out_expmap, sep = "\t", quote = FALSE)

  # Initialize stat counters
  stats_acc <- list(
    n_known = 0L, n_novel = 0L,
    n_exact_match = 0L, n_fuzzy = 0L,
    n_annot_exact = 0L, n_annot_tss_mod = 0L,
    n_annot_tes_mod = 0L, n_annot_both_mod = 0L,
    n_annot_novel = 0L,
    n_features = 0L, n_seeds = 0L, n_children = 0L,
    n_merged_transcripts = 0L,
    n_map_entries = 0L, n_map_final_ids = 0L, n_map_samples = 0L
  )

  # ── 5. Write per-chromosome sequentially, freeing each after writing ──────
  for (chr_name in sorted_chrs) {
    res <- chr_results[[chr_name]]
    if (is.null(res) || inherits(res, "try-error")) next

    final_grps <- res$final_grps
    exon_dt    <- res$exon_dt
    tx_dt      <- res$tx_dt
    fp_to_cid  <- res$fp_to_cid

    if (nrow(final_grps) == 0) next

    # ── a) Assign final IDs ──
    # Sort by rep_tss within this chromosome
    data.table::setorder(final_grps, rep_tss)

    fids <- character(nrow(final_grps))
    for (i in seq_len(nrow(final_grps))) {
      if (final_grps$has_known[i]) {
        k <- final_grps$known_ids[[i]]
        fid <- if (length(k) == 1) k else paste(sort(k), collapse = "_")
        fids[i] <- fid
      } else {
        chr_ <- final_grps$chr[i]
        chr_counter[[chr_]] <- (chr_counter[[chr_]] %||% 0L) + 1L
        fids[i] <- paste0(pfx, "_", chr_, "_", chr_counter[[chr_]])
      }
    }
    final_grps[, final_id := fids]

    # Collect collapsed_known (multiple GENCODE IDs in same cluster)
    for (gi in which(final_grps$has_known)) {
      k <- final_grps$known_ids[[gi]]
      if (length(k) > 1) {
        mid <- paste(sort(k), collapse = "_")
        collapsed_known[[length(collapsed_known) + 1L]] <- list(
          final_id = mid, all_ids = k, n_ids = length(k))
      }
    }

    # ── b) Reassign novel gene_ids ──
    # IsoQuant's novel_gene_* IDs are per-sample and unreliable across samples
    # Reassign: group overlapping transcripts on same strand into genes
    novel_gene_mask <- grepl("^novel_gene_", final_grps$gene_id)
    if (any(novel_gene_mask)) {
      ng_idx <- which(novel_gene_mask)
      # Sort by strand then start position
      ng_dt <- data.table::data.table(
        idx    = ng_idx,
        strand = final_grps$strand[ng_idx],
        tx_s   = pmin(final_grps$rep_tss[ng_idx], final_grps$rep_tes[ng_idx]),
        tx_e   = pmax(final_grps$rep_tss[ng_idx], final_grps$rep_tes[ng_idx])
      )
      data.table::setorder(ng_dt, strand, tx_s)

      # Assign gene IDs by overlap clustering on same strand
      gene_pfx <- paste0("Gene_", p$genome_version)
      chr_ <- final_grps$chr[ng_idx[1]]
      gene_counter_chr <- chr_counter[[paste0("gene_", chr_)]] %||% 0L
      cur_strand <- ""; cur_end <- -1L; cur_gene <- ""

      for (r in seq_len(nrow(ng_dt))) {
        s <- ng_dt$strand[r]; ts <- ng_dt$tx_s[r]; te <- ng_dt$tx_e[r]
        if (s != cur_strand || ts > cur_end) {
          # New gene
          gene_counter_chr <- gene_counter_chr + 1L
          cur_gene <- paste0(gene_pfx, "_", chr_, "_", gene_counter_chr)
          cur_strand <- s
          cur_end <- te
        } else {
          cur_end <- max(cur_end, te)
        }
        final_grps[ng_dt$idx[r], gene_id := cur_gene]
      }
      chr_counter[[paste0("gene_", chr_)]] <- gene_counter_chr
    }

    # ── c) Compute annotation_status ──
    final_grps[, annotation_status := "novel"]
    final_grps[has_known == TRUE, annotation_status := {
      tss_mod <- !is.na(annotated_tss) & abs(rep_tss - annotated_tss) > 0
      tes_mod <- !is.na(annotated_tes) & abs(rep_tes - annotated_tes) > 0
      ifelse(tss_mod & tes_mod, "both_modified",
             ifelse(tss_mod, "tss_modified",
                    ifelse(tes_mod, "tes_modified", "exact")))
    }]

    # ── d) Save data-derived coords and apply correct_annotation ──
    final_grps[, data_tss := rep_tss]
    final_grps[, data_tes := rep_tes]
    if (!p$correct_annotation) {
      known_mask <- final_grps$has_known & !is.na(final_grps$annotated_tss)
      final_grps[known_mask, rep_tss := annotated_tss]
      final_grps[known_mask, rep_tes := annotated_tes]
    }

    # ── e) Write GTF rows (append) ──
    n_grps_chr <- nrow(final_grps)

    # Build transcript-level rows
    fg_tx_s <- pmin(final_grps$rep_tss, final_grps$rep_tes)
    fg_tx_e <- pmax(final_grps$rep_tss, final_grps$rep_tes)

    tx_attr <- paste0(
      'transcript_id "', final_grps$final_id, '"; ',
      'gene_id "', final_grps$gene_id, '"; ',
      'n_samples ', final_grps$n_samples, '; ',
      'match_type "', final_grps$match_type, '"; ',
      'annotation_status "', final_grps$annotation_status, '";')

    tx_dt_out <- data.table::data.table(
      V1 = final_grps$chr, V2 = "IsoMerge", V3 = "transcript",
      V4 = fg_tx_s, V5 = fg_tx_e, V6 = ".", V7 = final_grps$strand,
      V8 = ".", V9 = tx_attr,
      sort_key = seq_len(n_grps_chr)
    )

    # Build exon-level rows
    data.table::setkey(exon_dt, uid)
    exon_map <- final_grps[, .(rep_uid, final_id, gene_id, chr, strand,
                                rep_tss, rep_tes, intron_chain,
                                grp_idx = .I)]

    exon_out <- exon_dt[exon_map, on = .(uid = rep_uid), nomatch = 0,
                         .(chr = i.chr, strand = i.strand,
                           ex_start = x.start, ex_end = x.end,
                           final_id = i.final_id, gene_id = i.gene_id,
                           rep_tss = i.rep_tss, rep_tes = i.rep_tes,
                           intron_chain = i.intron_chain,
                           grp_idx = i.grp_idx)]

    data.table::setorder(exon_out, grp_idx, ex_start)

    # Save original exon coords before adjustment
    exon_out[, `:=`(orig_start = ex_start, orig_end = ex_end)]

    # Adjust first/last exon boundaries per group
    exon_out[, `:=`(
      tx_s     = pmin(rep_tss, rep_tes),
      tx_e     = pmax(rep_tss, rep_tes),
      is_first = !duplicated(grp_idx),
      is_last  = !duplicated(grp_idx, fromLast = TRUE),
      is_mono  = (intron_chain == "")
    )]

    # Mono-exon: replace exon coords entirely
    exon_out[is_mono == TRUE, `:=`(ex_start = tx_s, ex_end = tx_e)]

    # Multi-exon: adjust first and last exon
    exon_out[is_mono == FALSE & is_first == TRUE, ex_start := tx_s]
    exon_out[is_mono == FALSE & is_last == TRUE,  ex_end := tx_e]

    # Safety: revert to original coords if adjustment made start > end
    bad <- exon_out[ex_start > ex_end, .I]
    if (length(bad) > 0) {
      exon_out[bad, `:=`(ex_start = orig_start, ex_end = orig_end)]
    }
    exon_out[, `:=`(orig_start = NULL, orig_end = NULL)]

    # Exon numbering: + strand = left-to-right, - strand = right-to-left
    exon_out[, exon_rank := seq_len(.N), by = grp_idx]
    exon_out[, n_ex := .N, by = grp_idx]
    exon_out[, exon_num := ifelse(strand == "-",
                                   n_ex - exon_rank + 1L, exon_rank)]

    # Build exon attributes
    exon_out[, attr := paste0(
      'transcript_id "', final_id, '"; ',
      'gene_id "', gene_id, '"; ',
      'exon_number ', exon_num, ';')]

    exon_dt_out <- exon_out[, .(
      V1 = chr, V2 = "IsoMerge", V3 = "exon",
      V4 = ex_start, V5 = ex_end, V6 = ".", V7 = strand,
      V8 = ".", V9 = attr,
      sort_key = grp_idx + exon_rank / (n_ex + 1)
    )]

    # Combine transcript + exon rows, sort to interleave
    gtf_dt <- data.table::rbindlist(list(tx_dt_out, exon_dt_out))
    data.table::setorder(gtf_dt, sort_key)
    gtf_dt[, sort_key := NULL]

    # Append to GTF file
    data.table::fwrite(gtf_dt, out_gtf, sep = "\t", quote = FALSE,
                       col.names = FALSE, append = TRUE)
    chr_n_features <- nrow(gtf_dt)
    rm(gtf_dt, tx_dt_out, exon_dt_out, exon_out, exon_map,
       fg_tx_s, fg_tx_e, tx_attr)

    # ── f) Write tracking rows (append) ──
    tracking <- data.table::data.table(
      final_id   = final_grps$final_id,
      match_type = final_grps$match_type,
      n_samples  = final_grps$n_samples,
      samples    = collapse_list(final_grps$samples),
      src_ids    = collapse_list(final_grps$src_ids),
      known_ids  = collapse_list(final_grps$known_ids),
      chr        = final_grps$chr,
      strand     = final_grps$strand,
      tss        = final_grps$rep_tss,
      tes        = final_grps$rep_tes,
      n_exons    = final_grps$n_exons,
      intron_chain = final_grps$intron_chain
    )
    data.table::setorder(tracking, chr, tss)
    data.table::fwrite(tracking, out_track, sep = "\t", na = "NA",
                       quote = FALSE, col.names = FALSE, append = TRUE)
    rm(tracking)

    # ── g) Write id_map_long rows (append) ──
    fg_map <- final_grps[, .(cluster_id, final_id)]
    tx_dt_mapped <- merge(tx_dt, fg_map, by = "cluster_id", all.x = TRUE)
    mat_dt <- tx_dt_mapped[!is.na(final_id), .(
      tx_ids = paste(unique(transcript_id), collapse = ",")),
      by = .(final_id, sample)]
    data.table::setorder(mat_dt, final_id, sample)
    data.table::fwrite(mat_dt, out_map_long, sep = "\t", quote = FALSE,
                       col.names = FALSE, append = TRUE)

    # Accumulate id_map stats
    stats_acc$n_map_entries <- stats_acc$n_map_entries + nrow(mat_dt)
    stats_acc$n_map_final_ids <- stats_acc$n_map_final_ids +
      mat_dt[, data.table::uniqueN(final_id)]
    rm(tx_dt_mapped, mat_dt, fg_map)

    # ── h) Write exact_map rows (append) ──
    fg_id_map <- final_grps[, .(cluster_id, final_id,
                                  suggested_tss = data_tss,
                                  suggested_tes = data_tes,
                                  annotated_tss, annotated_tes)]
    fp_id_map <- merge(fp_to_cid, fg_id_map, by = "cluster_id", all.x = TRUE)

    # Count exact groups per cluster
    grp_counts <- fp_id_map[, .(group_n_exact = .N), by = cluster_id]
    fp_id_map <- merge(fp_id_map, grp_counts, by = "cluster_id", all.x = TRUE)

    # Build tss_evidence / tes_evidence
    fp_id_map[, tss_evidence := {
      ev <- character(.N)
      for (j in seq_len(.N)) {
        nr <- n_tss_reliable[j]
        ns <- n_samples[j]
        ha <- has_annotated[j]
        if (nr > 0 && ha) ev[j] <- paste0("annotation+reliable(", nr, ")")
        else if (nr > 0) ev[j] <- paste0("reliable(", nr, ")")
        else if (ha) ev[j] <- "annotation(longest)"
        else ev[j] <- paste0("longest(", ns, ")")
      }
      ev
    }]
    fp_id_map[, tes_evidence := {
      ev <- character(.N)
      for (j in seq_len(.N)) {
        nr <- n_tes_reliable[j]
        ns <- n_samples[j]
        ha <- has_annotated[j]
        if (nr > 0 && ha) ev[j] <- paste0("annotation+reliable(", nr, ")")
        else if (nr > 0) ev[j] <- paste0("reliable(", nr, ")")
        else if (ha) ev[j] <- "annotation(common)"
        else ev[j] <- paste0("common(", ns, ")")
      }
      ev
    }]

    # Build annotation_status and suggested_id for exact_map
    fp_id_map[, annotation_status := "novel"]
    fp_id_map[has_annotated == TRUE, annotation_status := {
      tss_mod <- !is.na(annotated_tss) &
        abs(suggested_tss - annotated_tss) > 0
      tes_mod <- !is.na(annotated_tes) &
        abs(suggested_tes - annotated_tes) > 0
      ifelse(tss_mod & tes_mod, "both_modified",
             ifelse(tss_mod, "tss_modified",
                    ifelse(tes_mod, "tes_modified", "exact")))
    }]

    fp_id_map[, suggested_id := final_id]
    fp_id_map[annotation_status == "tss_modified",
              suggested_id := paste0(final_id, "~tss")]
    fp_id_map[annotation_status == "tes_modified",
              suggested_id := paste0(final_id, "~tes")]
    fp_id_map[annotation_status == "both_modified",
              suggested_id := paste0(final_id, "~tss_tes")]

    # Build final exact_map
    exp_map_out <- fp_id_map[, .(
      exact_fp, final_id, suggested_id, annotation_status,
      gene_id, src_tx_ids, n_samples, samples = sample_list,
      n_tss_reliable, n_tes_reliable,
      suggested_tss, suggested_tes, annotated_tss, annotated_tes,
      tss_evidence, tes_evidence,
      tss_diff = tss_diff_to_parent, tes_diff = tes_diff_to_parent,
      group_n_exact
    )]
    exp_map_out <- unique(exp_map_out, by = "exact_fp")
    data.table::setorder(exp_map_out, final_id, tss_diff, tes_diff,
                         -n_samples)

    chr_n_seeds <- sum(exp_map_out$tss_diff == 0 &
                       exp_map_out$tes_diff == 0)
    chr_n_children <- nrow(exp_map_out) - chr_n_seeds

    data.table::fwrite(exp_map_out, out_expmap, sep = "\t", quote = FALSE,
                       col.names = FALSE, append = TRUE)
    rm(fp_id_map, fg_id_map, grp_counts, exp_map_out)

    # ── i) Accumulate stat counters ──
    stats_acc$n_known <- stats_acc$n_known + sum(final_grps$has_known)
    stats_acc$n_novel <- stats_acc$n_novel + sum(!final_grps$has_known)
    stats_acc$n_exact_match <- stats_acc$n_exact_match +
      sum(final_grps$match_type == "exact")
    stats_acc$n_fuzzy <- stats_acc$n_fuzzy +
      sum(final_grps$match_type == "fuzzy")
    stats_acc$n_annot_exact <- stats_acc$n_annot_exact +
      sum(final_grps$annotation_status == "exact")
    stats_acc$n_annot_tss_mod <- stats_acc$n_annot_tss_mod +
      sum(final_grps$annotation_status == "tss_modified")
    stats_acc$n_annot_tes_mod <- stats_acc$n_annot_tes_mod +
      sum(final_grps$annotation_status == "tes_modified")
    stats_acc$n_annot_both_mod <- stats_acc$n_annot_both_mod +
      sum(final_grps$annotation_status == "both_modified")
    stats_acc$n_annot_novel <- stats_acc$n_annot_novel +
      sum(final_grps$annotation_status == "novel")
    stats_acc$n_features <- stats_acc$n_features + chr_n_features
    stats_acc$n_seeds <- stats_acc$n_seeds + chr_n_seeds
    stats_acc$n_children <- stats_acc$n_children + chr_n_children
    stats_acc$n_merged_transcripts <- stats_acc$n_merged_transcripts +
      nrow(final_grps)

    # ── j) Free memory -- release this chromosome's data ──
    rm(final_grps, exon_dt, tx_dt, fp_to_cid)
    chr_results[[chr_name]] <- NULL  # release from results list
  }
  rm(chr_results); gc()

  t_pass2_elapsed <- (proc.time() - t_pass2)[3]
  message("  Process + write time: ", round(t_pass2_elapsed / 60, 1), " min")
  message("  Total merged transcripts: ", stats_acc$n_merged_transcripts)
  message("  Total features written: ", stats_acc$n_features)

  # ── 6. Write stats ────────────────────────────────────────────────────────
  message("\n[4] Writing stats ...")
  out_stats <- file.path(out_dir,
    paste0(p$genome_version, ".merge_stats.txt"))

  t_process <- t_pass2_elapsed

  stats_lines <- c(
    paste0("genome_version     : ", p$genome_version),
    paste0("n_samples          : ", n_total_samples),
    paste0("threads            : ", n_threads),
    paste0("min_diff_tss       : ", p$min_diff_tss, " bp"),
    paste0("min_diff_tes       : ", p$min_diff_tes, " bp"),
    paste0("merge_tss          : ", p$merge_tss, " bp"),
    paste0("merge_tes          : ", p$merge_tes, " bp"),
    paste0("mono_min_diff_tss  : ", p$mono_min_diff_tss, " bp"),
    paste0("mono_min_diff_tes  : ", p$mono_min_diff_tes, " bp"),
    paste0("mono_merge_tss_frac: ", p$mono_merge_tss_frac),
    paste0("mono_merge_tes     : ", p$mono_merge_tes, " bp"),
    paste0("min_samples        : ", p$min_samples),
    paste0("min_sample_frac    : ", p$min_sample_frac),
    paste0("seed_threshold     : ", min_samp_threshold, " samples"),
    paste0("tss_method         : ", p$tss_method),
    paste0("tes_method         : ", p$tes_method),
    paste0("correct_annotation : ", p$correct_annotation),
    paste0("n_tss_reliable     : ", n_tss_rel),
    paste0("n_tes_reliable     : ", n_tes_rel),
    "",
    paste0("split_time         : ", round(t_split, 1), " s"),
    paste0("process_time       : ", round(t_process / 60, 1), " min"),
    "",
    paste0("chromosomes        : ", length(all_chrs)),
    paste0("merged_transcripts : ", stats_acc$n_merged_transcripts),
    paste0("  known            : ", stats_acc$n_known),
    paste0("  novel            : ", stats_acc$n_novel),
    paste0("  exact            : ", stats_acc$n_exact_match),
    paste0("  fuzzy            : ", stats_acc$n_fuzzy),
    paste0("  collapsed_known  : ", length(collapsed_known)),
    "",
    paste0("annotation_status:"),
    paste0("  exact            : ", stats_acc$n_annot_exact),
    paste0("  tss_modified     : ", stats_acc$n_annot_tss_mod),
    paste0("  tes_modified     : ", stats_acc$n_annot_tes_mod),
    paste0("  both_modified    : ", stats_acc$n_annot_both_mod),
    paste0("  novel            : ", stats_acc$n_annot_novel))
  writeLines(stats_lines, out_stats)
  cat(paste(stats_lines, collapse = "\n"), "\n")

  message("  ID map: ", stats_acc$n_map_entries, " entries")
  message("  Exact map: Seeds=", stats_acc$n_seeds,
          "  Children=", stats_acc$n_children)

  # ── 7. Write collapsed_known_ids.tsv ──────────────────────────────────────
  if (length(collapsed_known) > 0) {
    message("[5] Writing collapsed_known_ids.tsv ...")
    data.table::fwrite(
      data.table::rbindlist(lapply(collapsed_known, function(x)
        data.table::data.table(
          final_id = x$final_id,
          all_known_ids = paste(x$all_ids, collapse = ","),
          n_ids = x$n_ids))),
      file.path(out_dir,
        paste0(p$genome_version, ".collapsed_known_ids.tsv")),
      sep = "\t", quote = FALSE)
  } else {
    message("[5] No collapsed known IDs to write")
  }

  # ── 8. Cleanup temp files ────────────────────────────────────────────────
  message("\n[6] Cleaning up temp files ...")
  unlink(tmp_dir, recursive = TRUE)
  message("  Removed: ", tmp_dir)

  message("\nDone.")

  # ── 9. Return IsoMergeResult object ──────────────────────────────────────
  new("IsoMergeResult",
    out_dir        = out_dir,
    genome_version = p$genome_version,
    gtf_file       = out_gtf,
    tracking_file  = out_track,
    id_map_file    = out_map_long,
    exact_map_file = out_expmap,
    stats_file     = out_stats,
    n_samples      = as.integer(n_total_samples),
    n_transcripts  = as.integer(stats_acc$n_merged_transcripts),
    n_known        = as.integer(stats_acc$n_known),
    n_novel        = as.integer(stats_acc$n_novel),
    params         = params
  )
})

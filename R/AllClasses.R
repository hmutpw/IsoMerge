# =============================================================================
# S4 Class Definitions for IsoMerge
# =============================================================================

#' IsoMergeParams — Parameters for GTF merging
#'
#' @slot genome_version Character. Genome version (e.g., "mm39", "hg38").
#' @slot min_diff_tss Numeric. Multi-exon TSS seed distance (bp).
#' @slot min_diff_tes Numeric. Multi-exon TES seed distance (bp).
#' @slot merge_tss Numeric. Multi-exon TSS absorb range (bp).
#' @slot merge_tes Numeric. Multi-exon TES absorb range (bp).
#' @slot mono_min_diff_tss Numeric. Mono-exon TSS seed distance (bp).
#' @slot mono_min_diff_tes Numeric. Mono-exon TES seed distance (bp).
#' @slot mono_merge_tss_frac Numeric. Fraction of length for mono-exon merge.
#' @slot mono_merge_tes Numeric. Mono-exon TES absorb range (bp).
#' @slot min_samples Integer. Min samples for seed eligibility.
#' @slot min_sample_frac Numeric. Min fraction for seed eligibility.
#' @slot tss_method Character. TSS coordinate method ("auto", "longest", "common").
#' @slot tes_method Character. TES coordinate method ("auto", "longest", "common").
#' @slot correct_annotation Logical. Use data-corrected coords for annotated tx.
#' @slot novel_prefix Character or NULL. Prefix for novel transcript IDs.
#' @slot threads Integer. Number of parallel threads.
#' @export
setClass("IsoMergeParams",
  slots = list(
    genome_version     = "character",
    min_diff_tss       = "numeric",
    min_diff_tes       = "numeric",
    merge_tss          = "numeric",
    merge_tes          = "numeric",
    mono_min_diff_tss  = "numeric",
    mono_min_diff_tes  = "numeric",
    mono_merge_tss_frac = "numeric",
    mono_merge_tes     = "numeric",
    min_samples        = "integer",
    min_sample_frac    = "numeric",
    tss_method         = "character",
    tes_method         = "character",
    correct_annotation = "logical",
    novel_prefix       = "character",
    threads            = "integer"
  ),
  prototype = list(
    genome_version     = "mm39",
    min_diff_tss       = 100,
    min_diff_tes       = 20,
    merge_tss          = 500,
    merge_tes          = 200,
    mono_min_diff_tss  = 200,
    mono_min_diff_tes  = 20,
    mono_merge_tss_frac = 0.3,
    mono_merge_tes     = 200,
    min_samples        = 3L,
    min_sample_frac    = 0.05,
    tss_method         = "auto",
    tes_method         = "auto",
    correct_annotation = TRUE,
    novel_prefix       = NA_character_,
    threads            = 4L
  )
)

#' IsoMergeResult — Output from gtf_merge()
#'
#' @slot out_dir Character. Output directory path.
#' @slot genome_version Character. Genome version.
#' @slot gtf_file Character. Path to merged GTF file.
#' @slot tracking_file Character. Path to id_tracking.tsv.
#' @slot id_map_file Character. Path to id_map_long.tsv.
#' @slot exact_map_file Character. Path to exact_map.tsv.
#' @slot stats_file Character. Path to merge_stats.txt.
#' @slot n_samples Integer. Number of input samples.
#' @slot n_transcripts Integer. Total merged transcripts.
#' @slot n_known Integer. Known (annotated) transcripts.
#' @slot n_novel Integer. Novel transcripts.
#' @slot params IsoMergeParams. Parameters used.
#' @export
setClass("IsoMergeResult",
  slots = list(
    out_dir         = "character",
    genome_version  = "character",
    gtf_file        = "character",
    tracking_file   = "character",
    id_map_file     = "character",
    exact_map_file  = "character",
    stats_file      = "character",
    n_samples       = "integer",
    n_transcripts   = "integer",
    n_known         = "integer",
    n_novel         = "integer",
    params          = "IsoMergeParams"
  )
)

#' ExpressionResult — Output from exp_merge()
#'
#' @slot out_dir Character. Output directory path.
#' @slot counts_file Character. Path to EM_counts_long.tsv.
#' @slot tpm_file Character. Path to EM_TPM_long.tsv.
#' @slot matrix_dir Character. Path to matrix/ directory.
#' @slot summary_file Character. Path to mapping_summary.tsv.
#' @slot n_final_ids Integer. Number of transcripts with expression.
#' @slot n_samples Integer. Number of samples processed.
#' @slot mapping_rate Numeric. Overall mapping rate (%).
#' @export
setClass("ExpressionResult",
  slots = list(
    out_dir       = "character",
    counts_file   = "character",
    tpm_file      = "character",
    matrix_dir    = "character",
    summary_file  = "character",
    n_final_ids   = "integer",
    n_samples     = "integer",
    mapping_rate  = "numeric"
  )
)

#' CompareResult — Output from gtf_compare()
#'
#' @slot out_dir Character. Output directory path.
#' @slot query_map_file Character. Path to query_map.tsv.
#' @slot target_map_file Character. Path to target_map.tsv.
#' @slot annotated_gtf Character. Path to annotated.gtf.
#' @slot stats_file Character. Path to comparison_stats.tsv.
#' @slot n_query Integer. Number of query transcripts.
#' @slot n_target Integer. Number of target transcripts.
#' @slot n_recovered Integer. Number of target transcripts recovered.
#' @slot recovery_rate Numeric. Recovery rate (%).
#' @export
setClass("CompareResult",
  slots = list(
    out_dir         = "character",
    query_map_file  = "character",
    target_map_file = "character",
    annotated_gtf   = "character",
    stats_file      = "character",
    n_query         = "integer",
    n_target        = "integer",
    n_recovered     = "integer",
    recovery_rate   = "numeric"
  )
)

#' FilterResult — Output from gtf_filter()
#'
#' @slot keep_ids Character vector. Transcript IDs that pass filter.
#' @slot summary data.table. Filter summary by category.
#' @slot n_input Integer. Input transcripts.
#' @slot n_kept Integer. Kept transcripts.
#' @slot min_samples Integer. Min samples threshold used.
#' @export
setClass("FilterResult",
  slots = list(
    keep_ids    = "character",
    summary     = "data.table",
    n_input     = "integer",
    n_kept      = "integer",
    min_samples = "integer"
  ),
  contains = "VIRTUAL"  # remove VIRTUAL after data.table import resolved
)

# Use setOldClass for data.table compatibility
setOldClass("data.table")

#' FilterResult — concrete class
#' @export
setClass("FilterResult",
  slots = list(
    keep_ids    = "character",
    summary     = "data.table",
    n_input     = "integer",
    n_kept      = "integer",
    min_samples = "integer"
  )
)

# ── Show methods ─────────────────────────────────────────────────────────────

#' @export
setMethod("show", "IsoMergeResult", function(object) {
  cat("IsoMerge Result\n")
  cat("  Genome:       ", object@genome_version, "\n")
  cat("  Samples:      ", object@n_samples, "\n")
  cat("  Transcripts:  ", object@n_transcripts, "\n")
  cat("  Known:        ", object@n_known, "\n")
  cat("  Novel:        ", object@n_novel, "\n")
  cat("  Output:       ", object@out_dir, "\n")
})

#' @export
setMethod("show", "ExpressionResult", function(object) {
  cat("Expression Result\n")
  cat("  Samples:      ", object@n_samples, "\n")
  cat("  Transcripts:  ", object@n_final_ids, "\n")
  cat("  Mapping rate: ", object@mapping_rate, "%\n")
  cat("  Output:       ", object@out_dir, "\n")
})

#' @export
setMethod("show", "CompareResult", function(object) {
  cat("Compare Result\n")
  cat("  Query:        ", object@n_query, "\n")
  cat("  Target:       ", object@n_target, "\n")
  cat("  Recovered:    ", object@n_recovered, " (",
      round(object@recovery_rate, 1), "%)\n")
  cat("  Output:       ", object@out_dir, "\n")
})

#' @export
setMethod("show", "FilterResult", function(object) {
  cat("Filter Result\n")
  cat("  Input:        ", object@n_input, "\n")
  cat("  Kept:         ", object@n_kept, " (",
      round(object@n_kept / object@n_input * 100, 1), "%)\n")
  cat("  min_samples:  ", object@min_samples, "\n")
})

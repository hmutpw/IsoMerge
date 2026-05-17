# =============================================================================
# Generic function definitions for IsoMerge
# =============================================================================

#' Merge per-sample GTF files into unified transcriptome
#'
#' @param gtf_list Path to GTF list file (sample\\tpath\\treliability)
#' @param out_dir Output directory
#' @param params IsoMergeParams object or NULL for defaults
#' @param genome_version Genome version string
#' @param threads Number of parallel threads
#' @param ... Additional parameters passed to IsoMergeParams
#' @return IsoMergeResult object
#' @export
setGeneric("gtf_merge", function(gtf_list, out_dir, params = NULL,
                                  genome_version = "mm39", threads = 4L, ...)
  standardGeneric("gtf_merge"))

#' Collapse expression values to merged transcript IDs
#'
#' @param count_list Path to count list file (sample\\tpath)
#' @param id_map_long Path to id_map_long.tsv or IsoMergeResult object
#' @param out_dir Output directory
#' @param tx_col Column name for transcript ID
#' @param count_col Column name for expression count
#' @param threads Number of parallel threads
#' @return ExpressionResult object
#' @export
setGeneric("exp_merge", function(count_list, id_map_long, out_dir,
                                  tx_col = "transcript_id",
                                  count_col = "em_count",
                                  threads = 4L)
  standardGeneric("exp_merge"))

#' Compare two GTF/GFF files
#'
#' @param query Path to query GTF/GFF file
#' @param target Path to target GTF/GFF file
#' @param out_dir Output directory
#' @param gffcompare Path to gffcompare binary
#' @param gffcompare_opts Additional gffcompare options
#' @param add_to_gtf Write annotated GTF
#' @param bidirectional Compare both directions
#' @return CompareResult object
#' @export
setGeneric("gtf_compare", function(query, target, out_dir,
                                    gffcompare = "gffcompare",
                                    gffcompare_opts = "",
                                    add_to_gtf = TRUE,
                                    bidirectional = FALSE)
  standardGeneric("gtf_compare"))

#' Filter transcripts by expression and class code
#'
#' @param tracking Path to id_tracking.tsv or IsoMergeResult object
#' @param expression Path to EM_counts_long.tsv or ExpressionResult object
#' @param query_map Path to query_map.tsv or CompareResult object (optional)
#' @param min_samples Minimum samples for novel transcripts
#' @param keep_class Class codes to keep (character vector)
#' @param remove_class Class codes to remove (character vector)
#' @param samples Sample IDs for group-specific filtering (character vector)
#' @return FilterResult object
#' @export
setGeneric("gtf_filter", function(tracking, expression,
                                   query_map = NULL,
                                   min_samples = 2L,
                                   keep_class = NULL,
                                   remove_class = NULL,
                                   samples = NULL)
  standardGeneric("gtf_filter"))

#' Extract GTF and expression for selected transcript IDs
#'
#' @param merged_gtf Path to merged GTF or IsoMergeResult/CompareResult object
#' @param keep_ids Character vector of transcript IDs to extract
#' @param expression Path to EM_counts_long.tsv or ExpressionResult object
#' @param out_dir Output directory
#' @param n_total_samples Total samples for pct_detected calculation
#' @return Character. Path to filtered GTF file.
#' @export
setGeneric("gtf_extract", function(merged_gtf, keep_ids, expression,
                                    out_dir, n_total_samples = NULL)
  standardGeneric("gtf_extract"))

#' Build tissue metadata database
#'
#' @param metadata Path to sample metadata TSV
#' @param out_dir Output directory
#' @return data.table with tissue combinations
#' @export
setGeneric("tissue_db", function(metadata, out_dir)
  standardGeneric("tissue_db"))

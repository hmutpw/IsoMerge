\name{exp_merge}
\alias{exp_merge}
\alias{exp_merge,character,character,character-method}
\title{Collapse Expression Values to Merged Transcript IDs}
\description{
  Maps per-sample expression quantification (e.g. IsoQuant EM counts) to
  the merged transcript IDs produced by \code{\link{gtf_merge}}.  For each
  sample the function reads the original count file, joins transcript IDs
  to merged IDs via the \code{id_map_long.tsv} lookup table, and aggregates
  expression values (EM counts, TPM, total counts, unique counts, certainty,
  and multimapping rate) by summing counts and computing weighted means
  where appropriate.

  Outputs include a long-format count table, a long-format TPM table, a
  per-sample mapping summary, and sparse Matrix Market files suitable for
  downstream analysis in R or Python.
}
\usage{
exp_merge(count_list, id_map_long, out_dir,
          tx_col = "transcript_id", count_col = "em_count",
          threads = 4L)
}
\arguments{
  \item{count_list}{
    Character.
    Path to a 2-column tab-separated file: sample name and path to the
    sample's expression count file.  Each count file must be a
    tab-separated table with at least a transcript ID column and a count
    column.
  }

  \item{id_map_long}{
    Character.
    Path to the \code{id_map_long.tsv} file produced by
    \code{\link{gtf_merge}}.  This table maps
    (final_id, sample) pairs to comma-separated original transcript IDs.
  }

  \item{out_dir}{
    Character.
    Output directory (created if needed).  The following files are written:
    \code{EM_counts_long.tsv},
    \code{EM_TPM_long.tsv},
    \code{mapping_summary.tsv}, and
    a \code{matrix/} subdirectory containing \code{counts.mtx},
    \code{tpm.mtx}, \code{features.tsv}, and \code{samples.tsv}.
  }

  \item{tx_col}{
    Character.
    Column name for the transcript ID in each count file
    (default \code{"transcript_id"}).  If the column is not found the
    first column is used.
  }

  \item{count_col}{
    Character.
    Column name for the expression count in each count file
    (default \code{"em_count"}).  If not found, the function searches for
    \code{"NumReads"}, \code{"count"}, or \code{"counts"} and falls back
    to the second column.
  }

  \item{threads}{
    Integer.
    Number of parallel threads for reading and mapping count files
    (default \code{4L}).
  }
}
\value{
  An \code{\linkS4class{ExpressionResult}} object with slots:
  \describe{
    \item{\code{out_dir}}{Output directory path.}
    \item{\code{counts_file}}{Path to \code{EM_counts_long.tsv}.}
    \item{\code{tpm_file}}{Path to \code{EM_TPM_long.tsv}.}
    \item{\code{matrix_dir}}{Path to the \code{matrix/} directory.}
    \item{\code{summary_file}}{Path to \code{mapping_summary.tsv}.}
    \item{\code{n_final_ids}}{Number of merged transcript IDs with expression.}
    \item{\code{n_samples}}{Number of samples successfully processed.}
    \item{\code{mapping_rate}}{Overall mapping rate (percent).}
  }
}
\details{
  The aggregation logic for each merged transcript ID within a sample:
  \itemize{
    \item \code{em_count}: sum of all source transcripts.
    \item \code{tpm}: sum of all source transcripts.
    \item \code{total_count}, \code{unique_count}: sum (if present).
    \item \code{certainty}, \code{multimapping_rate}: weighted mean by
      \code{em_count} (if present).
    \item \code{n_source_tx}: number of original transcript IDs that
      contributed.
  }

  The sparse matrix output uses the Matrix Market format
  (\code{\link[Matrix]{writeMM}}) with features (rows) as merged
  transcript IDs and columns as samples.
}
\examples{
\dontrun{
## After running gtf_merge
merge_result <- gtf_merge("samples.tsv", "merge_out/")

## Collapse expression
expr_result <- exp_merge("count_list.tsv",
                         merge_result@id_map_file,
                         "expr_out/", threads = 8L)
show(expr_result)
}
}
\seealso{
  \code{\link{gtf_merge}},
  \code{\linkS4class{ExpressionResult}},
  \code{\link{gtf_filter}},
  \code{\link{gtf_extract}}
}
\keyword{methods}

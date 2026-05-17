\name{gtf_extract}
\alias{gtf_extract}
\alias{gtf_extract,character,character,character,character-method}
\title{Extract GTF and Expression for Selected Transcript IDs}
\description{
  Extracts a subset of transcripts from a merged GTF and its associated
  expression files, retaining only the transcript IDs specified in
  \code{keep_ids} (typically obtained from \code{\link{gtf_filter}}).

  For each retained transcript a \code{pct_detected} attribute is
  computed (the percentage of total samples in which the transcript has
  \code{em_count >= 1}) and appended to the transcript line in the
  output GTF.

  The function also filters the long-format expression count file and,
  if present, the TPM file, writing them to the output directory.
}
\usage{
gtf_extract(merged_gtf, keep_ids, expression, out_dir,
            n_total_samples = NULL)
}
\arguments{
  \item{merged_gtf}{
    Character.
    Path to the merged GTF file produced by \code{\link{gtf_merge}}.
  }

  \item{keep_ids}{
    Character vector.
    Transcript IDs to extract.  Typically the \code{keep_ids} slot from
    a \code{\linkS4class{FilterResult}} object.
  }

  \item{expression}{
    Character.
    Path to the \code{EM_counts_long.tsv} file produced by
    \code{\link{exp_merge}}.
  }

  \item{out_dir}{
    Character.
    Output directory (created if needed).  Files written:
    \code{filtered.gtf},
    \code{filtered_counts_long.tsv}, and
    \code{filtered_tpm_long.tsv} (if the TPM file exists alongside the
    expression file).
  }

  \item{n_total_samples}{
    Integer or \code{NULL}.
    Total number of samples used to compute \code{pct_detected}.  If
    \code{NULL} (default), the number of unique samples is determined
    from the expression file.
  }
}
\value{
  Character.  The path to the filtered GTF file
  (\code{filtered.gtf}), returned invisibly.
}
\examples{
\dontrun{
## After filtering
filt <- gtf_filter("id_tracking.tsv", "EM_counts_long.tsv",
                   min_samples = 3L)

## Extract filtered GTF and expression
out_gtf <- gtf_extract("merged.gtf",
                        filt@keep_ids,
                        "EM_counts_long.tsv",
                        "filtered_out/")
}
}
\seealso{
  \code{\link{gtf_merge}},
  \code{\link{exp_merge}},
  \code{\link{gtf_filter}},
  \code{\linkS4class{FilterResult}}
}
\keyword{methods}

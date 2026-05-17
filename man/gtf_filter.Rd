\name{gtf_filter}
\alias{gtf_filter}
\alias{gtf_filter,character,character-method}
\title{Filter Transcripts by Expression and Class Code}
\description{
  Filters merged transcripts by combining expression evidence and
  structural classification codes.  Transcripts are classified into
  three categories -- \emph{known}, \emph{novel}, and \emph{spikein} --
  and different filter rules are applied to each:

  \describe{
    \item{known}{Annotated transcripts (IDs matching ENSMUST, ENST, NM_,
      XM_, NR_, XR_ patterns, or transcripts with non-empty
      \code{known_ids} in the tracking file).
      Kept if expressed in at least 1 sample (\code{em_count >= 1}).}
    \item{novel}{All other transcripts.
      Kept if expressed in at least \code{min_samples} samples.}
    \item{spikein}{Transcripts with IDs matching SIRV, ERCC, DQ, or EF
      prefixes.  Always kept regardless of expression.}
  }

  Optionally, class codes from \code{\link{gtf_compare}} can be used to
  further restrict which transcripts pass the filter via the
  \code{keep_class} (whitelist) and \code{remove_class} (blacklist)
  arguments.  When \code{samples} is provided, expression is evaluated
  only among the specified subset of samples (useful for
  tissue-specific filtering).
}
\usage{
gtf_filter(tracking, expression,
           query_map = NULL,
           min_samples = 2L,
           keep_class = NULL,
           remove_class = NULL,
           samples = NULL)
}
\arguments{
  \item{tracking}{
    Character.
    Path to the \code{id_tracking.tsv} file produced by
    \code{\link{gtf_merge}}.
  }

  \item{expression}{
    Character.
    Path to the \code{EM_counts_long.tsv} file produced by
    \code{\link{exp_merge}}.  Must contain \code{final_id},
    \code{sample}, and \code{em_count} columns.
  }

  \item{query_map}{
    Character or \code{NULL}.
    Optional path to \code{query_map.tsv} produced by
    \code{\link{gtf_compare}}.  When provided, class codes are joined
    to the tracking data and the \code{keep_class}/\code{remove_class}
    filters become active.  Default \code{NULL} (no class-code
    filtering).
  }

  \item{min_samples}{
    Integer.
    Minimum number of samples in which a \emph{novel} transcript must be
    expressed (\code{em_count >= 1}) to be retained (default \code{2L}).
    Known transcripts require only 1 sample.
  }

  \item{keep_class}{
    Character vector or \code{NULL}.
    If provided, only transcripts with a class code in this set are
    retained (after passing expression filters).
    Requires \code{query_map} to be supplied.
    Default \code{NULL} (no whitelist).
  }

  \item{remove_class}{
    Character vector or \code{NULL}.
    If provided, transcripts with a class code in this set are removed
    even if they pass expression filters.
    Requires \code{query_map} to be supplied.
    Default \code{NULL} (no blacklist).
  }

  \item{samples}{
    Character vector or \code{NULL}.
    If provided, expression evidence is evaluated only among these
    sample IDs.  A single comma-separated string is also accepted.
    Default \code{NULL} (use all samples).
  }
}
\value{
  A \code{\linkS4class{FilterResult}} object with slots:
  \describe{
    \item{\code{keep_ids}}{Character vector of transcript IDs that pass
      the filter.}
    \item{\code{summary}}{A \code{data.table} summarising filter results
      by transcript category (\code{known}, \code{novel},
      \code{spikein}, \code{TOTAL}) with columns \code{tx_class},
      \code{total}, \code{kept}, \code{removed}, and
      \code{pct_kept}.}
    \item{\code{n_input}}{Total number of input transcripts.}
    \item{\code{n_kept}}{Number of transcripts retained.}
    \item{\code{min_samples}}{The \code{min_samples} threshold used.}
  }
}
\examples{
\dontrun{
## Basic filter: keep known if expressed, novel if in >= 3 samples
filt <- gtf_filter("id_tracking.tsv",
                   "EM_counts_long.tsv",
                   min_samples = 3L)
show(filt)
length(filt@keep_ids)

## With class-code filtering (remove intergenic and antisense)
filt <- gtf_filter("id_tracking.tsv",
                   "EM_counts_long.tsv",
                   query_map = "query_map.tsv",
                   min_samples = 3L,
                   remove_class = c("u", "x", "s"))

## Tissue-specific filtering
filt <- gtf_filter("id_tracking.tsv",
                   "EM_counts_long.tsv",
                   min_samples = 2L,
                   samples = c("brain_rep1", "brain_rep2",
                               "brain_rep3"))
}
}
\seealso{
  \code{\link{gtf_merge}},
  \code{\link{exp_merge}},
  \code{\link{gtf_compare}},
  \code{\linkS4class{FilterResult}},
  \code{\link{gtf_extract}}
}
\keyword{methods}

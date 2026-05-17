\name{IsoMergeParams-class}
\alias{IsoMergeParams-class}
\alias{IsoMergeParams}
\docType{class}
\title{Class \code{IsoMergeParams} -- Parameters for GTF Merging}
\description{
  An S4 class that holds all tuneable parameters for
  \code{\link{gtf_merge}}.  An instance can be passed directly via
  the \code{params} argument, or individual slots can be supplied
  as \code{\dots} arguments and the object will be built automatically.
}
\section{Slots}{
  \describe{
    \item{\code{genome_version}}{
      Character.
      Genome assembly version (e.g. \code{"mm39"}, \code{"hg38"}).
      Used for output file naming and novel transcript ID prefixes.
      Default \code{"mm39"}.
    }

    \item{\code{min_diff_tss}}{
      Numeric.
      Minimum distance (bp) between multi-exon seed TSS coordinates.
      Two seeds must differ by at least this amount at the TSS to be
      considered distinct.
      Default \code{100}.
    }

    \item{\code{min_diff_tes}}{
      Numeric.
      Minimum distance (bp) between multi-exon seed TES coordinates.
      Default \code{20}.
    }

    \item{\code{merge_tss}}{
      Numeric.
      Maximum TSS distance (bp) for absorbing a non-seed multi-exon
      transcript into a seed cluster.
      Default \code{500}.
    }

    \item{\code{merge_tes}}{
      Numeric.
      Maximum TES distance (bp) for absorbing a non-seed multi-exon
      transcript into a seed cluster.
      Default \code{200}.
    }

    \item{\code{mono_min_diff_tss}}{
      Numeric.
      Minimum TSS distance (bp) between mono-exon seed transcripts.
      Default \code{200}.
    }

    \item{\code{mono_min_diff_tes}}{
      Numeric.
      Minimum TES distance (bp) between mono-exon seed transcripts.
      Default \code{20}.
    }

    \item{\code{mono_merge_tss_frac}}{
      Numeric.
      Fraction of the median mono-exon transcript length used as the
      TSS merge range (clamped to 100--3000 bp).
      Default \code{0.3}.
    }

    \item{\code{mono_merge_tes}}{
      Numeric.
      Maximum TES distance (bp) for absorbing a mono-exon transcript.
      Default \code{200}.
    }

    \item{\code{min_samples}}{
      Integer.
      Minimum number of samples in which a novel transcript must appear
      to be eligible as a seed.  The effective seed threshold is
      \code{max(min_samples, ceiling(n_total * min_sample_frac))}.
      Default \code{3L}.
    }

    \item{\code{min_sample_frac}}{
      Numeric.
      Minimum fraction of total samples for seed eligibility.
      Default \code{0.05}.
    }

    \item{\code{tss_method}}{
      Character.
      Method for choosing the representative TSS coordinate.
      One of \code{"auto"} (use most common among reliable samples,
      fall back to longest), \code{"longest"} (always use the most
      upstream coordinate), or \code{"common"} (always use the most
      frequent coordinate).
      Default \code{"auto"}.
    }

    \item{\code{tes_method}}{
      Character.
      Method for choosing the representative TES coordinate.
      Same options as \code{tss_method}, but the auto fallback for TES
      is \code{"common"}.
      Default \code{"auto"}.
    }

    \item{\code{correct_annotation}}{
      Logical.
      If \code{TRUE} (default), data-derived TSS/TES coordinates are
      used even for annotated transcripts when they differ from the
      reference annotation.  If \code{FALSE}, annotated coordinates are
      preserved.
    }

    \item{\code{novel_prefix}}{
      Character or \code{NA}.
      Prefix for novel transcript IDs (e.g. \code{"Tx_mm39"}).  When
      \code{NA} (default), the prefix is set to
      \code{paste0("Tx_", genome_version)}.
    }

    \item{\code{threads}}{
      Integer.
      Number of parallel threads.
      Default \code{4L}.
    }
  }
}
\examples{
\dontrun{
## Create with custom parameters
p <- new("IsoMergeParams",
         genome_version = "hg38",
         min_diff_tss = 50,
         merge_tss = 300,
         min_samples = 5L,
         threads = 16L)

## Pass to gtf_merge
result <- gtf_merge("samples.tsv", "output/", params = p)
}
}
\seealso{
  \code{\link{gtf_merge}},
  \code{\linkS4class{IsoMergeResult}}
}
\keyword{classes}

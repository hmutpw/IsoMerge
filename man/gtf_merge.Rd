\name{gtf_merge}
\alias{gtf_merge}
\alias{gtf_merge,character,character-method}
\title{Merge Per-Sample GTF Files into a Unified Transcriptome}
\description{
  Merges per-sample GTF files from long-read RNA-seq pipelines (IsoQuant,

  StringTie, FLAIR) into a unified transcriptome annotation.  The algorithm
  proceeds in three stages:

  \enumerate{
    \item \strong{Intron chain fingerprinting.}
      Each transcript is assigned a structure fingerprint based on its
      intron chain (donor--acceptor pairs).  Transcripts sharing the same
      intron chain on the same chromosome and strand are grouped together.
      Mono-exon transcripts receive an empty intron chain and are grouped
      separately.

    \item \strong{Seed-based clustering.}
      Within each structure group the algorithm selects \emph{seed}
      transcripts -- annotated transcripts and novel transcripts present in
      at least \code{min_samples} (or \code{min_sample_frac} of all samples,
      whichever is larger).
      Seeds are chosen greedily by descending annotation status and sample
      count, requiring a minimum TSS/TES distance
      (\code{min_diff_tss}/\code{min_diff_tes}) between seeds.
      Remaining transcripts are absorbed into the nearest seed within the
      merge range (\code{merge_tss}/\code{merge_tes}).
      Unassigned transcripts form independent singletons.

    \item \strong{Hybrid architecture for scalability.}
      Input GTFs are pre-split by chromosome with \code{awk}.  All
      chromosomes are then processed in parallel via \code{mclapply}
      (one forked worker per chromosome), and each chromosome's output is
      written sequentially and freed.  Peak memory is approximately 40 GB
      for 1 500+ samples / 10 M+ transcripts.
  }

  Coordinate selection is \emph{reliability-aware}: when the TSS or TES is
  flagged as reliable the most common coordinate is chosen; when unreliable
  the longest coordinate is chosen.  The method
  (\code{tss_method}/\code{tes_method}) can be overridden to
  \code{"longest"} or \code{"common"} for all samples.
}
\usage{
gtf_merge(gtf_list, out_dir, params = NULL,
          genome_version = "mm39", threads = 4L, ...)
}
\arguments{
  \item{gtf_list}{
    Character.
    Path to a 2--3 column tab-separated file listing the input samples.
    Column 1: sample name.
    Column 2: path to the sample GTF file.
    Column 3 (optional): TSS/TES reliability flags as
    \code{"tss_reliable,tes_reliable"} (each 0 or 1; default \code{"0,1"}
    for standard PacBio data where the TES is reliable but the TSS is not).
  }

  \item{out_dir}{
    Character.
    Output directory (created if it does not exist).  The following files
    are written:
    \code{<genome>.merged.gtf},
    \code{<genome>.id_tracking.tsv},
    \code{<genome>.id_map_long.tsv},
    \code{<genome>.exact_map.tsv},
    \code{<genome>.merge_stats.txt}, and
    \code{<genome>.collapsed_known_ids.tsv}.
  }

  \item{params}{
    An \code{\linkS4class{IsoMergeParams}} object, or \code{NULL} (default)
    to build one from the remaining arguments.
  }

  \item{genome_version}{
    Character.
    Genome assembly version used for output file naming and novel transcript
    ID prefixes (default \code{"mm39"}).
  }

  \item{threads}{
    Integer.
    Number of parallel threads for \code{mclapply} (default \code{4L}).
  }

  \item{\dots}{
    Additional arguments forwarded to the \code{\linkS4class{IsoMergeParams}}
    constructor when \code{params = NULL}.  Accepted names include
    \code{min_diff_tss}, \code{min_diff_tes}, \code{merge_tss},
    \code{merge_tes}, \code{mono_min_diff_tss}, \code{mono_min_diff_tes},
    \code{mono_merge_tss_frac}, \code{mono_merge_tes}, \code{min_samples},
    \code{min_sample_frac}, \code{tss_method}, \code{tes_method},
    \code{correct_annotation}, and \code{novel_prefix}.
  }
}
\value{
  An \code{\linkS4class{IsoMergeResult}} object containing paths to all
  output files and summary statistics (number of samples, merged transcripts,
  known/novel counts, and the \code{IsoMergeParams} used).
}
\details{
  The GTF list file has up to 3 tab-separated columns:
  \enumerate{
    \item Sample name
    \item Path to GTF file
    \item TSS/TES reliability flags (e.g., \code{"0,1"} for standard PacBio)
  }

  When \code{correct_annotation = TRUE} (default), data-derived TSS/TES
  coordinates are used for annotated transcripts whose observed coordinates
  differ from the reference.  A suffix (\code{~tss}, \code{~tes}, or
  \code{~tss_tes}) is appended to the \code{suggested_id} in the
  exact map to flag such corrections.

  Mono-exon transcripts use separate distance parameters
  (\code{mono_min_diff_tss}, \code{mono_min_diff_tes}) and a
  length-proportional merge range controlled by
  \code{mono_merge_tss_frac} (fraction of median transcript length,

  clamped to 100--3000 bp).
}
\examples{
\dontrun{
## Basic merge with default parameters
result <- gtf_merge("samples.tsv", "output/",
                    genome_version = "mm39", threads = 8L)
show(result)

## Custom merge distances
result <- gtf_merge("samples.tsv", "output/",
                    genome_version = "hg38", threads = 16L,
                    min_diff_tss = 50, merge_tss = 300,
                    min_samples = 5L)

## Using a pre-built IsoMergeParams object
p <- new("IsoMergeParams", genome_version = "mm39",
         min_diff_tss = 100, merge_tss = 500, threads = 8L)
result <- gtf_merge("samples.tsv", "output/", params = p)
}
}
\seealso{
  \code{\linkS4class{IsoMergeParams}},
  \code{\linkS4class{IsoMergeResult}},
  \code{\link{exp_merge}},
  \code{\link{gtf_compare}},
  \code{\link{gtf_filter}},
  \code{\link{gtf_extract}}
}
\keyword{methods}

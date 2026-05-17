\name{tissue_db}
\alias{tissue_db}
\alias{tissue_db,character,character-method}
\title{Build Tissue Metadata Database}
\description{
  Reads a sample metadata file and builds a hierarchical tissue
  combination database suitable for tissue-specific filtering with
  \code{\link{gtf_filter}}.

  The function auto-groups samples into tissue groups (Brain, Heart,

  Liver, Muscle, Kidney, etc.) and sample classes (Tissue, Cell_Line,
  Primary_Cell), then generates a table of all meaningful sample
  combinations at multiple levels of granularity:

  \describe{
    \item{L5_all}{All samples combined.}
    \item{L4_class}{Grouped by sample class (e.g. all Tissue samples).}
    \item{L2_tissue}{Grouped by tissue (e.g. Brain -- all subtypes).}
    \item{L3_tissue_class}{Grouped by tissue and sample class
      (e.g. Brain_Tissue, Brain_Cell_Line), when at least 2 samples
      exist.}
  }

  Each combination is annotated with a quality recommendation based on
  sample count: Excellent (>= 20), Good (>= 10), Acceptable (>= 5),
  Low (>= 2), or Insufficient (< 2).
}
\usage{
tissue_db(metadata, out_dir)
}
\arguments{
  \item{metadata}{
    Character.
    Path to a tab-separated metadata file.  Must contain a
    \code{Sample_ID_adjusted} column.  Optional columns:
    \code{Biosample_tissue} (tissue name) and
    \code{Biosample_class} (e.g. \code{"tissue"},
    \code{"cell line"}, \code{"primary cell"}).
    If these columns are absent the function assigns \code{"Unknown"}.
  }

  \item{out_dir}{
    Character.
    Output directory (created if needed).  Two files are written:
    \code{tissue_combinations.tsv} (the full combination table) and
    \code{tissue_db.tsv} (per-sample tissue assignments).
  }
}
\value{
  A \code{data.table} (returned invisibly) with columns:
  \describe{
    \item{\code{level}}{Hierarchy level (L5_all, L4_class, L3_tissue_class,
      L2_tissue).}
    \item{\code{name}}{Group name.}
    \item{\code{parent}}{Parent group name.}
    \item{\code{n_samples}}{Number of samples in the group.}
    \item{\code{description}}{Human-readable description.}
    \item{\code{sample_ids}}{Comma-separated sample IDs.}
    \item{\code{recommendation}}{Quality recommendation.}
  }
}
\details{
  Tissue auto-grouping is performed by case-insensitive pattern matching
  on the \code{Biosample_tissue} column.  Supported patterns include:
  brain, heart, liver, muscle, kidney, ovary, testis, large intestine,
  spleen/lymph, adrenal, embryo, eye/retina, bone marrow, thymus, lung,
  peripheral blood, and pooled.  Unmatched tissues are labelled
  \code{"Other"}.
}
\examples{
\dontrun{
## Build tissue database from metadata
combos <- tissue_db("sample_metadata.tsv", "tissue_out/")

## Use with gtf_filter for tissue-specific filtering
brain_ids <- strsplit(
  combos[name == "Brain", sample_ids], ",")[[1]]
filt <- gtf_filter("id_tracking.tsv",
                   "EM_counts_long.tsv",
                   min_samples = 2L,
                   samples = brain_ids)
}
}
\seealso{
  \code{\link{gtf_filter}},
  \code{\link{gtf_extract}}
}
\keyword{methods}

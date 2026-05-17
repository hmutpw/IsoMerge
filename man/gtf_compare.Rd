\name{gtf_compare}
\alias{gtf_compare}
\alias{gtf_compare,character,character,character-method}
\title{Compare Two GTF/GFF Files with SQANTI-Style Classification}
\description{
  Compares a query GTF/GFF file against a target (reference) GTF/GFF
  file using \code{gffcompare} and produces SQANTI-style structural
  classification codes for every query transcript.

  The function builds an annotation lookup from the target file
  (extracting gene name, gene type, transcript name, transcript type,
  and transcript support level), runs \code{gffcompare} in the forward
  direction, and constructs a \code{query_map} (query-centric) and a
  \code{target_map} (reference-centric recovery table).
  Optionally, a reverse comparison can be performed to assess
  bidirectional concordance.
}
\usage{
gtf_compare(query, target, out_dir,
            gffcompare = "gffcompare",
            gffcompare_opts = "",
            add_to_gtf = TRUE,
            bidirectional = FALSE)
}
\arguments{
  \item{query}{
    Character.
    Path to the query GTF or GFF file (e.g. the merged GTF from
    \code{\link{gtf_merge}}).
  }

  \item{target}{
    Character.
    Path to the reference GTF or GFF file (e.g. GENCODE or RefSeq
    annotation).  Both GTF and GFF3 formats are auto-detected.
  }

  \item{out_dir}{
    Character.
    Output directory (created if needed).  Files written:
    \code{query_map.tsv},
    \code{target_map.tsv},
    \code{comparison_stats.tsv},
    \code{annotated.gtf} (if \code{add_to_gtf = TRUE}), and
    \code{reverse_map.tsv} (if \code{bidirectional = TRUE}).
  }

  \item{gffcompare}{
    Character.
    Path to the \code{gffcompare} binary (default \code{"gffcompare"},
    assumed on \code{PATH}).
  }

  \item{gffcompare_opts}{
    Character.
    Additional command-line options passed to \code{gffcompare}
    (default \code{""}).  For example \code{"-M -N"} to discard
    single-exon transfrags or \code{"-T"} to suppress contained
    transcripts.
  }

  \item{add_to_gtf}{
    Logical.
    If \code{TRUE} (default), write an annotated GTF that adds
    \code{class_code}, \code{class_description},
    \code{ref_transcript_id}, \code{gene_name}, \code{transcript_type},
    and \code{transcript_support_level} attributes to each transcript
    line in the query GTF.
  }

  \item{bidirectional}{
    Logical.
    If \code{TRUE}, also run the reverse comparison (target as query,
    query as reference) and write \code{reverse_map.tsv}
    (default \code{FALSE}).
  }
}
\value{
  A \code{\linkS4class{CompareResult}} object with slots:
  \describe{
    \item{\code{out_dir}}{Output directory path.}
    \item{\code{query_map_file}}{Path to \code{query_map.tsv}.}
    \item{\code{target_map_file}}{Path to \code{target_map.tsv}.}
    \item{\code{annotated_gtf}}{Path to annotated GTF (empty string if
      \code{add_to_gtf = FALSE}).}
    \item{\code{stats_file}}{Path to \code{comparison_stats.tsv}.}
    \item{\code{n_query}}{Number of query transcripts.}
    \item{\code{n_target}}{Number of target transcripts.}
    \item{\code{n_recovered}}{Number of target transcripts recovered
      (matched by at least one query transcript).}
    \item{\code{recovery_rate}}{Recovery rate as a percentage.}
  }
}
\details{
  The following class codes are assigned by \code{gffcompare} and mapped
  to SQANTI-style descriptions:

  \tabular{lcl}{
    \strong{Code} \tab \strong{Description} \tab \strong{Meaning} \cr
    \code{=} \tab FSM \tab Full Splice Match -- all introns match \cr
    \code{~} \tab FSM_antisense \tab FSM on the antisense strand \cr
    \code{c} \tab ISM \tab Incomplete Splice Match -- subset of introns \cr
    \code{k} \tab NIC \tab Novel In Catalog -- known splice sites,
      novel combination \cr
    \code{j} \tab NNC \tab Novel Not in Catalog -- at least one novel
      splice site \cr
    \code{m} \tab Retained_Intron \tab Retained intron relative to
      reference \cr
    \code{n} \tab Novel_Intronic \tab Located entirely within a reference
      intron \cr
    \code{e} \tab Mono-exon_Overlap \tab Single-exon overlap with a
      multi-exon reference \cr
    \code{o} \tab Exonic_Overlap \tab Generic exonic overlap \cr
    \code{i} \tab Intronic \tab Entirely within a reference intron, no
      exonic overlap \cr
    \code{p} \tab Polymerase_Run-on \tab Possible polymerase run-on \cr
    \code{x} \tab Antisense \tab Antisense to a reference transcript \cr
    \code{s} \tab Antisense_Intronic \tab Antisense and intronic \cr
    \code{y} \tab Intron_Retention \tab Contains a reference intron \cr
    \code{r} \tab Repeat_Associated \tab Repeat-associated transcript \cr
    \code{u} \tab Intergenic \tab No overlap with any reference
      transcript \cr
    \code{.} \tab Unclassified \tab Not classified \cr
  }
}
\examples{
\dontrun{
## Compare merged GTF to GENCODE annotation
cmp <- gtf_compare("merged.gtf",
                    "gencode.vM33.annotation.gtf",
                    "compare_out/")
show(cmp)

## With custom gffcompare options
cmp <- gtf_compare("merged.gtf",
                    "gencode.vM33.annotation.gtf",
                    "compare_out/",
                    gffcompare_opts = "-M -N")

## Bidirectional comparison
cmp <- gtf_compare("merged.gtf",
                    "gencode.vM33.annotation.gtf",
                    "compare_out/",
                    bidirectional = TRUE)
}
}
\seealso{
  \code{\link{gtf_merge}},
  \code{\linkS4class{CompareResult}},
  \code{\link{gtf_filter}},
  \code{\link{gtf_extract}}
}
\keyword{methods}

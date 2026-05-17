#!/usr/bin/env Rscript
# CLI wrapper for IsoMerge::gtf_compare()
suppressPackageStartupMessages(library(IsoMerge))

args <- commandArgs(trailingOnly = TRUE)
p <- list(query = NULL, target = NULL, out_dir = NULL,
          gffcompare = "gffcompare", gffcompare_opts = "",
          add_to_gtf = TRUE, bidirectional = FALSE)
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (i < length(args) && !grepl("^--", args[i + 1])) { i <- i + 1; p[[key]] <- args[i] }
  i <- i + 1
}
if (is.null(p$query) || is.null(p$target) || is.null(p$out_dir))
  stop("Usage: Rscript run_compare.R --query GTF --target GTF --out_dir DIR")

if (is.character(p$add_to_gtf)) p$add_to_gtf <- tolower(p$add_to_gtf) %in% c("true","t","yes","1")
if (is.character(p$bidirectional)) p$bidirectional <- tolower(p$bidirectional) %in% c("true","t","yes","1")

result <- gtf_compare(p$query, p$target, p$out_dir,
                       gffcompare = p$gffcompare,
                       gffcompare_opts = p$gffcompare_opts,
                       add_to_gtf = p$add_to_gtf,
                       bidirectional = p$bidirectional)
show(result)

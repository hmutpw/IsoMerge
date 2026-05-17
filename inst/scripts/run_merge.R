#!/usr/bin/env Rscript
# CLI wrapper for IsoMerge::gtf_merge()
suppressPackageStartupMessages(library(IsoMerge))

args <- commandArgs(trailingOnly = TRUE)
p <- list(gtf_list = NULL, out_dir = NULL, genome_version = "mm39", threads = 4L)
i <- 1
while (i <= length(args)) {
  key <- sub("^--", "", args[i])
  if (i < length(args) && !grepl("^--", args[i + 1])) { i <- i + 1; p[[key]] <- args[i] }
  i <- i + 1
}
if (is.null(p$gtf_list) || is.null(p$out_dir))
  stop("Usage: Rscript run_merge.R --gtf_list FILE --out_dir DIR [--genome_version mm39] [--threads 4]")

result <- gtf_merge(p$gtf_list, p$out_dir,
                     genome_version = p$genome_version,
                     threads = as.integer(p$threads))
show(result)

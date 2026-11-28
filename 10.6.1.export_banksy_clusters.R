#!/usr/bin/env Rscript
# 10.6.1.export_banksy_clusters.R   (per-sample, array 1-8)
# Dumps the BANKSY spatial cluster of every cell from LUT-245-XX/tumour_normal_anno_srt.qs2
# (written by 9.1) so the Python COZI step (10.6.2.COZI_conditional_score.py) can stratify
# by spatial domain without loading Seurat.
#
# Output: ~/VisHD/10.6.COZI_conditional_score/banksy_meta/<slide>_banksy.csv  (cell, banksy_clusters)
#
#   Rscript 10.6.1.export_banksy_clusters.R <sample-index 1-8>

suppressPackageStartupMessages({
  library(qs2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0 || is.na(suppressWarnings(as.numeric(args[1]))))
  stop("Usage: Rscript 10.6.1.export_banksy_clusters.R <sample-index 1-8>")
arg <- as.numeric(args[1])

paths <- system("realpath ~/VisHD/LUT-245-*/", intern = TRUE)
path  <- paths[arg]
i     <- basename(path)
cat("Working at", path, "\n")

out_dir <- path.expand("~/VisHD/10.6.COZI_conditional_score/banksy_meta")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

srt <- qs_read(file.path(path, "tumour_normal_anno_srt.qs2"))
stopifnot("banksy_clusters" %in% colnames(srt@meta.data))

out <- data.frame(cell = colnames(srt),
                  banksy_clusters = as.character(srt$banksy_clusters))
write.csv(out, file.path(out_dir, paste0(i, "_banksy.csv")), row.names = FALSE)
cat(i, ": wrote", nrow(out), "cells,", length(unique(out$banksy_clusters)), "BANKSY clusters\n")

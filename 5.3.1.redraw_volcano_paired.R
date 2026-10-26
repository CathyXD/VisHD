#!/usr/bin/env Rscript
# 5.3.1.redraw_volcano_paired.R   (run-once)
# Redraws every DESeq2 volcano of 5.3.integrate_DESeq2_deg.R from its saved result, in the
# shared style of 5.3.volcano_plot.R, without rerunning the DESeq2 models:
#   paired/png/2_volcano_DT_vs_CB.png                 DT vs CB, paired by sample and subclone
#   paired/png/8_volcano_cohortB_vs_A_DT.png          cohort B vs A, DT cells, paired subset
#   paired_sample/png/2_volcano_DT_vs_CB.png          DT vs CB, paired by sample
#   unpaired_DT_vs_CB/png/2_volcano.png               DT vs CB, unpaired
#   unpaired_cohort_B_vs_A_DT/png/2_volcano.png       cohort B vs A, unpaired
#
#   Rscript 5.3.1.redraw_volcano_paired.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})
source(path.expand("~/VisHD/5.3.volcano_plot.R"))

root <- path.expand("~/VisHD/5.3.DESeq2_results")
jobs <- list(
  list(rds = "paired/deseq2_res_DT_vs_CB.Rds", png = "paired/png/2_volcano_DT_vs_CB.png",
       title = "DT vs CB - pseudobulk DESeq2, paired by sample and subclone", pos = "DT", neg = "CB"),
  list(rds = "paired/deseq2_res_cohortB_vs_A_DT.Rds", png = "paired/png/8_volcano_cohortB_vs_A_DT.png",
       title = "Cohort B (2 cycles) vs A (1 cycle) - DT pseudobulk DESeq2, paired subset", pos = "B", neg = "A"),
  list(rds = "paired_sample/deseq2_res_DT_vs_CB.Rds", png = "paired_sample/png/2_volcano_DT_vs_CB.png",
       title = "DT vs CB - pseudobulk DESeq2, paired by sample", pos = "DT", neg = "CB"),
  list(rds = "unpaired_DT_vs_CB/deseq2_res.Rds", png = "unpaired_DT_vs_CB/png/2_volcano.png",
       title = "DT vs CB - pseudobulk DESeq2, unpaired (all samples)", pos = "DT", neg = "CB"),
  list(rds = "unpaired_cohort_B_vs_A_DT/deseq2_res.Rds", png = "unpaired_cohort_B_vs_A_DT/png/2_volcano.png",
       title = "Cohort B (2 cycles) vs A (1 cycle) - DT pseudobulk DESeq2, unpaired", pos = "B", neg = "A")
)
for (j in jobs) {
  f <- file.path(root, j$rds)
  if (!file.exists(f)) { message("Skipping (missing): ", f); next }
  dir.create(dirname(file.path(root, j$png)), showWarnings = FALSE, recursive = TRUE)
  genes <- plot_deseq_volcano(readRDS(f), file.path(root, j$png), j$title, j$pos, j$neg)
  message("  labelled: ", paste(genes, collapse = ", "))
}

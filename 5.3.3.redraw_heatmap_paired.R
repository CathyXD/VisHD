#!/usr/bin/env Rscript
# 5.3.3.redraw_heatmap_paired.R   (run-once)
# Redraws paired/png/4_heatmap_top_DEGs.png of 5.3.integrate_DESeq2_deg.R from the saved
# DESeq2 objects, without rerunning the models: genes in columns, pseudobulk samples in
# rows, Subclone annotation as 1/2 only, MT- genes excluded, _DT/_CB dropped from labels.
#
# Reads:  5.3.DESeq2_results/paired/deseq2_dds.Rds, deseq2_res_DT_vs_CB.Rds
# Writes: 5.3.DESeq2_results/paired/png/4_heatmap_top_DEGs.png
#
#   Rscript 5.3.3.redraw_heatmap_paired.R

suppressPackageStartupMessages({
  library(dplyr)   # load before DESeq2 so rlang comes from the system library
  library(DESeq2, lib.loc = "~/R_Library/4.5")
  library(ComplexHeatmap)
  library(circlize)
})

paired_dir <- path.expand("~/VisHD/5.3.DESeq2_results/paired")
dds    <- readRDS(file.path(paired_dir, "deseq2_dds.Rds"))
res_df <- readRDS(file.path(paired_dir, "deseq2_res_DT_vs_CB.Rds"))
vsd    <- vst(dds, blind = TRUE)
pb_meta <- as.data.frame(colData(dds))

sig_genes <- res_df %>% filter(!is.na(padj), padj < 0.05, !grepl("^MT-", gene)) %>%
  mutate(score = abs(log2FoldChange) / padj)
top_up    <- sig_genes %>% filter(log2FoldChange > 0) %>% slice_max(score, n = 30)
top_down  <- sig_genes %>% filter(log2FoldChange < 0) %>% slice_max(score, n = 30)
top_genes <- bind_rows(top_up, top_down) %>% pull(gene)
stopifnot(length(top_genes) >= 5)

mat_hm <- t(scale(t(assay(vsd)[top_genes, , drop = FALSE])))
mat_hm[mat_hm >  3] <-  3
mat_hm[mat_hm < -3] <- -3
mat_hm <- t(mat_hm)                      # rows = samples, columns = genes

cat_hm <- factor(pb_meta[rownames(mat_hm), "category_bin"], levels = c("CB", "DT"))
ra <- rowAnnotation(
  Category = as.character(cat_hm),
  Subclone = sub(".*_sc", "", as.character(pb_meta[rownames(mat_hm), "sample_subclone"])),
  col      = list(Category = c(CB = "steelblue", DT = "firebrick"),
                  Subclone = c("1" = "blue", "2" = "red")),
  annotation_name_side = "top"
)

png(file.path(paired_dir, "png", "4_heatmap_top_DEGs.png"), width = 2400, height = 1400, res = 200)
draw(Heatmap(
  mat_hm,
  name              = "z-score",
  col               = colorRamp2(c(-3, 0, 3), c("#2166AC", "white", "#B2182B")),
  left_annotation   = ra,
  row_labels        = sub("__(DT|CB)$", "", rownames(mat_hm)),
  row_names_gp      = gpar(fontsize = 7),
  column_names_gp   = gpar(fontsize = 7),
  column_names_rot  = 90,
  column_title      = paste0("Top ", length(top_genes), " DEGs (MT genes excluded) — DT vs CB"),
  clustering_method_rows = "ward.D2",
  row_split         = cat_hm
))
dev.off()
cat("Heatmap saved:", length(top_genes), "genes x", nrow(mat_hm), "samples\n")

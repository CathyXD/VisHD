#!/usr/bin/env Rscript
# 7.4.3.signature_expression_plot.R   (run-once)
# Standalone plotting: load the integrated tumour-only object from
# 7.4.tumour_integration_pearson and plot, on the batch-corrected Pearson UMAP
# (1 x n signatures, same style as groupdeg/FeaturePlot_batch_corrected_groupdeg_1x5.png):
#   - UCell score of each groupdeg signature (the stored <sig>_gd_UCell columns)
#   - mean expression of each signature's genes (Spatial "data" layer)
# Signatures = groupgene_clean.Rds (6.3.2.clean_groupgene.R), as used by 7.4.
#
# Writes to 7.4.3.signature_expression_plot/:
#   FeaturePlot_UCell_1x5.png
#   FeaturePlot_mean_expression_1x5.png
#   signature_scores.csv          per-cell UCell + mean expression

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(qs2)
  library(Matrix)
  library(ggplot2)
  library(patchwork)
})

base_dir <- "~/VisHD"
in_f   <- file.path(base_dir, "7.4.tumour_integration_pearson", "integrated_pearson_srt.qs2")
outdir <- file.path(base_dir, "7.4.3.signature_expression_plot")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

groupdeg <- readRDS(file.path(base_dir, "6.3.archetype_module_Jaccard",
                              "clean_groupgene", "groupgene_clean.Rds"))

srt <- qs_read(in_f)
DefaultAssay(srt) <- "Spatial"
cat(ncol(srt), "cells\n")

# ── UCell scores (already in meta.data from 7.4) + mean expression ───────────
ucell_cols <- intersect(paste0(names(groupdeg), "_gd_UCell"), colnames(srt@meta.data))
if (!length(ucell_cols)) stop("no *_gd_UCell columns found — run 7.4 first")
sigs <- sub("_gd_UCell$", "", ucell_cols)

expr_mat  <- GetAssayData(srt, assay = "Spatial", layer = "data")
expr_cols <- paste0(sigs, "_gd_expr")
for (i in seq_along(sigs)) {
  g <- intersect(as.character(groupdeg[[sigs[i]]]), rownames(expr_mat))
  srt[[expr_cols[i]]] <- Matrix::colMeans(expr_mat[g, , drop = FALSE])
}

# ── Plots: batch-corrected UMAP, 1 x n ───────────────────────────────────────
n <- length(sigs)

# UCell: white fixed at 0.4, blue at panel min, red at panel max (as in 7.4)
ucell_panel <- function(f) {
  rng <- range(srt@meta.data[[f]], na.rm = TRUE)
  mid <- min(max(0.4, rng[1] + 1e-6), rng[2] - 1e-6)
  FeaturePlot(srt, features = f, reduction = "pearsonbatchumap", order = TRUE, raster = FALSE) +
    scale_colour_gradientn(colours = c("blue", "white", "red"),
                           values = scales::rescale(c(rng[1], mid, rng[2]), from = rng),
                           limits = rng, name = "UCell") +
    ggtitle(sub("_gd_UCell$", "", f))
}
expr_panel <- function(f) {
  FeaturePlot(srt, features = f, reduction = "pearsonbatchumap", order = TRUE, raster = FALSE) +
    scale_colour_gradientn(colours = c("lightgrey", "firebrick"), name = "mean expr") +
    ggtitle(sub("_gd_expr$", "", f))
}

ggsave(file.path(outdir, "FeaturePlot_UCell_1x5.png"),
       wrap_plots(lapply(ucell_cols, ucell_panel), nrow = 1),
       width = 5 * n, height = 5, dpi = 300, limitsize = FALSE)
ggsave(file.path(outdir, "FeaturePlot_mean_expression_1x5.png"),
       wrap_plots(lapply(expr_cols, expr_panel), nrow = 1),
       width = 5 * n, height = 5, dpi = 300, limitsize = FALSE)

write.csv(data.frame(cell = colnames(srt), slide = srt$slide,
                     srt@meta.data[, c(ucell_cols, expr_cols), drop = FALSE]),
          file.path(outdir, "signature_scores.csv"), row.names = FALSE)
message("Done: ", outdir)

#!/usr/bin/env Rscript
# 10.9.test.blisa.R   (test run, single sample LUT-245-07)
# BLISA spatial cell-cell communication (bivariate local Moran's I on hexagonal bins),
# set up as in the Xenium vignette: https://chenlaboratory.github.io/blisa/articles/xenium.html
#
#   * input  = LUT-245-07/tumour_normal_anno_srt.qs2 (Spatial counts, centroids)
#   * group  = final_annotation (sender / receiver cell types for the CCI scores)
#   * coords = centroid pixels converted to µm (UM_PER_PX = 0.29, same as 10.1 / 10.7.1),
#              so the default bin_size = 50 and dmax = 250 are in µm, matching the vignette
#   * blisa(): min_ligand = 5, min_receptor = 5, cpu_threads = $SLURM_CPUS_PER_TASK;
#              everything else default
#              (CellChatDB human is downloaded from GitHub at run time)
#
# Outputs (~/VisHD/10.9.test_blisa/LUT-245-07/):
#   blisa_res.qs2 / binned.qs2            blisa object + hexBinCells output
#   tables/LR_results.csv                 all LR pairs (list columns dropped), ranked by sig_numbers
#   tables/CCI_scores.csv                 sender->receiver x LR pair interaction scores
#   tables/pathway_results.csv            blisaPathway() aggregation
#   plots/LRrank_top30.png                plotLRrank (LR level) + LRrank_pathway_top30.png
#   plots/CCI_heatmap_top20.png           plotCCI (top 20 LR x top 30 sender-receiver pairs)
#   plots/CCIsummary_all.png / _top20.png plotCCIsummary (sum over all / top 20 LR pairs)
#   plots/top<i>_<LR>/                    per top LR pair: hotspots (polygons, points, binary,
#                                         on cell-type background), CCILR heatmap, CCIspatial map
#   plots/pathway_top<i>_<pathway>.png    pathway-level hotspot maps
#
# blisa is not in the container: install once into ~/R_Library/4.5 with
#   install.packages("blisa", lib = "~/R_Library/4.5")   # or devtools::install_github("ChenLaboratory/blisa")

.libPaths(c("~/R_Library/4.5", .libPaths()))   # blisa imports (sf, spdep, fastLISA) live here

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(ggplot2)
  library(SpatialExperiment)
  library(ComplexHeatmap)
  library(blisa, lib.loc = "~/R_Library/4.5")
})

setwd("~/VisHD")

sample    <- "LUT-245-07"
UM_PER_PX <- 0.29     # approximate; same as 10.1.Statial.R / 10.7.1.export_cells_spicyR.R
n_top     <- 10       # top significant LR pairs / pathways given per-pair plots

out_dir  <- file.path("~/VisHD/10.9.test_blisa", sample)
plot_dir <- file.path(out_dir, "plots")
tab_dir  <- file.path(out_dir, "tables")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir,  recursive = TRUE, showWarnings = FALSE)

# ---- Seurat -> SpatialExperiment ---------------------------------------------
srt <- qs_read(file.path(sample, "tumour_normal_anno_srt.qs2"))
counts <- GetAssayData(srt, assay = "Spatial", layer = "counts")
cent   <- GetTissueCoordinates(srt, which = "centroids")
idx    <- match(colnames(srt), cent$cell)
stopifnot(!anyNA(idx))
coords <- cbind(x_centroid = cent$x[idx] * UM_PER_PX,
                y_centroid = cent$y[idx] * UM_PER_PX)
rownames(coords) <- colnames(srt)

spe <- SpatialExperiment(
  assays        = list(counts = counts),
  colData       = DataFrame(final_annotation = as.character(srt$final_annotation)),
  spatialCoords = coords
)
rm(srt); invisible(gc())
cat(sample, ":", ncol(spe), "cells,", nrow(spe), "genes\n")
print(table(spe$final_annotation))

# ---- Bin + BLISA (vignette set-up) -------------------------------------------
binned <- hexBinCells(
  coords_df     = as.data.frame(spatialCoords(spe)),
  counts_matrix = assay(spe, "counts"),
  bin_size      = 50,
  group         = spe$final_annotation
)

res <- blisa(
  binned$counts_matrix,
  bins            = binned$bins,
  n_cells_col     = "n_cells",
  counts_by_group = binned$counts_by_group,
  min_ligand      = 5,
  min_receptor    = 5,
  cpu_threads     = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
)
print(res)

qs_save(res,    file.path(out_dir, "blisa_res.qs2"))
qs_save(binned, file.path(out_dir, "binned.qs2"))

flat <- function(df) df[, !vapply(df, is.list, logical(1)), drop = FALSE]
lr <- res$LR_results
write.csv(data.frame(LR_pair = rownames(lr), flat(lr)),
          file.path(tab_dir, "LR_results.csv"), row.names = FALSE)
if (!is.null(res$CCI_scores))
  write.csv(res$CCI_scores, file.path(tab_dir, "CCI_scores.csv"))

sig_idx <- which(lr$sig_numbers > 0)
cat("LR pairs tested:", nrow(lr), "| with >= 1 hotspot:", length(sig_idx), "\n")
top_idx <- head(sig_idx, n_top)   # LR_results is already ranked by sig_numbers

save_png <- function(p, file, w = 9, h = 8) {
  png(file.path(plot_dir, file), width = w, height = h, units = "in", res = 300)
  if (inherits(p, "ggplot")) print(p) else draw(p)
  dev.off()
}

# ---- Global plots -------------------------------------------------------------
save_png(plotLRrank(res, top = 30), "LRrank_top30.png", w = 8, h = 10)
save_png(plotCCI(res, top_lr = 20, top_pairs = 30, main = sample),
         "CCI_heatmap_top20.png", w = 14, h = 12)
save_png(plotCCIsummary(res, main = paste(sample, "- all LR pairs")),
         "CCIsummary_all.png", w = 11, h = 10)
save_png(plotCCIsummary(res, top_lr = 20, main = paste(sample, "- top 20 LR pairs")),
         "CCIsummary_top20.png", w = 11, h = 10)

# cell-type map used as background for the hotspot overlay (same µm frame as bins).
# plotHotspots() adds its own fill + colour scales, so cell colours are set directly
# (no scale) and the cell-type legend comes from an invisible shape layer.
cell_df <- data.frame(spatialCoords(spe), cell_type = spe$final_annotation)
ct_lev  <- sort(unique(cell_df$cell_type))
ct_pal  <- setNames(scales::hue_pal()(length(ct_lev)), ct_lev)
bg <- ggplot(cell_df, aes(x_centroid, y_centroid)) +
  geom_point(colour = ct_pal[cell_df$cell_type], size = 0.05, alpha = 0.4) +
  geom_point(data = data.frame(x_centroid = cell_df$x_centroid[1], y_centroid = cell_df$y_centroid[1],
                               cell_type = factor(ct_lev, levels = ct_lev)),
             aes(shape = cell_type), alpha = 0) +
  scale_shape_manual(values = rep(16, length(ct_lev)), name = "Cell type") +
  guides(shape = guide_legend(override.aes = list(colour = unname(ct_pal), alpha = 1, size = 3))) +
  coord_fixed() +
  theme_void()

# ---- Per top LR pair ----------------------------------------------------------
for (i in seq_along(top_idx)) {
  k  <- top_idx[i]
  id <- rownames(lr)[k]
  d  <- sprintf("top%02d_%s", i, gsub("[^A-Za-z0-9_.-]+", "_", id))
  dir.create(file.path(plot_dir, d), showWarnings = FALSE)
  cat("Plotting", i, id, "\n")

  save_png(plotHotspots(res, index = k), file.path(d, "hotspots.png"))
  save_png(plotHotspots(res, index = k, as_points = TRUE), file.path(d, "hotspots_points.png"))
  save_png(plotHotspots(res, index = k, log_pval = FALSE), file.path(d, "hotspots_binary.png"))
  save_png(plotHotspots(res, index = k, background = bg, as_points = TRUE, size = 1),
           file.path(d, "hotspots_on_celltype.png"), w = 12, h = 9)
  if (!is.null(res$CCI_scores)) {
    save_png(plotCCILR(res, index = k), file.path(d, "CCILR_heatmap.png"), w = 10, h = 9)
    save_png(plotCCIspatial(res, binned$counts_by_group, index = k),
             file.path(d, "CCIspatial.png"), w = 11, h = 9)
  }
}

# ---- Pathway level ------------------------------------------------------------
pw <- blisaPathway(res)
pw_lr <- pw$LR_results
write.csv(data.frame(pathway = rownames(pw_lr), flat(pw_lr)),
          file.path(tab_dir, "pathway_results.csv"), row.names = FALSE)
save_png(plotLRrank(pw, top = 30), "LRrank_pathway_top30.png", w = 8, h = 10)
for (i in head(which(pw_lr$sig_numbers > 0), n_top)) {
  nm <- rownames(pw_lr)[i]
  save_png(plotHotspots(pw, index = i, title = paste(nm, "pathway")),
           sprintf("pathway_top%02d_%s.png", i, gsub("[^A-Za-z0-9_.-]+", "_", nm)))
}

cat("Done ->", out_dir, "\n")

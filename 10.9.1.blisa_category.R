#!/usr/bin/env Rscript
# 10.9.1.blisa_category.R   (test run, single sample LUT-245-07, split by category)
# Second BLISA trial: same set-up as 10.9.test.blisa.R, but run separately on each
# `category` subset of LUT-245-07 (CB1, CB2, DT), looped in one script.
#
#   * input  = LUT-245-07/tumour_normal_anno_srt.qs2 (Spatial counts, centroids)
#   * subset = category (spaces stripped, so "CB 1" == "CB1"); cells without a category dropped
#   * group  = final_annotation, with tumour cells relabelled by signature positivity:
#              "Tumour DT-k+" = the positive groupdeg signature (DT-k_gd_UCell_pos == "pos")
#              with the highest DT-k_gd_UCell score; "Tumour Neg" = positive for none.
#              (the 9.1 combo labels, e.g. "Tumour DT-1/DT-3/DT-5", overlap too much to
#              serve as sender/receiver groups)
#   * coords = centroid pixels -> µm (UM_PER_PX = 0.29), bin_size = 50
#   * blisa(): dmax = 100 µm, nsim = 9999 permutations, min_ligand = 5, min_receptor = 5,
#              cpu_threads = $SLURM_CPUS_PER_TASK
#
# Outputs (~/VisHD/10.9.1.blisa_category/LUT-245-07/category_<CB1|CB2|DT>/): same layout as the retired 10.9 test
#   blisa_res.qs2 / binned.qs2, tables/ (LR_results, CCI_scores, pathway_results,
#   cell_type_counts), plots/ (LRrank, CCI heatmap/summary, per top LR pair, pathways)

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

sample     <- "LUT-245-07"
categories <- c("CB1", "CB2", "DT")
UM_PER_PX  <- 0.29     # approximate; same as 10.1.Statial.R / 10.7.1.export_cells_spicyR.R
n_top      <- 10       # top significant LR pairs / pathways given per-pair plots
n_cpu      <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))

base_dir <- file.path("~/VisHD/10.9.1.blisa_category", sample)
flat <- function(df) df[, !vapply(df, is.list, logical(1)), drop = FALSE]
safe <- function(x) gsub("[^A-Za-z0-9_.-]+", "_", x)

# ---- Seurat -> SpatialExperiment (whole sample) -------------------------------
srt  <- qs_read(file.path(sample, "tumour_normal_anno_srt.qs2"))
meta <- srt@meta.data

# tumour relabel: highest-scoring positive signature -> "Tumour DT-k+", none -> "Tumour Neg"
# (only signatures with both a score and a _pos column; drops the stale CB-only_gd_UCell_pos)
pos_cols <- sort(grep("_gd_UCell_pos$", colnames(meta), value = TRUE))
pos_cols <- pos_cols[sub("_pos$", "", pos_cols) %in% colnames(meta)]
sigs     <- sub("_gd_UCell_pos$", "", pos_cols)
cat("Signatures used for tumour relabel:", paste(sigs, collapse = ", "), "\n")
stopifnot(length(sigs) > 0)
pos_mat  <- sapply(pos_cols, function(p) meta[[p]] %in% "pos")
sc_mat   <- sapply(paste0(sigs, "_gd_UCell"), function(s) meta[[s]])
sc_mat[!pos_mat] <- -Inf
best     <- ifelse(rowSums(pos_mat) > 0, paste0(sigs[max.col(sc_mat, ties.method = "first")], "+"), "Neg")

cell_type <- as.character(meta$final_annotation)
is_tum    <- grepl("^Tumour", cell_type)
cell_type[is_tum] <- paste("Tumour", best[is_tum])
category  <- gsub(" ", "", as.character(meta$category))
cat("category x cell type:\n"); print(table(cell_type, category, useNA = "ifany"))

counts <- GetAssayData(srt, assay = "Spatial", layer = "counts")
cent   <- GetTissueCoordinates(srt, which = "centroids")
idx    <- match(colnames(srt), cent$cell)
stopifnot(!anyNA(idx))
coords <- cbind(x_centroid = cent$x[idx] * UM_PER_PX,
                y_centroid = cent$y[idx] * UM_PER_PX)
rownames(coords) <- colnames(srt)

spe_all <- SpatialExperiment(
  assays        = list(counts = counts),
  colData       = DataFrame(final_annotation = cell_type, category = category),
  spatialCoords = coords
)
rm(srt, meta, counts); invisible(gc())

# ---- One BLISA run per category -----------------------------------------------
run_blisa <- function(spe, out_dir, label) {
  plot_dir <- file.path(out_dir, "plots")
  tab_dir  <- file.path(out_dir, "tables")
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tab_dir,  recursive = TRUE, showWarnings = FALSE)

  cat("\n====", label, ":", ncol(spe), "cells,", nrow(spe), "genes ====\n")
  ct_tab <- table(spe$final_annotation)
  print(ct_tab)
  write.csv(as.data.frame(ct_tab, responseName = "n_cells"),
            file.path(tab_dir, "cell_type_counts.csv"), row.names = FALSE)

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
    dmax            = 100,
    nsim            = 9999,
    min_ligand      = 5,
    min_receptor    = 5,
    cpu_threads     = n_cpu
  )
  print(res)

  qs_save(res,    file.path(out_dir, "blisa_res.qs2"))
  qs_save(binned, file.path(out_dir, "binned.qs2"))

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

  # global plots
  save_png(plotLRrank(res, top = 30), "LRrank_top30.png", w = 8, h = 10)
  save_png(plotCCI(res, top_lr = 20, top_pairs = 30, main = label),
           "CCI_heatmap_top20.png", w = 14, h = 12)
  save_png(plotCCIsummary(res, main = paste(label, "- all LR pairs")),
           "CCIsummary_all.png", w = 11, h = 10)
  save_png(plotCCIsummary(res, top_lr = 20, main = paste(label, "- top 20 LR pairs")),
           "CCIsummary_top20.png", w = 11, h = 10)

  # cell-type background for the hotspot overlay (see 10.9.test.blisa.R for the legend trick)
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

  # per top LR pair
  for (i in seq_along(top_idx)) {
    k  <- top_idx[i]
    id <- rownames(lr)[k]
    d  <- sprintf("top%02d_%s", i, safe(id))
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

  # pathway level
  pw <- blisaPathway(res)
  pw_lr <- pw$LR_results
  write.csv(data.frame(pathway = rownames(pw_lr), flat(pw_lr)),
            file.path(tab_dir, "pathway_results.csv"), row.names = FALSE)
  save_png(plotLRrank(pw, top = 30), "LRrank_pathway_top30.png", w = 8, h = 10)
  for (i in head(which(pw_lr$sig_numbers > 0), n_top)) {
    nm <- rownames(pw_lr)[i]
    save_png(plotHotspots(pw, index = i, title = paste(nm, "pathway")),
             sprintf("pathway_top%02d_%s.png", i, safe(nm)))
  }
  cat("Done ->", out_dir, "\n")
}

for (cg in categories) {
  keep <- which(spe_all$category %in% cg)
  if (!length(keep)) { cat("No cells with category", cg, "- skipped\n"); next }
  tryCatch(
    run_blisa(spe_all[, keep], file.path(base_dir, paste0("category_", cg)),
              paste(sample, cg)),
    error = function(e) cat("BLISA failed for", cg, ":", conditionMessage(e), "\n")
  )
}

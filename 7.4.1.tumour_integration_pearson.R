#!/usr/bin/env Rscript
# 7.4.1.tumour_integration_pearson.R   (run-once)
# Integrates tumour cells across all 8 slides (mirrors
# 7.1.normalcell_integration_pearson.r but on `tumour/tumour_srt.qs2`),
# running Pearson-residual PCA both without and with slide-batch correction.
# Visualises categorical variables (DimPlot + ImageDimPlot) and continuous
# module/signature scores (FeaturePlot + ImageFeaturePlot).
#
# Reads:  ~/VisHD/LUT-245-XX/tumour/tumour_srt.qs2
# Writes: ~/VisHD/7.4.tumour_integration_pearson/
#           integrated_pearson_srt.qs2
#           2_DimPlot_<var>.png / 3_ImageDimPlot_<var>.png        (subclone, slide,
#             category, groupdeg_pos, pearson_clusters_batch)
#           <archetype_module|epi_signature|groupdeg>/FeaturePlot_*.png
#             + ImageFeaturePlot_*.png
#           groupdeg_binarisation/                                (QC for groupdeg_pos)
#
#   Rscript 7.4.1.tumour_integration_pearson.R

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(scPearsonPCA, lib.loc = "~/R_Library/4.5")
  library(qs,           lib.loc = "~/R_Library/4.5")
  library(qs2)
  library(UCell,        lib.loc = "~/R_Library/4.5")
  library(pals)
})

source("~/VisHD/functions.R")   # do.pearson_pca, binarise_expression

# ── Paths ──────────────────────────────────────────────────────────────────
paths   <- system("realpath ~/VisHD/LUT-245-*/tumour/tumour_srt.qs2", intern = TRUE)
slides  <- basename(dirname(dirname(paths)))
out_dir <- path.expand("~/VisHD/7.4.tumour_integration_pearson")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pearson_path <- file.path(out_dir, "integrated_pearson_srt.qs2")

cat("Found", length(paths), "slides:", paste(slides, collapse = ", "), "\n")

# ── Archetype modules ──────────────────────────────────────────────────────
archetype_module <- readRDS("~/VisHD/public_signature/clean_module.Rds")
names(archetype_module) <- c("AR", "Inflammation", "NE1", "NE2", "Cycling", "Glycolysis")
module_names <- names(archetype_module)

# ── groupdeg tumour signatures ──────────────────────────────────────────────
groupdeg <- readRDS(paste0("~/VisHD/6.3.archetype_module_Jaccard/",
                          "clean_groupgene/groupgene_clean.Rds"))

# ── Prostate epithelial lineage signatures (mirrors 9.2.per_sample_visual.R) ─
epi_markers <- list(
  Basal   = c("TP63","KRT5","KRT14","KRT15","KRT6A","KRT17","NGFR",
              "DST","BCAM","LGALS1","MMP7","SNAI2","COL17A1","LAMB3"),
  Luminal = c("KRT8","KRT18","KRT19","AR","NKX3-1","KLK3","KLK2","ACP3",
              "MSMB","TMPRSS2","FOLH1","SLC45A3","AZGP1","FOXA1","HOXB13","DPP4")
)

# UCell scoring helper (mirrors 9.1.per_sample_tumour_normal.R ucell_score()):
# AddModuleScore_UCell with name = "<prefix>_UCell" on a named feature list
# creates columns "<signame><prefix>_UCell".
ucell_score <- function(srt, feats, prefix) {
  feats <- lapply(feats, function(g) intersect(as.character(g), rownames(srt)))
  feats <- feats[lengths(feats) > 0]
  if (length(feats) == 0) return(list(srt = srt, cols = character(0)))
  srt <- AddModuleScore_UCell(srt, features = feats, name = paste0(prefix, "_UCell"),
                              slot = "data", missing_genes = "skip")
  list(srt = srt, cols = paste0(names(feats), prefix, "_UCell"))
}

if (file.exists(pearson_path)) {
  cat("Loading precomputed integrated srt from:", pearson_path, "\n")
  srt <- qs_read(pearson_path)
} else {
  # ── Load and merge counts + meta (keep x_centroid/y_centroid) ─────────────
  cat("Loading and merging", length(paths), "slides...\n")
  srt_list <- lapply(seq_along(paths), function(i) {
    cat("  Loading", slides[i], "\n")
    srt_full <- qs_read(paths[i])
    counts   <- GetAssayData(srt_full, assay = "Spatial", layer = "counts")
    meta     <- srt_full@meta.data
    meta$slide <- slides[i]
    # GetTissueCoordinates rows are ordered as colnames() with integer rownames
    # (1:n); the real barcode is in coords$cell. Map by cell id — indexing by
    # rownames(meta) (barcodes) silently mismatches/yields NA.
    coords <- GetTissueCoordinates(srt_full, which = "centroids")
    idx <- match(rownames(meta), coords$cell)
    stopifnot(!anyNA(idx))
    meta$x_centroid <- coords$x[idx]
    meta$y_centroid <- coords$y[idx]
    srt_mini <- CreateSeuratObject(counts = counts, meta.data = meta, assay = "Spatial")
    rm(srt_full); gc()
    srt_mini
  })
  srt <- merge(srt_list[[1]], y = srt_list[-1], add.cell.ids = slides)
  rm(srt_list); gc()
  cat("Merged:", ncol(srt), "cells\n")

  srt <- JoinLayers(srt, assay = "Spatial", layers = c("counts"),
                    new.layer.names = c("counts"))
  DefaultAssay(srt) <- "Spatial"
  srt <- NormalizeData(srt, normalization.method = "LogNormalize", scale.factor = 1e4)
  srt <- FindVariableFeatures(srt, selection.method = "vst", nfeatures = 5000)

  srt <- AddModuleScore(srt, features = archetype_module, name = "module_score")
  old_cols <- paste0("module_score", seq_along(module_names))
  colnames(srt@meta.data)[match(old_cols, colnames(srt@meta.data))] <- module_names

  # ── Pearson residual PCA (no batch + batch-corrected by slide) ────────────
  srt <- do.pearson_pca(srt, resolution = 1.5)
  srt <- do.pearson_pca(srt, batch_variable = "slide", resolution = 2)

  qs_save(srt, pearson_path)
}

# ── Per-slide FOVs from x_centroid/y_centroid — enables ImageDimPlot/
# ImageFeaturePlot on the merged object (one FOV per slide, named after it).
# Rebuilt every run (not cached) — Seurat's FOV/Centroids objects don't
# reliably survive a qs_save/qs_read round-trip, while the plain numeric
# x_centroid/y_centroid columns they're built from do.
# `srt[[<name>]] <-` sanitises the image slot name via make.names() (e.g.
# "LUT-245-07" -> "LUT.245.07"), so lookups by `fov =` must use fov_name(s),
# not the raw slide name `s` (which stays the readable label everywhere else).
fov_name <- function(s) make.names(s)
for (s in slides) {
  idx <- which(srt@meta.data$slide == s)
  coords_df <- data.frame(x = srt@meta.data$x_centroid[idx],
                          y = srt@meta.data$y_centroid[idx],
                          row.names = rownames(srt@meta.data)[idx])
  srt[[fov_name(s)]] <- CreateFOV(coords = CreateCentroids(coords_df), type = "centroids", assay = "Spatial")
}

# ── groupdeg UCell scores + groupdeg_pos positivity call (e.g. "DT-1+",
# "DT-1+/DT-3+", "Neg") ──────────────────────────────────────────────────────
gd_expected <- paste0(names(groupdeg), "_gd_UCell")
gd_present  <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
if (!"groupdeg_pos" %in% colnames(srt@meta.data) || !setequal(gd_present, gd_expected)) {
  # drop stale groupdeg columns left by an earlier module set, then rescore
  srt@meta.data <- srt@meta.data[, !grepl("_gd_UCell|^groupdeg_pos$", colnames(srt@meta.data)), drop = FALSE]
  res <- ucell_score(srt, groupdeg, "_gd")
  srt <- res$srt; gd_cols <- res$cols

  bin_dir <- file.path(out_dir, "groupdeg_binarisation")
  dir.create(bin_dir, recursive = TRUE, showWarnings = FALSE)
  pos_cols <- character(0)
  for (col in gd_cols) {
    lab <- sub("_gd_UCell$", "", col)
    sc  <- setNames(srt@meta.data[[col]], colnames(srt))
    bin <- binarise_expression(sc, verbose = TRUE,
             plot_out = file.path(bin_dir, sprintf("%s_binarisation.png", lab)))
    pos_col <- paste0(col, "_pos")
    srt@meta.data[[pos_col]] <- bin == 1L
    pos_cols <- c(pos_cols, pos_col)
  }
  pos_mat  <- do.call(cbind, lapply(pos_cols, function(m) srt@meta.data[[m]]))
  pos_labs <- sub("_gd_UCell_pos$", "", pos_cols)
  srt$groupdeg_pos <- factor(apply(pos_mat, 1, function(r) {
    hit <- pos_labs[which(r)]
    if (!length(hit)) "Neg" else paste0(paste0(hit, "+"), collapse = "/")
  }))
  qs_save(srt, pearson_path)
} else {
  gd_cols <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
}

# ── epi_signature UCell scores (Basal / Luminal) ────────────────────────────
epi_cols <- paste0(names(epi_markers), "_epi_UCell")
if (!all(epi_cols %in% colnames(srt@meta.data))) {
  res <- ucell_score(srt, epi_markers, "_epi")
  srt <- res$srt; epi_cols <- res$cols
  qs_save(srt, pearson_path)
}

# ── Categorical variables for DimPlot / ImageDimPlot ────────────────────────
srt$subclone <- factor(srt$subclone)
if ("category" %in% colnames(srt@meta.data)) srt$category <- factor(srt$category)
srt$pearson_clusters_batch <- factor(srt$pearson_clusters_batch)

dim_vars <- intersect(c("subclone", "slide", "category", "groupdeg_pos",
                       "pearson_clusters_batch"), colnames(srt@meta.data))

dim_pal <- list(
  subclone               = as.vector(polychrome())[seq_len(nlevels(srt$subclone))],
  slide                  = as.vector(brewer.set1(length(slides))),
  category                = NULL,
  groupdeg_pos            = as.vector(polychrome())[seq_len(nlevels(srt$groupdeg_pos))],
  pearson_clusters_batch  = as.vector(polychrome())[seq_len(nlevels(srt$pearson_clusters_batch))]
)

# ── Plot helpers ─────────────────────────────────────────────────────────────
dp_pair <- function(var, cols, outfile) {
  args1 <- list(srt, reduction = "pearsonumap", group.by = var, raster = FALSE)
  args2 <- list(srt, reduction = "pearsonbatchumap", group.by = var, raster = FALSE)
  if (!is.null(cols)) { args1$cols <- cols; args2$cols <- cols }
  p1 <- do.call(DimPlot, args1) + ggtitle(paste(var, "— no batch"))
  p2 <- do.call(DimPlot, args2) + ggtitle(paste(var, "— batch corrected"))
  ggsave(outfile, p1 | p2, width = 12, height = 5, dpi = 300)
}

# Some slides have no non-NA values for a given var (e.g. `subclone` is only
# manually curated for a subset of samples — 4.1refine_subclones.R), which
# makes ImageDimPlot/ImageFeaturePlot error with "No compatible spatial
# coordinates present" for that FOV. Skip those with a blank placeholder
# instead of failing the whole run.
blank_panel <- function(label) plot_spacer() + ggtitle(paste(label, "(no data)"))

idp_multi <- function(var, cols, outfile, ncol = 4) {
  plots <- lapply(slides, function(s) {
    args <- list(srt, fov = fov_name(s), group.by = var, border.color = "#00000000", size = 0.1)
    if (!is.null(cols)) args$cols <- cols
    p <- tryCatch(do.call(ImageDimPlot, args) + ggtitle(s),
                  error = function(e) {
                    message("ImageDimPlot failed for ", s, " / ", var, ": ", conditionMessage(e))
                    blank_panel(s)
                  })
    if (s != slides[1]) p <- p + theme(legend.position = "none")
    p
  })
  nrow_g <- ceiling(length(slides) / ncol)
  ggsave(outfile, wrap_plots(plots, ncol = ncol),
         width = ncol * 4, height = nrow_g * 4, dpi = 200, limitsize = FALSE)
}

fp_pair <- function(feat, outfile) {
  mid <- median(srt@meta.data[[feat]], na.rm = TRUE)
  p1 <- FeaturePlot(srt, features = feat, reduction = "pearsonumap", order = TRUE) +
    scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = mid) +
    ggtitle(paste(feat, "— no batch"))
  p2 <- FeaturePlot(srt, features = feat, reduction = "pearsonbatchumap", order = TRUE) +
    scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = mid) +
    ggtitle(paste(feat, "— batch corrected"))
  ggsave(outfile, p1 | p2, width = 10, height = 4.5, dpi = 300)
}

ifp_multi <- function(feat, outfile, ncol = 4) {
  mid <- median(srt@meta.data[[feat]], na.rm = TRUE)
  plots <- lapply(slides, function(s) {
    tryCatch(
      ImageFeaturePlot(srt, fov = fov_name(s), features = feat, size = 0.1) +
        scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = mid) +
        ggtitle(s),
      error = function(e) {
        message("ImageFeaturePlot failed for ", s, " / ", feat, ": ", conditionMessage(e))
        blank_panel(s)
      })
  })
  nrow_g <- ceiling(length(slides) / ncol)
  ggsave(outfile, wrap_plots(plots, ncol = ncol),
         width = ncol * 4, height = nrow_g * 4, dpi = 200, limitsize = FALSE)
}

# ── DimPlots + ImageDimPlots: subclone, slide, category, groupdeg_pos, pearson_clusters_batch ──
cat("DimPlot / ImageDimPlot...\n")
for (v in dim_vars) {
  dp_pair(v, dim_pal[[v]], file.path(out_dir, sprintf("2_DimPlot_%s.png", v)))
  idp_multi(v, dim_pal[[v]], file.path(out_dir, sprintf("3_ImageDimPlot_%s.png", v)))
}

# ── FeaturePlots + ImageFeaturePlots: archetype_module, epi_signature, groupdeg ──
cat("FeaturePlot / ImageFeaturePlot...\n")
feat_groups <- list(
  archetype_module = module_names,
  epi_signature    = epi_cols,
  groupdeg         = gd_cols
)
for (grp in names(feat_groups)) {
  feats <- intersect(feat_groups[[grp]], colnames(srt@meta.data))
  if (length(feats) == 0) next
  grp_dir <- file.path(out_dir, grp)
  dir.create(grp_dir, showWarnings = FALSE)
  for (f in feats) {
    fp_pair(f, file.path(grp_dir, sprintf("FeaturePlot_%s.png", make.names(f))))
    ifp_multi(f, file.path(grp_dir, sprintf("ImageFeaturePlot_%s.png", make.names(f))))
  }
}

# ── groupdeg batch-corrected FeaturePlots aggregated into one 1x5 figure ─────
gd_grid_cols <- intersect(gd_cols, colnames(srt@meta.data))
if (length(gd_grid_cols) > 0) {
  # white fixed at 0.4; blue at each panel's minimum, red at each panel's maximum
  # (gradient2 would scale symmetrically around 0.4, so full red is never reached
  # when the maximum is closer to 0.4 than the minimum is)
  gd_plots <- lapply(gd_grid_cols, function(f) {
    rng <- range(srt@meta.data[[f]], na.rm = TRUE)
    mid <- min(max(0.4, rng[1] + 1e-6), rng[2] - 1e-6)
    FeaturePlot(srt, features = f, reduction = "pearsonbatchumap", order = TRUE, raster = FALSE) +
      scale_colour_gradientn(colours = c("blue", "white", "red"),
                             values = scales::rescale(c(rng[1], mid, rng[2]), from = rng),
                             limits = rng, name = "UCell") +
      ggtitle(sub("_gd_UCell$", "", f))
  })
  ggsave(file.path(out_dir, "groupdeg", "FeaturePlot_batch_corrected_groupdeg_1x5.png"),
         wrap_plots(gd_plots, nrow = 1, ncol = 5), width = 25, height = 5, dpi = 300)
}

cat("Done. Outputs in", out_dir, "\n")

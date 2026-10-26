#!/usr/bin/env Rscript
# 7.4.1.redraw_groupdeg_1x5.R   (run-once)
# Redraws only the groupdeg batch-corrected FeaturePlot 1x5 figure from the
# cached 7.4 integrated object (no re-integration / re-scoring).
#
# Reads:  ~/VisHD/7.4.tumour_integration_pearson/integrated_pearson_srt.qs2
# Writes: ~/VisHD/7.4.tumour_integration_pearson/groupdeg/FeaturePlot_batch_corrected_groupdeg_1x5.png

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(patchwork)
  library(qs, lib.loc = "~/R_Library/4.5")
  library(qs2)
})

out_dir <- path.expand("~/VisHD/7.4.tumour_integration_pearson")
srt <- qs_read(file.path(out_dir, "integrated_pearson_srt.qs2"))

gd_grid_cols <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
stopifnot(length(gd_grid_cols) > 0)

# white fixed at 0.4; blue at each panel's minimum, red at each panel's maximum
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
cat("Done.\n")

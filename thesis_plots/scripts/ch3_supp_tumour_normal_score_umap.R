# thesis_plots/scripts/ch3_supp_tumour_normal_score_umap.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 supplementary — raw-cell integration (all 8 slides),
#           batch-corrected scPearsonPCA UMAP coloured by tumour / normal
#           UCell scores (two panels, each with its own diverging scale, midpoint 0).
#
# Reproduces (1.1.integrate_raw.R, "Tumour / normal score FeaturePlots"):
#   1.1.integrate_raw_cell/5b_FeaturePlot_tumour_normal_batch.png
#
# Input   : ~/VisHD/1.1.integrate_raw_cell/integrated_pearson_srt.qs2
#             reduction "pearsonbatchumap"; meta.data: slide, tumour_score, normal_score
#
# Output  : ~/VisHD/thesis_plots/chapter 3/supplementary/
#             umap_raw_integration_tumour_normal_score.pdf   (12 x 5 cm)
#           ~/VisHD/thesis_plots/chapter 3/supplementary/source_data/
#             umap_raw_integration_tumour_normal_score.csv
#             (cell, slide, UMAP_1, UMAP_2, tumour_score, normal_score)
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=60G --time=1:00:00 thesis_plots/run_thesis.slurm scripts/ch3_supp_tumour_normal_score_umap.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(Seurat); library(qs2); library(patchwork) })

sec <- "supplementary"
out <- chapter_dir(sec)
nm  <- "umap_raw_integration_tumour_normal_score"

srt <- qs_read(path.expand("~/VisHD/1.1.integrate_raw_cell/integrated_pearson_srt.qs2"))
emb <- Embeddings(srt, "pearsonbatchumap")
df <- data.frame(cell         = rownames(emb),
                 slide        = srt$slide[rownames(emb)],
                 UMAP_1       = emb[, 1], UMAP_2 = emb[, 2],
                 tumour_score = srt$tumour_score[rownames(emb)],
                 normal_score = srt$normal_score[rownames(emb)],
                 stringsAsFactors = FALSE)
rm(srt); invisible(gc())
stopifnot(!anyNA(df$tumour_score), !anyNA(df$normal_score))
save_source(df[order(df$cell), ], sec, nm)

score_umap <- function(var, title) {
  d <- df[order(df[[var]]), ]                     # high scores on top (FeaturePlot order = TRUE)
  p <- ggplot(d, aes(UMAP_1, UMAP_2, colour = .data[[var]])) +
    geom_point(size = 0.1, stroke = 0, shape = 16) +
    scale_colour_gradient2(low = pal_diverging[["low"]], mid = pal_diverging[["mid"]],
                           high = pal_diverging[["high"]], midpoint = 0, name = title) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    coord_equal()
  p <- thesis_style(p) + theme(legend.key.width = unit(0.2, "cm"),
                               legend.key.height = unit(0.35, "cm"),
                               legend.margin = margin(0, 0, 0, 0))
  rasterise_points(p, dev = "ragg_png")   # cairo leaves grey halos round white (score ~0) points
}

p <- score_umap("tumour_score", "Tumour score") | score_umap("normal_score", "Normal score")
save_thesis(p, file.path(out, paste0(nm, ".pdf")), 12, 5)

# thesis_plots/scripts/ch3_2_integrated_umaps.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 2 — tumour + normal integrated UMAP
#           (batch-corrected scPearsonPCA, reduction "pearsonbatchumap"),
#           coloured by (a) final cell annotation, (b) Pre/Post category,
#           (c) slide.
#
# Reproduces (9.4.tumour_normal_integration.R, section 7):
#   9.4.tumour_normal_integration/png/1_DimPlot_final_annotation.png
#   9.4.tumour_normal_integration/png/3.2_DimPlot_category.png
#   9.4.tumour_normal_integration/png/3_DimPlot_slide.png
#
# Input   : ~/VisHD/9.4.tumour_normal_integration/integrated_pearson_srt.qs2
#             (meta: cell_type, category, slide; reduction pearsonbatchumap)
#
# Output  : ~/VisHD/thesis_plots/chapter 3/2/
#             umap_tumour_normal_by_cell_type.pdf   (6 x 4 cm)
#             umap_tumour_normal_by_category.pdf    (6 x 4 cm)
#             umap_tumour_normal_by_slide.pdf       (6 x 4 cm)
#           ~/VisHD/thesis_plots/chapter 3/2/source_data/
#             umap_tumour_normal_by_cell_type.csv / _by_category.csv / _by_slide.csv
#             (per cell: cell, slide, UMAP_1, UMAP_2, colour variable)
#
# Notes   : category CB/CB1/CB2 (sub-regions of the pre-treatment core biopsy)
#           are collapsed to "Pre"; DT -> "Post".
#           cell_type "Tumour 1"/"Tumour 2" (per-sample subclone 1/2) use the shared
#           pal_tumour_subclone (same colours as pal_subclone); normal cell types
#           use pal_celltype.
#           Point drawing order is shuffled (seed 1) so no group hides another.
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=120G --time=1:00:00 thesis_plots/run_thesis.slurm scripts/ch3_2_integrated_umaps.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(Seurat); library(qs2) })

sec <- "2"
out <- chapter_dir(sec)

srt <- qs_read(path.expand("~/VisHD/9.4.tumour_normal_integration/integrated_pearson_srt.qs2"))
emb <- Embeddings(srt, "pearsonbatchumap")
df <- data.frame(cell      = rownames(emb),
                 slide     = srt$slide[rownames(emb)],
                 UMAP_1    = emb[, 1], UMAP_2 = emb[, 2],
                 cell_type = relabel_celltype(srt$cell_type[rownames(emb)]),
                 category  = ifelse(grepl("^CB", srt$category[rownames(emb)]), "Pre",
                             ifelse(srt$category[rownames(emb)] == "DT", "Post", NA)),
                 stringsAsFactors = FALSE)
rm(srt); invisible(gc())
print(table(df$cell_type, useNA = "ifany")); print(table(df$category, useNA = "ifany"))

set.seed(1)
df <- df[sample(nrow(df)), ]

ct_pal <- c(pal_celltype[setdiff(names(pal_celltype), "Tumour")], pal_tumour_subclone)
stopifnot(all(unique(df$cell_type) %in% names(ct_pal)))
ct_lv <- c(sort(setdiff(unique(df$cell_type), c("Tumour 1", "Tumour 2"))), "Tumour 1", "Tumour 2")
df$cell_type <- factor(df$cell_type, levels = ct_lv)
df$category  <- factor(df$category, levels = c("Pre", "Post"))
df$slide     <- factor(df$slide, levels = SLIDES)

umap_plot <- function(var, pal) {
  p <- ggplot(df, aes(UMAP_1, UMAP_2, colour = .data[[var]])) +
    geom_point(size = 0.01, stroke = 0, shape = 16) +
    scale_colour_manual(values = pal, name = NULL, drop = TRUE) +
    guides(colour = guide_legend(override.aes = list(size = 1.5))) +
    labs(x = "UMAP 1", y = "UMAP 2") +
    coord_equal()
  p <- thesis_style(p) + theme(legend.key.size = unit(0.2, "cm"),
                               legend.margin = margin(0, 0, 0, 0))
  rasterise_points(p)
}

items <- list(
  list(var = "cell_type", pal = ct_pal[ct_lv], name = "umap_tumour_normal_by_cell_type"),
  list(var = "category",  pal = pal_category,  name = "umap_tumour_normal_by_category"),
  list(var = "slide",     pal = pal_slide,     name = "umap_tumour_normal_by_slide")
)
for (it in items) {
  save_thesis(umap_plot(it$var, it$pal), file.path(out, paste0(it$name, ".pdf")), 6, 4)
  save_source(df[order(df$cell), c("cell", "slide", "UMAP_1", "UMAP_2", it$var)], sec, it$name)
}

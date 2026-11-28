#!/usr/bin/env Rscript
# ch3_3_epithelial_heatmap_spatial_dark.R  — thesis Chapter 3, section 3
# -----------------------------------------------------------------------------
# Purpose:
#   1. Epithelial sub-program heatmap: per sample x category pseudobulk = mean SpaNorm
#      expression of tumour cells, row z-score, columns split Pre | Post, rows split
#      Club / Hillock / Basal / Luminal.
#   2. AR and FOLH1 dark spatial feature plots (SpaNorm expression of tumour cells),
#      8 slides side by side, drawn with dark_feature_plot() from ~/VisHD/functions.R.
#
# Reproduces (5.4.1.tumour_expression_proportion.R / 5.4.3.redraw_heatmaps.R):
#   5.4.expression_proportion/png/4_heatmap_pseudobulk_zscore_Epithelial.pdf
#   5.4.expression_proportion/png/dark_feature_plots/AR_spatial_dark.png
#   5.4.expression_proportion/png/dark_feature_plots/FOLH1_spatial_dark.png
#
# Inputs:
#   ~/VisHD/5.4.expression_proportion/spanorm_expression_per_cell.Rds
#     (per-cell SpaNorm expression + centroid x/y + category of every tumour cell of the
#      8 LUT-245-XX/tumour/tumour_srt.qs2, written by 5.4.1.tumour_expression_proportion.R;
#      same values the original read from the Seurat objects, so those are not reloaded)
#
# Outputs (~/VisHD/thesis_plots/chapter 3/3/):
#   heatmap_pseudobulk_zscore_epithelial_subtypes.pdf   8 x 6 cm (width x height) (+ source_data/<same>.csv)
#   spatial_dark_AR_by_slide.pdf                        8 x 4 cm (+ source_data/<same>.csv)
#   spatial_dark_FOLH1_by_slide.pdf                     8 x 4 cm (+ source_data/<same>.csv)
#
# Run (large per-cell table -> sbatch):
#   cd ~/VisHD && sbatch --mem=150G --time=2:00:00 thesis_plots/run_thesis.slurm scripts/ch3_3_epithelial_heatmap_spatial_dark.R
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
  library(Seurat); library(ComplexHeatmap); library(circlize)
})
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")

# Epithelial sub-program colours: pal_epithelial (00_palettes.R)

SECTION <- "3"
out_dir <- chapter_dir(SECTION)
in_dir  <- path.expand("~/VisHD/5.4.expression_proportion")

epithelial_genes <- list(
  Club    = c("SCGB1A3", "WFDC2", "LCN2", "MMP7", "KRT4", "TACSTD2", "SCGB3A1"),
  Hillock = c("KRT13", "S100A16", "S100A14", "KRT19"),
  Basal   = c("TP63", "KRT14", "KRT5"),
  Luminal = c("KLK4", "KLK3", "KLK2", "ACPP", "AR"))
epi_genes   <- unlist(epithelial_genes, use.names = FALSE)
epi_subtype <- setNames(rep(names(epithelial_genes), lengths(epithelial_genes)), epi_genes)
dark_genes  <- c("AR", "FOLH1")

message("Reading per-cell SpaNorm table ...")
spanorm_df <- readRDS(file.path(in_dir, "spanorm_expression_per_cell.Rds")) %>%
  filter(gene %in% c(epi_genes, dark_genes))
gc()

# ── 1. Epithelial heatmap ────────────────────────────────────────────────────
pb <- spanorm_df %>% filter(gene %in% epi_genes, !is.na(category)) %>%
  group_by(gene, sample, category) %>% summarise(mean_expression = mean(expression), .groups = "drop") %>%
  mutate(category = prepost(category), column = paste(sample, category, sep = "_"))
mat <- pb %>% select(gene, column, mean_expression) %>%
  pivot_wider(names_from = column, values_from = mean_expression) %>% as.data.frame()
rownames(mat) <- mat$gene
mat <- as.matrix(mat[intersect(epi_genes, mat$gene), -1, drop = FALSE])
mat <- mat[, sort(colnames(mat)), drop = FALSE]
z <- t(scale(t(mat))); z[!is.finite(z)] <- 0

col_cat   <- factor(sub("^.*_", "", colnames(z)), levels = c("Pre", "Post"))
col_slide <- short_slide(sub("_[^_]*$", "", colnames(z)))   # "07" ... "20"
row_sub   <- factor(epi_subtype[rownames(z)], levels = names(epithelial_genes))
m <- min(3, max(abs(z)))
col_fun <- colorRamp2(c(-m, 0, m), unname(pal_diverging[c("low", "mid", "high")]))
fs <- gpar(fontsize = 5); ft <- gpar(fontsize = 6)

ht <- Heatmap(
  z, name = "Row z-score", col = col_fun,
  cluster_rows = TRUE, cluster_columns = TRUE,
  row_split = row_sub, column_split = col_cat,
  cluster_row_slices = FALSE, cluster_column_slices = FALSE,   # keep Pre | Post and subtype order
  row_title_gp = ft, column_title_gp = ft,
  row_names_gp = gpar(fontsize = 5, fontface = "italic"), column_names_gp = fs,
  column_labels = col_slide,
  row_dend_width = unit(4, "mm"), column_dend_height = unit(4, "mm"),
  row_dend_gp = gpar(lwd = 0.4), column_dend_gp = gpar(lwd = 0.4),
  top_annotation = HeatmapAnnotation(
    Category = col_cat, col = list(Category = pal_category),
    annotation_name_gp = fs, simple_anno_size = unit(2, "mm"),
    annotation_legend_param = list(Category = list(title_gp = ft, labels_gp = fs,
                                                   grid_width = unit(2, "mm"), grid_height = unit(2, "mm")))),
  left_annotation = rowAnnotation(
    Subtype = row_sub, col = list(Subtype = pal_epithelial), show_annotation_name = FALSE,
    simple_anno_size = unit(2, "mm"),
    annotation_legend_param = list(Subtype = list(title_gp = ft, labels_gp = fs,
                                                  grid_width = unit(2, "mm"), grid_height = unit(2, "mm")))),
  heatmap_legend_param = list(at = round(c(-m, -m / 2, 0, m / 2, m), 1), title_gp = ft, labels_gp = fs, legend_height = unit(1.5, "cm"),
                              grid_width = unit(2, "mm")))   # body scales to the 8 x 6 cm page
hname <- "heatmap_pseudobulk_zscore_epithelial_subtypes"
save_thesis(ht, file.path(out_dir, paste0(hname, ".pdf")), 8, 6)
save_source(pb %>% left_join(as_tibble(z, rownames = "gene") %>%
                               pivot_longer(-gene, names_to = "column", values_to = "row_zscore"),
                             by = c("gene", "column")) %>%
              mutate(subtype = epi_subtype[gene]) %>% select(subtype, gene, sample, category, mean_expression, row_zscore),
            SECTION, hname)

# ── 2. Dark spatial feature plots (AR, FOLH1) ────────────────────────────────
pt_range <- c(0.01, 0.35)
for (g in dark_genes) {
  dg <- spanorm_df %>% filter(gene == g)
  lim <- c(0, max(dg$expression))       # one colour/size scale across slides -> one legend
  panels <- lapply(SLIDES, function(s) {
    d <- dg %>% filter(sample == s)
    if (!nrow(d)) return(NULL)
    # minimal object: the gene + an all-zero dummy row (Seurat needs a 2-D layer)
    m2  <- Matrix::Matrix(rbind(d$expression, 0), sparse = TRUE,
                          dimnames = list(c(g, "dummy"), d$cell))
    srt <- CreateSeuratObject(counts = m2, assay = "SpaNorm", min.cells = 0, min.features = 0)
    srt <- SetAssayData(srt, assay = "SpaNorm", layer = "data",
                        new.data = GetAssayData(srt, assay = "SpaNorm", layer = "counts"))
    srt$x_centroid <- d$x; srt$y_centroid <- d$y
    p <- dark_feature_plot(srt, features = g, assay = "SpaNorm", layer = "data",
                           pt_size_range = pt_range)[[1]]
    p <- suppressMessages(p +
      scale_colour_gradient(low = pal_dark[["low"]], high = pal_dark[["high"]],
                            limits = lim, name = "Expression") +
      scale_size_continuous(range = pt_range, limits = lim, guide = "none")) +
      labs(title = NULL) +
      expand_limits(y = min(d$y) - 0.18 * diff(range(d$y))) +            # room so the label is not clipped
      annotate("text", x = min(d$x), y = min(d$y) - 0.10 * diff(range(d$y)), label = short_slide(s),
               hjust = 0, vjust = 0, colour = "white", size = 6 / .pt) +
      theme(legend.title = element_text(size = 6, colour = "white"),
            legend.text  = element_text(size = 5, colour = "white"),
            legend.key.height = unit(0.4, "cm"), legend.key.width = unit(0.2, "cm"),
            plot.margin = margin(2, 2, 2, 2))
    rasterise_points(p)
  })
  panels <- Filter(Negate(is.null), panels)
  agg <- wrap_plots(panels, ncol = 4) + plot_layout(guides = "collect") +
    plot_annotation(theme = theme(plot.background = element_rect(fill = pal_dark[["bg"]], colour = NA))) &
    theme(plot.background = element_rect(fill = pal_dark[["bg"]], colour = NA),
          legend.background = element_rect(fill = pal_dark[["bg"]], colour = NA))
  dname <- paste0("spatial_dark_", g, "_by_slide")
  save_thesis(agg, file.path(out_dir, paste0(dname, ".pdf")), 8, 4)
  save_source(dg %>% transmute(slide = sample, cell, x, y, gene, spanorm_expression = expression,
                               category = prepost(category)), SECTION, dname)
}
message("Done.")

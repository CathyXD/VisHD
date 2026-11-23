#!/usr/bin/env Rscript
# PN_paper/PN_slide_panels.R   (run-once)
# Rebuilds four per-slide figures for the PN paper as 1 x 8 PDFs (18 x 4 cm), one panel per
# slide labelled by its last number (7, 9, 10, ...), category CB -> Pre, DT -> Post, and writes
# the plotted data of each as CSV. Outputs: PN_paper/slide_panels/
#   celltype_composition.pdf   <- 9.3.aggregate_cell_composition/barplots/barplot_category_by_cell_type.png
#                                 (Tumour 1 + Tumour 2 merged into Tumour, black)
#   spatial_celltype.pdf       <- 9.4.tumour_normal_integration/png/9_spatial_all_samples_tn.png
#                                 (Tumour black, points rasterised)
#   spatial_TIS_score.pdf      <- PN_paper/LUT-245-XX_TIS_score.png (all slides)
#   spatial_NE_score.pdf       <- PN_paper/LUT-245-XX.pdf page 7 (all slides)
#
#   Rscript ~/VisHD/PN_paper/PN_slide_panels.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(qs2)
  library(ggrastr)
})

base_dir <- path.expand("~/VisHD")
out_dir  <- file.path(base_dir, "PN_paper", "slide_panels")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

slides     <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
                "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
slide_lab  <- function(s) factor(as.integer(sub("LUT-245-", "", s)),
                                 levels = as.integer(sub("LUT-245-", "", slides)))
cat_lab    <- function(x) factor(ifelse(grepl("^CB", x), "Pre", ifelse(x == "DT", "Post", NA)),
                                 levels = c("Pre", "Post"))
fig_w <- 18 / 2.54; fig_h <- 4 / 2.54   # inches
dpi_r <- 600                            # raster resolution for point layers

# Cell-type colours: the 9.3 / 9.4 Set3 palette, Tumour (1 + 2 merged) in black
ct_pal <- c("B/T cells" = "#8DD3C7", "CAF" = "#FFFFB3", "Endo/Pericyte" = "#BEBADA",
            "Epithelial" = "#FB8072", "Glial cells" = "#80B1D3", "Macrophages" = "#FDB462",
            "Plasma" = "#B3DE69", "Smooth muscle" = "#FCCDE5", "SVEC" = "#D9D9D9",
            "Tumour" = "black")
merge_tumour <- function(x) ifelse(grepl("^Tumour", x), "Tumour", x)

theme_small <- theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(size = 6, face = "bold"),
        legend.key.size = unit(0.25, "cm"), plot.margin = margin(1, 1, 1, 1))

# ---- 1. cell-type composition, Pre vs Post per slide ------------------------
comp <- read.csv(file.path(base_dir, "9.3.aggregate_cell_composition/combined_tables",
                           "barplot_category_by_cell_type.csv")) %>%
  mutate(cell_type = merge_tumour(fill_level)) %>%
  group_by(slide, category = group_level, cell_type) %>%
  summarise(n_cells = sum(Freq), .groups = "drop") %>%
  group_by(slide, category) %>% mutate(prop = n_cells / sum(n_cells)) %>% ungroup() %>%
  mutate(slide_label = slide_lab(slide), category = cat_lab(category),
         cell_type = factor(cell_type, levels = names(ct_pal)))
write.csv(comp %>% arrange(slide_label, category, cell_type),
          file.path(out_dir, "celltype_composition_source.csv"), row.names = FALSE)

p_comp <- ggplot(comp, aes(category, prop, fill = cell_type)) +
  geom_col(width = 0.85) +
  facet_wrap(~ slide_label, nrow = 1) +
  scale_fill_manual(values = ct_pal, name = NULL, drop = FALSE) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Proportion of cells") +
  theme_small
ggsave(file.path(out_dir, "celltype_composition.pdf"), p_comp, width = fig_w, height = fig_h)

# ---- spatial helper: one coord_fixed panel per slide, joined 1 x 8 ----------
spatial_row <- function(df, colour_scale, legend_name) {
  plots <- lapply(levels(df$slide_label), function(l) {
    d <- df[df$slide_label == l, ]
    ggplot(d, aes(x, y, colour = value)) +
      rasterise(geom_point(size = 0.12, stroke = 0, shape = 16), dpi = dpi_r) +
      scale_y_reverse() + coord_fixed() + colour_scale +
      labs(title = l, colour = legend_name) +
      theme_void(base_size = 6) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 6),
            legend.key.size = unit(0.25, "cm"), plot.margin = margin(1, 1, 1, 1))
  })
  wrap_plots(plots, nrow = 1, guides = "collect")
}

# ---- 2. spatial cell types (9.4 integrated object) --------------------------
srt <- qs_read(file.path(base_dir, "9.4.tumour_normal_integration/integrated_pearson_srt.qs2"))
sp_ct <- srt@meta.data %>%
  transmute(slide, slide_label = slide_lab(slide), x = x_centroid, y = y_centroid,
            cell_type = factor(merge_tumour(as.character(cell_type)), levels = names(ct_pal)))
rm(srt); invisible(gc())
write.csv(sp_ct, file.path(out_dir, "spatial_celltype_source.csv"), row.names = FALSE)

p_sp <- spatial_row(
  # draw Tumour last so it sits on top
  sp_ct %>% arrange(cell_type == "Tumour") %>% rename(value = cell_type),
  scale_colour_manual(values = ct_pal, drop = FALSE,
                      guide = guide_legend(override.aes = list(size = 1.5))),
  NULL)
ggsave(file.path(out_dir, "spatial_celltype.pdf"), p_sp, width = fig_w, height = fig_h)

# ---- 3-4. TIS and NE scores: UCell on raw Spatial counts, per cell ---------------
# Gene lists + alias helper from signature_check.R (as pseudobulk_signature.R); UCell ranks genes
# within each cell, so raw counts are a valid input.
suppressPackageStartupMessages({
  library(Seurat)
  library(UCell, lib.loc = "~/R_Library/4.5")
})
src <- readLines(file.path(base_dir, "PN_paper", "signature_check.R"))
eval(parse(text = src[grep("^tis_T", src):(grep("^sig_TIS", src) - 1)]))   # sig_NE, apply_alias
sig_TIS <- c("PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "CCL5", "CXCL9",
             "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3",
             "CD274", "PDCD1LG2", "CD276", "HLA-E", "CD8A", "NKG7")
sc <- bind_rows(lapply(slides, function(s) {
  srt    <- qs_read(file.path(base_dir, s, "tumour_normal_anno_srt.qs2"))
  counts <- GetAssayData(srt, assay = "Spatial", layer = "counts")
  feats  <- lapply(list(TIS = sig_TIS, NE = sig_NE), function(g)
    intersect(apply_alias(g, rownames(counts)), rownames(counts)))
  message(s, ": TIS ", length(feats$TIS), "/18, NE ", length(feats$NE), "/", length(sig_NE), " genes")
  u <- ScoreSignatures_UCell(counts, features = feats)
  coords <- GetTissueCoordinates(srt, which = "centroids")
  idx <- match(colnames(srt), coords$cell); stopifnot(!anyNA(idx))
  out <- data.frame(slide = s, cell = colnames(srt), category = srt$category,
                    x = coords$x[idx], y = coords$y[idx],
                    TIS = u[colnames(srt), "TIS_UCell"], NE = u[colnames(srt), "NE_UCell"])
  rm(srt, counts); invisible(gc())
  out
})) %>%
  mutate(slide_label = slide_lab(slide), category = cat_lab(category))
for (m in c("TIS", "NE")) {
  d <- sc %>% select(slide, slide_label, category, x, y, all_of(m))
  write.csv(d, file.path(out_dir, paste0("spatial_", m, "_score_source.csv")), row.names = FALSE)
  # one colour scale across all slides, capped at the 1st-99th percentile so single outliers
  # do not wash out the rest; high scores drawn on top
  lim <- quantile(d[[m]], c(0.01, 0.99), na.rm = TRUE)
  d <- d %>% rename(value = all_of(m)) %>% arrange(value)
  p <- spatial_row(d,
         scale_colour_gradient(low = "#0058b0", high = "#fffcb9", limits = lim,
                               oob = scales::squish, breaks = scales::breaks_pretty(3)),
         paste(m, "UCell")) &
    theme(plot.background  = element_rect(fill = "black", colour = NA),
          plot.title       = element_text(colour = "white"),
          legend.text      = element_text(colour = "white"),
          legend.title     = element_text(colour = "white"))
  ggsave(file.path(out_dir, paste0("spatial_", m, "_score.pdf")), p, width = fig_w, height = fig_h)
  message(m, " colour limits (1st-99th pct): ", paste(signif(lim, 3), collapse = " to "))
}
print(table(sp_ct$slide_label))
message("Done: ", out_dir)

#!/usr/bin/env Rscript
# 7.4.2.binned_continuum_heatmap.R   (run-once)
# From the 7.4 integrated tumour object (groupdeg UCell scores + groupdeg_pos binarisation):
#  (1) Binned continuum heatmap: cells ordered by batch-corrected pearson cluster (clusters ordered
#      by hclust of their mean UCell profile; within a cluster by the cluster's top module score),
#      cut into ~200 bins that never straddle a cluster, bin means of each module's UCell plotted.
#  (2) Tumour identity UMAP + spatial: groupdeg_pos collapsed as in 9.6 (single modules kept,
#      combos >= 10% of multi-module cells promoted, other combos -> "Transition", none -> "Neg").
#  (3) Pseudobulk heatmap: mean UCell per identity (full groupdeg_pos combo), rows = modules,
#      columns = identities, top annotation = positivity of each module, column names hidden.
# Colour scale follows 7.4.1 FeaturePlot: blue-white-red, white fixed at 0.4, limits = cell-level
# range shared across modules.
#
# Reads:  ~/VisHD/7.4.tumour_integration_pearson/integrated_pearson_srt.qs2
# Writes (groupdeg/): binned_continuum_heatmap.png, binned_continuum_expression.csv,
#   tumour_identity_umap.png, tumour_identity_spatial.png, tumour_identity_per_cell.csv,
#   pseudobulk_identity_heatmap.png, pseudobulk_identity_UCell.csv

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(pals)
  library(ComplexHeatmap)
  library(qs,  lib.loc = "~/R_Library/4.5")
  library(qs2)
})

n_bins         <- 200
PROMOTE_CUTOFF <- 0.10
out_dir <- path.expand("~/VisHD/7.4.tumour_integration_pearson")
gd_dir  <- file.path(out_dir, "groupdeg")
srt <- qs_read(file.path(out_dir, "integrated_pearson_srt.qs2"))

gd_cols <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
stopifnot(length(gd_cols) > 0, "groupdeg_pos" %in% colnames(srt@meta.data))
mods <- sub("_gd_UCell$", "", gd_cols)
md <- srt@meta.data[, gd_cols, drop = FALSE]
colnames(md) <- mods
md$cluster  <- as.character(srt$pearson_clusters_batch)
md$slide    <- as.character(srt$slide)
md$category <- sub("^CB.*", "CB", as.character(srt$category))   # CB / CB1 / CB2 -> CB, else DT
md$pos      <- as.character(srt$groupdeg_pos)          # e.g. "DT-1+/DT-3+", "Neg"
md$x        <- srt$x_centroid; md$y <- srt$y_centroid
emb_b <- Embeddings(srt, "pearsonbatchumap")[, 1:2]
emb_n <- Embeddings(srt, "pearsonumap")[, 1:2]
rm(srt); invisible(gc())

rng <- range(md[, mods], na.rm = TRUE)
mid <- min(max(0.4, rng[1] + 1e-6), rng[2] - 1e-6)
scale_ucell <- function(...) scale_fill_gradientn(colours = c("blue", "white", "red"),
  values = scales::rescale(c(rng[1], mid, rng[2]), from = rng), limits = rng, name = "UCell", ...)

# ── (1) binned continuum heatmap ordered by pearson cluster ───────────────────
clu_mean <- md %>% group_by(cluster) %>% summarise(across(all_of(mods), mean), n = n(), .groups = "drop")
clu_ord  <- clu_mean$cluster[hclust(dist(as.matrix(clu_mean[, mods])))$order]
clu_top  <- setNames(mods[max.col(as.matrix(clu_mean[, mods]), ties.method = "first")], clu_mean$cluster)
clu_n    <- setNames(clu_mean$n, clu_mean$cluster)
bins_per <- pmax(1L, round(n_bins * clu_n[clu_ord] / sum(clu_n)))

bin_tab <- bind_rows(lapply(seq_along(clu_ord), function(k) {
  cl <- clu_ord[k]
  d  <- md[md$cluster == cl, ]
  d  <- d[order(d[[clu_top[[cl]]]]), ]
  d$b <- ceiling(seq_len(nrow(d)) * min(bins_per[[k]], nrow(d)) / nrow(d))
  d %>% group_by(b) %>% summarise(n_cells = n(), across(all_of(mods), mean), .groups = "drop") %>%
    mutate(cluster = cl, .before = 1)
})) %>% mutate(bin = row_number(), .before = 1) %>% select(-b)
write.csv(bin_tab, file.path(gd_dir, "binned_continuum_expression.csv"), row.names = FALSE)

clu_levels <- clu_ord
clu_pal <- setNames(as.vector(polychrome())[seq_along(clu_levels)], clu_levels)
bin_tab$cluster <- factor(bin_tab$cluster, levels = clu_levels)
d_plot <- bin_tab %>% pivot_longer(all_of(mods), names_to = "module", values_to = "UCell") %>%
  mutate(module = factor(module, levels = rev(mods)))
clu_lab <- bin_tab %>% group_by(cluster) %>% summarise(x = mean(bin), .groups = "drop")

p_strip <- ggplot(bin_tab, aes(bin, 1, fill = cluster)) + geom_tile() +
  geom_text(data = clu_lab, aes(x, 1, label = cluster), inherit.aes = FALSE, size = 5) +
  scale_fill_manual(values = clu_pal, name = "pearson\ncluster (batch)") +
  guides(fill = guide_legend(ncol = 2, keyheight = grid::unit(0.4, "cm"))) +
  scale_x_continuous(expand = c(0, 0)) + theme_void(base_size = 18)
p_main <- ggplot(d_plot, aes(bin, module, fill = UCell)) + geom_tile() +
  scale_ucell() + scale_x_continuous(expand = c(0, 0)) +
  labs(x = sprintf("Cells ordered by pearson cluster, then module score (%d bins)", nrow(bin_tab)), y = NULL) +
  theme_bw(base_size = 18) + theme(panel.grid = element_blank())
ggsave(file.path(gd_dir, "binned_continuum_heatmap.png"),
       p_strip / p_main + plot_layout(heights = c(0.5, 5), guides = "collect"),
       width = 18, height = 6.5, dpi = 200)

# ── (2) tumour identity (collapsed as in 9.6) ─────────────────────────────────
md$module_anno <- gsub("+", "", md$pos, fixed = TRUE)
cnt      <- table(md$module_anno)
is_combo <- grepl("/", names(cnt), fixed = TRUE)
shares   <- cnt / sum(cnt[is_combo])          # share of all multi-module (Transition) cells
promoted <- names(cnt)[is_combo & shares >= PROMOTE_CUTOFF]
md$identity <- ifelse(grepl("/", md$module_anno, fixed = TRUE) & !(md$module_anno %in% promoted),
                      "Transition", md$module_anno)
module_pal_base <- c("DT-1" = "#1F78B4", "DT-2" = "#D95F02", "DT-3" = "#7570B3", "DT-4" = "#E7298A", "DT-5" = "#66A61E")
id_pal <- c(Neg = "#D9D9D9", Transition = "#A6A6A6", module_pal_base[mods],
            setNames(grDevices::colorRampPalette(c("#54278F", "#984EA3", "#C51B7D", "#DE77AE", "#F1B6DA"))(length(promoted))[seq_along(promoted)], promoted))
id_pal <- id_pal[intersect(names(id_pal), unique(md$identity))]
md$identity <- factor(md$identity, levels = names(id_pal))
cat("Promoted combos:", if (length(promoted)) paste(promoted, collapse = ", ") else "(none)", "\n")
write.csv(data.frame(cell = rownames(md), slide = md$slide, cluster = md$cluster, groupdeg_pos = md$pos,
                     identity = md$identity), file.path(gd_dir, "tumour_identity_per_cell.csv"), row.names = FALSE)

bottom_first <- function(d) d[order(!(as.character(d$identity) %in% c("Transition", "Neg"))), ]
umap_plot <- function(e, ttl) {
  d <- bottom_first(data.frame(u1 = e[, 1], u2 = e[, 2], identity = md$identity))
  ggplot(d, aes(u1, u2, colour = identity)) + geom_point(size = 0.3) +
    scale_colour_manual(values = id_pal, name = "tumour identity") +
    labs(title = ttl, x = "UMAP_1", y = "UMAP_2") + theme_bw(base_size = 12)
}
# right panel only (pearson UMAP, batch corrected)
ggsave(file.path(gd_dir, "tumour_identity_umap.png"),
       umap_plot(emb_b, "Pearson UMAP\n(batch corrected)") + theme_bw(base_size = 16),
       width = 6, height = 4, dpi = 300)

slides <- sort(unique(md$slide))
sp <- lapply(slides, function(s) {
  d <- bottom_first(data.frame(x = md$x, y = md$y, identity = md$identity)[md$slide == s, ])
  ggplot(d, aes(x, y, colour = identity)) + geom_point(size = 0.2) + coord_fixed() + scale_y_reverse() +
    scale_colour_manual(values = id_pal, name = "tumour identity") + labs(title = s) + theme_bw(base_size = 8)
})
ncf <- min(4, length(slides))
ggsave(file.path(gd_dir, "tumour_identity_spatial.png"),
       wrap_plots(sp, ncol = ncf, guides = "collect"),
       width = ncf * 3.5, height = ceiling(length(slides) / ncf) * 3.5, dpi = 300, limitsize = FALSE)

# ── (3) pseudobulk heatmap: mean UCell per identity (full combo) x category x slide ──
# Columns with fewer than MIN_CELLS cells are dropped (noisy means).
MIN_CELLS <- 10
pb <- md %>% group_by(pos, category, slide) %>%
  summarise(n_cells = n(), across(all_of(mods), mean), .groups = "drop")
cat("pseudobulk columns:", nrow(pb), "; dropped (<", MIN_CELLS, "cells):", sum(pb$n_cells < MIN_CELLS), "\n")
pb <- pb[pb$n_cells >= MIN_CELLS, ]
pos_mat <- sapply(mods, function(m) vapply(strsplit(pb$pos, "/", fixed = TRUE), function(p) paste0(m, "+") %in% p, logical(1)))
ord <- order(rowSums(pos_mat), do.call(order, as.data.frame(-pos_mat * 1L)), pb$category, pb$slide)
pb <- pb[ord, ]; pos_mat <- pos_mat[ord, , drop = FALSE]
write.csv(pb, file.path(gd_dir, "pseudobulk_identity_UCell.csv"), row.names = FALSE)

mat <- t(as.matrix(pb[, mods])); colnames(mat) <- paste(pb$pos, pb$category, pb$slide, sep = "|")
ann_df <- as.data.frame(ifelse(pos_mat, "pos", "neg")); colnames(ann_df) <- mods
ann_col <- setNames(lapply(mods, function(m) c(neg = "grey90", pos = "black")), mods)
slide_lv  <- sort(unique(pb$slide))
slide_pal <- setNames(as.vector(brewer.set1(length(slide_lv))), slide_lv)
top_ann <- HeatmapAnnotation(df = ann_df, col = ann_col, annotation_name_side = "left",
                             show_legend = c(TRUE, rep(FALSE, length(mods) - 1)),
                             annotation_legend_param = list(title = "positive"), gap = grid::unit(0.5, "mm"))
bottom_ann <- HeatmapAnnotation(category = pb$category, slide = pb$slide,
                                col = list(category = c(CB = "#E6AB02", DT = "#1B9E77"), slide = slide_pal),
                                annotation_name_side = "left", gap = grid::unit(0.5, "mm"))
ht <- Heatmap(mat, name = "mean UCell",
              col = circlize::colorRamp2(c(0, 0.25, 0.5), c("blue", "white", "red")),
              cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE,
              top_annotation = top_ann, bottom_annotation = bottom_ann, row_names_gp = grid::gpar(fontsize = 12),
              column_title = "Pseudobulk by tumour identity (groupdeg_pos) x category x slide")
png(file.path(gd_dir, "pseudobulk_identity_heatmap.png"), width = 20, height = 5.5, units = "in", res = 200)
draw(ht)
dev.off()
cat("Done.\n")

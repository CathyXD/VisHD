# thesis_plots/scripts/ch3_5_groupdeg_integration.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 5 — post-treatment tumour modules (groupdeg DT-1..DT-5,
#           names kept as DT-1..DT-5) on the tumour-only integration (batch-corrected
#           scPearsonPCA UMAP "pearsonbatchumap"):
#             (a) UCell FeaturePlots, 1x5 (per-panel colour scale, as the original)
#             (b) UCell FeaturePlots, 2x3 (shared colour scale, legend in the 6th slot)
#             (c) tumour identity UMAP (collapsed groupdeg_pos, as 7.4.2 / 9.6)
#             (d) binned continuum heatmap (cells ordered by pearson cluster, 204 bins)
#
# Reproduces:
#   7.4.1.redraw_groupdeg_1x5.R      -> 7.4.tumour_integration_pearson/groupdeg/FeaturePlot_batch_corrected_groupdeg_1x5.png
#   7.4.1.tumour_integration_pearson.R -> (2x3 variant of the same FeaturePlots; no original PNG on disk)
#   7.4.2.binned_continuum_heatmap.R -> groupdeg/tumour_identity_umap.png, groupdeg/binned_continuum_heatmap.png
#
# Input   : ~/VisHD/7.4.tumour_integration_pearson/integrated_pearson_srt.qs2
#             (meta: DT-k_gd_UCell; reduction pearsonbatchumap; also used for the cell-level UCell range)
#           ~/VisHD/7.4.tumour_integration_pearson/groupdeg/tumour_identity_per_cell.csv   (identity per cell)
#           ~/VisHD/7.4.tumour_integration_pearson/groupdeg/binned_continuum_expression.csv (bin means)
#
# Output  : ~/VisHD/thesis_plots/chapter 3/5/
#             umap_dt_module_ucell_1x5.pdf        (18 x 4 cm, width x height)
#             umap_dt_module_ucell_2x3.pdf        (12 x 8 cm) -> chapter 3/supplementary/ (no guide size)
#             umap_tumour_identity.pdf              (4 x 4 cm)
#             heatmap_dt_module_binned_continuum.pdf (13 x 4 cm)
#           ~/VisHD/thesis_plots/chapter 3/5/source_data/
#             umap_dt_module_ucell_1x5.csv / umap_dt_module_ucell_2x3.csv (cell, UMAP_1, UMAP_2, DT-k UCell)
#             umap_tumour_identity.csv               (cell, slide, UMAP_1, UMAP_2, identity)
#             heatmap_dt_module_binned_continuum.csv (bin, cluster, n_cells, mean UCell per module)
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=80G --time=1:00:00 thesis_plots/run_thesis.slurm scripts/ch3_5_groupdeg_integration.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({
  library(Seurat); library(qs2); library(dplyr); library(tidyr); library(patchwork); library(pals)
})

sec <- "5"
out <- chapter_dir(sec)
in_dir <- path.expand("~/VisHD/7.4.tumour_integration_pearson")

srt <- qs_read(file.path(in_dir, "integrated_pearson_srt.qs2"))
gd_cols <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
mods    <- prepost(sub("_gd_UCell$", "", gd_cols))          # DT-1..DT-5
emb     <- Embeddings(srt, "pearsonbatchumap")[, 1:2]
df <- data.frame(cell = colnames(srt), UMAP_1 = emb[, 1], UMAP_2 = emb[, 2],
                 setNames(srt@meta.data[, gd_cols], mods), check.names = FALSE)
rm(srt); invisible(gc())

# ── (a)/(b) UCell FeaturePlots ───────────────────────────────────────────────
# Diverging scale, white fixed at 0.4 (as 7.4.1), blue/red = pal_diverging ends.
ucell_scale <- function(rng) {
  mid <- min(max(0.4, rng[1] + 1e-6), rng[2] - 1e-6)
  scale_colour_gradientn(colours = unname(pal_diverging[c("low", "mid", "high")]),
                         values = scales::rescale(c(rng[1], mid, rng[2]), from = rng),
                         limits = rng, name = "UCell")
}
fp <- function(m, rng) {
  d <- df[order(df[[m]]), ]                                   # order = TRUE: high on top
  d$panel <- m                                                # facet strip = module name
  p <- ggplot(d, aes(UMAP_1, UMAP_2, colour = .data[[m]])) +
    geom_point(size = 0.15, stroke = 0, shape = 16) + ucell_scale(rng) +
    scale_x_continuous(breaks = c(-3, 0, 3)) +
    facet_wrap(~ panel) + labs(x = "UMAP 1", y = "UMAP 2")
  rasterise_points(thesis_style(p) + theme(legend.key.width = unit(0.15, "cm")))
}
src_fp <- df[, c("cell", "UMAP_1", "UMAP_2", mods)]

p15 <- wrap_plots(lapply(mods, function(m) fp(m, range(df[[m]], na.rm = TRUE))), nrow = 1)
save_thesis(p15, file.path(out, "umap_dt_module_ucell_1x5.pdf"), 18, 4)
save_source(src_fp, sec, "umap_dt_module_ucell_1x5")

rng_all <- range(as.matrix(df[, mods]), na.rm = TRUE)
p23 <- wrap_plots(c(lapply(mods, function(m) fp(m, rng_all)), list(guide_area())),
                  nrow = 2, ncol = 3, guides = "collect")
save_thesis(p23, file.path(chapter_dir("supplementary"), "umap_dt_module_ucell_2x3.pdf"), 12, 8)   # no guide size -> supplementary
save_source(src_fp, "supplementary", "umap_dt_module_ucell_2x3")

# ── (c) tumour identity UMAP ─────────────────────────────────────────────────
idt <- read.csv(file.path(in_dir, "groupdeg", "tumour_identity_per_cell.csv"), check.names = FALSE)
stopifnot(all(df$cell %in% idt$cell))
idt <- idt[match(df$cell, idt$cell), ]
d <- data.frame(cell = df$cell, slide = idt$slide, UMAP_1 = df$UMAP_1, UMAP_2 = df$UMAP_2,
                identity = prepost(idt$identity))
combos <- sort(unique(grep("/", d$identity, value = TRUE)))
lv <- c("Neg", "Transition", intersect(names(pal_module), d$identity), combos)
d$identity <- factor(d$identity, levels = lv)
d <- d[order(!(d$identity %in% c("Neg", "Transition"))), ]   # Neg/Transition drawn underneath
p_id <- ggplot(d, aes(UMAP_1, UMAP_2, colour = identity)) +
  geom_point(size = 0.15, stroke = 0, shape = 16) +
  scale_colour_manual(values = pal_module_all(lv), name = "Tumour identity") +
  guides(colour = guide_legend(ncol = 2, override.aes = list(size = 1))) +
  labs(x = "UMAP 1", y = "UMAP 2")
p_id <- rasterise_points(thesis_style(p_id) +                       # 4 x 4 cm: legend underneath
  theme(legend.position = "bottom", legend.title = element_blank(), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1, "mm"), legend.key.size = unit(0.15, "cm")))
save_thesis(p_id, file.path(out, "umap_tumour_identity.pdf"), 4, 4)
save_source(d, sec, "umap_tumour_identity")

# ── (d) binned continuum heatmap ─────────────────────────────────────────────
# Bins/cluster order are the cached 7.4.2 table; colour limits = cell-level UCell range
# shared across modules (as 7.4.2).
bt <- read.csv(file.path(in_dir, "groupdeg", "binned_continuum_expression.csv"), check.names = FALSE)
colnames(bt) <- prepost(colnames(bt))
clu_lv <- unique(as.character(bt$cluster))
bt$cluster <- factor(as.character(bt$cluster), levels = clu_lv)
# pearson cluster colours: polychrome, in heatmap order, as 7.4.2
# TODO move to 00_palettes.R (pal_pearson_cluster; 32 tumour-integration clusters)
pal_pearson_cluster <- setNames(as.vector(polychrome())[seq_along(clu_lv)], clu_lv)
d_long <- bt %>% pivot_longer(all_of(mods), names_to = "module", values_to = "UCell") %>%
  mutate(module = factor(module, levels = rev(mods)))
clu_lab <- bt %>% group_by(cluster) %>% summarise(x = mean(bin), nb = n(), .groups = "drop") %>%
  filter(nb >= 3)                                             # label only clusters wide enough
mid <- min(max(0.4, rng_all[1] + 1e-6), rng_all[2] - 1e-6)
p_strip <- ggplot(bt, aes(bin, 1, fill = cluster)) + geom_tile() +
  geom_text(data = clu_lab, aes(x, 1, label = cluster), inherit.aes = FALSE, size = 5 / .pt) +
  scale_fill_manual(values = pal_pearson_cluster, name = "Pearson cluster") +
  guides(fill = guide_legend(ncol = 6, keyheight = unit(0.15, "cm"), keywidth = unit(0.15, "cm"))) +
  scale_x_continuous(expand = c(0, 0)) + theme_void(base_size = 6) +
  theme(legend.title = element_text(size = 6), legend.text = element_text(size = 5))
p_main <- ggplot(d_long, aes(bin, module, fill = UCell)) + geom_raster() +
  scale_fill_gradientn(colours = unname(pal_diverging[c("low", "mid", "high")]),
                       values = scales::rescale(c(rng_all[1], mid, rng_all[2]), from = rng_all),
                       limits = rng_all, name = "UCell") +
  scale_x_continuous(expand = c(0, 0)) +
  labs(x = sprintf("Cells ordered by Pearson cluster, then module score (%d bins)", nrow(bt)), y = NULL)
p_main <- thesis_style(p_main) + theme(axis.line = element_blank(),
                                        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3))
p_bin <- p_strip / p_main + plot_layout(heights = c(0.6, 5), guides = "collect")
save_thesis(p_bin, file.path(out, "heatmap_dt_module_binned_continuum.pdf"), 13, 4)
save_source(bt, sec, "heatmap_dt_module_binned_continuum")
cat("Done.\n")

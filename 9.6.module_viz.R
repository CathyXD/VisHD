# 9.6.module_viz.R  (run-once, all 8 samples)
# Simplified module_group (module_anno) / final_annotation visualization.
# Reads LUT-245-XX/tumour_normal_anno_srt.qs2 per sample (written by 9.1), collapses
# module_anno/final_annotation to a legible scheme: single modules kept as-is; any
# multi-module combo whose GLOBAL (pooled across all 8 samples) share of the multi-module ("Transition") cells is
# >= 10% is promoted to its own category (coloured from a distinct magenta/purple palette,
# separate from the single-module palette); every other combo collapses to one "Transition"
# bucket. Regenerates
# the DimPlot/ImageDimPlot/barplot formats from 9.1 plus the aggregate UMAP/spatial-centroid
# scatter formats from 9.2 using a new fixed, reusable color palette. Adds two further tiers:
# (C) tumour-cell module-proportion statistics (barplot/Wilcoxon-boxplot/heatmap) by category
# and subclone, and (D) a module co-expression network (nodes = single-module purity, edges =
# pairwise co-occurrence, computed from the raw, uncollapsed module_anno).
#
# Tumour identity (module_anno) is recalled from the 7.4 tumour-only integration: the pooled-GMM
# binarisation of the groupdeg UCell scores (groupdeg_pos, e.g. "DT-1+/DT-3+" -> "DT-1/DT-3")
# in 7.4.tumour_integration_pearson/integrated_pearson_srt.qs2, matched by "<slide>_<barcode>".
# Normal cells keep their 9.1 labels.
#
# Two input modes (first arg):
#   Rscript 9.6.module_viz.R           tumour+normal: per-sample tumour_normal_anno_srt.qs2
#                                      (outputs under ~/VisHD/9.6.module_viz/)
#   Rscript 9.6.module_viz.R tumour    tumour only: the 7.4 integrated object itself (all tumour
#                                      cells, UCell scores, 7.4 calls); per-sample subsets use the
#                                      integrated pearson / batch-corrected UMAPs and rebuilt
#                                      centroid FOVs. Outputs under ~/VisHD/9.6.module_viz/tumour_only/
#
# Outputs under ~/VisHD/9.6.module_viz/ (or tumour_only/):
#   <sample>/{dimplot,spatial,barplots}/   per-sample plots (Tier A)
#   aggregate/{umap,spatial,combined_tables}/   cross-sample pooled plots (Tier B)
#   proportions/   module-proportion barplot/boxplot/heatmap + tables (Tier C)
#   network/   module co-expression network figures + tables (Tier D)

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(qs2)
  library(ComplexHeatmap)
})

PROMOTE_CUTOFF <- 0.10   # share of all multi-module ("Transition") cells above which a combo gets its own category
LABEL_CUTOFF   <- 0.20   # heatmap tiles above this get a text label

# ── Label collapsing (promoted = combo strings kept as their own category) ────
collapse_module_label <- function(x, promoted = character(0)) {
  x <- as.character(x); out <- x
  out[x %in% c("Neg", "Unscored")] <- "Neg"
  is_combo <- grepl("/", x, fixed = TRUE)
  out[is_combo & !(x %in% promoted)] <- "Transition"
  out
}
collapse_final_anno_label <- function(x, promoted = character(0)) {
  x <- as.character(x)
  is_tum <- startsWith(x, "Tumour ")
  x[is_tum] <- paste0("Tumour ", collapse_module_label(sub("^Tumour ", "", x[is_tum]), promoted))
  x
}

# Distinct magenta/purple family for promoted (visible-transition) combos — kept
# visually separate from module_pal_base's blue/orange/green single-module hues
# and from the generic grey Transition/Neg colors, instead of an RGB blend of the
# constituent single-module colors (which read as washed-out versions of them).
promoted_pal_pool <- grDevices::colorRampPalette(
  c("#54278F", "#984EA3", "#C51B7D", "#DE77AE", "#F1B6DA"))

# ── Base palette (single modules + fixed greys/pink) ───────────────────────────
module_pal_base <- c(
  "DT-1" = "#1F78B4", "DT-2" = "#D95F02", "DT-3" = "#7570B3",
  "DT-4" = "#E7298A", "DT-5" = "#66A61E", "CB-only" = "#E6AB02"
)
NEG_COL <- "#D9D9D9"; TRANSITION_COL <- "#A6A6A6"; NORMAL_COL <- "#F4CAE4"

normal_ct_levels <- c("CAF", "Smooth muscle", "Endo/Pericyte", "Macrophages",
                       "B/T cells", "Plasma", "Epithelial", "SVEC", "Glial cells")
normal_ct_pal <- setNames(
  c("#8DD3C7", "#FFFFB3", "#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69", "#FCCDE5", "#BC80BD"),
  normal_ct_levels
)
stopifnot(length(normal_ct_levels) == 9, length(module_pal_base) == 6)

# ── Input mode + 7.4 tumour calls ───────────────────────────────────────────────
TUMOUR_ONLY <- "tumour" %in% commandArgs(trailingOnly = TRUE)
cat("Input mode:", if (TUMOUR_ONLY) "tumour only (7.4 integrated object)" else "tumour + normal (per-sample 9.1 objects)", "\n")

qs_path_74 <- path.expand("~/VisHD/7.4.tumour_integration_pearson/integrated_pearson_srt.qs2")
big <- qs_read(qs_path_74)
stopifnot("groupdeg_pos" %in% colnames(big@meta.data))
calls <- data.frame(cell = colnames(big), slide = as.character(big$slide),
                    module_anno = gsub("+", "", as.character(big$groupdeg_pos), fixed = TRUE),
                    stringsAsFactors = FALSE)
if (!TUMOUR_ONLY) { rm(big); invisible(gc()) }

modules6 <- names(module_pal_base)
if (TUMOUR_ONLY)   # only modules actually present in the 7.4 groupdeg set (drops "CB-only")
  modules6 <- intersect(modules6, unlist(strsplit(unique(calls$module_anno), "/", fixed = TRUE)))
single_module_final_names <- paste0("Tumour ", modules6)

# Overwrite tumour-cell module_anno / final_annotation with the 7.4 calls (tumour+normal mode;
# cells are matched as "<slide>_<barcode>"). Normal cells are left untouched.
apply_74_calls <- function(srt, sample) {
  hit <- match(paste0(sample, "_", colnames(srt)), calls$cell)
  is_tum <- srt$compartment == "Tumour"
  use <- is_tum & !is.na(hit)
  if (any(is_tum & is.na(hit)))
    message(sample, ": ", sum(is_tum & is.na(hit)), " tumour cells have no 7.4 call — keeping 9.1 module_anno")
  ma <- as.character(srt$module_anno); ma[use] <- calls$module_anno[hit[use]]
  fa <- as.character(srt$final_annotation); fa[is_tum] <- paste("Tumour", ma[is_tum])
  srt$module_anno <- ma; srt$final_annotation <- fa
  srt
}

# ── Output roots ─────────────────────────────────────────────────────────────────
viz_root <- path.expand(if (TUMOUR_ONLY) "~/VisHD/9.6.module_viz/tumour_only" else "~/VisHD/9.6.module_viz")
agg_dir  <- file.path(viz_root, "aggregate")
prop_dir <- file.path(viz_root, "proportions")
net_dir  <- file.path(viz_root, "network")
for (d in c(agg_dir, prop_dir, net_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ── Helpers ───────────────────────────────────────────────────────────────────

sub_pal <- function(x, pal) pal[intersect(names(pal), unique(as.character(x)))]

get_centroids <- function(srt) {
  co <- tryCatch(Seurat::GetTissueCoordinates(srt, which = "centroids"), error = function(e) NULL)
  if (is.null(co)) {
    if (all(c("x_centroid", "y_centroid") %in% colnames(srt@meta.data)))
      return(data.frame(cell = colnames(srt), x = srt$x_centroid, y = srt$y_centroid))
    return(data.frame(cell = colnames(srt), x = NA_real_, y = NA_real_))
  }
  id_col <- intersect(c("cell", "barcode", "id"), colnames(co))[1]
  idx <- match(colnames(srt), co[[id_col]])
  data.frame(cell = colnames(srt), x = co$x[idx], y = co$y[idx])
}

# count+proportion stacked bars (patchwork "/"), with a companion csv
barplot_comp <- function(meta, group_var, fill_var, fill_pal, outfile) {
  d <- meta[!is.na(meta[[group_var]]) & !is.na(meta[[fill_var]]), ]
  if (nrow(d) == 0) return(invisible(NULL))
  tab <- d %>%
    dplyr::count(.data[[group_var]], .data[[fill_var]], name = "n") %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()
  write.csv(tab, sub("\\.png$", ".csv", outfile), row.names = FALSE)

  lv <- intersect(names(fill_pal), unique(as.character(tab[[fill_var]])))
  tab[[fill_var]] <- factor(tab[[fill_var]], levels = lv)
  pal <- fill_pal[lv]

  mkplot <- function(yvar, ylab) {
    ggplot(tab, aes(.data[[group_var]], .data[[yvar]], fill = .data[[fill_var]])) +
      geom_col() +
      scale_fill_manual(values = pal, name = fill_var) +
      labs(y = ylab, x = group_var) +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }
  p <- mkplot("n", "count") / mkplot("prop", "proportion")
  ggsave(outfile, p, width = max(5, length(unique(tab[[group_var]])) * 1.2),
         height = 8, dpi = 300, limitsize = FALSE)
}

wilcox_bracket_pvals <- function(prop_df, group_var) {
  out <- list()
  for (m in unique(prop_df$module_simple)) {
    sub <- prop_df[prop_df$module_simple == m, ]
    groups <- sort(unique(sub[[group_var]]))
    if (length(groups) < 2) next
    for (cb in combn(groups, 2, simplify = FALSE)) {
      v1 <- sub$prop[sub[[group_var]] == cb[1]]
      v2 <- sub$prop[sub[[group_var]] == cb[2]]
      if (length(v1) < 2 || length(v2) < 2) next
      pv <- tryCatch(wilcox.test(v1, v2)$p.value, error = function(e) NA_real_)
      out[[length(out) + 1]] <- data.frame(module_simple = m, g1 = cb[1], g2 = cb[2], p = pv)
    }
  }
  if (length(out) == 0) return(data.frame())
  do.call(rbind, out)
}

plot_prop_barplot <- function(prop_df, group_var, module_levels, module_pal, outfile) {
  pooled <- prop_df %>%
    dplyr::group_by(.data[[group_var]], module_simple) %>%
    dplyr::summarise(n = sum(n), .groups = "drop") %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::mutate(prop = n / sum(n)) %>%
    dplyr::ungroup()
  pooled$module_simple <- factor(pooled$module_simple,
                                  levels = intersect(module_levels, unique(pooled$module_simple)))
  p <- ggplot(pooled, aes(.data[[group_var]], prop, fill = module_simple)) +
    geom_col() +
    scale_fill_manual(values = module_pal, name = "module") +
    labs(y = "proportion of tumour cells", x = group_var) +
    theme_bw(base_size = 10)
  ggsave(outfile, p, width = 6, height = 6, dpi = 300, limitsize = FALSE)
}

plot_prop_boxplot <- function(prop_df, group_var, module_levels, outfile, ylab = "per-sample proportion") {
  prop_df$module_simple <- factor(prop_df$module_simple,
                                   levels = intersect(module_levels, unique(prop_df$module_simple)))
  pv_df <- wilcox_bracket_pvals(prop_df, group_var)
  ymax <- prop_df %>% dplyr::group_by(module_simple) %>% dplyr::summarise(ymax = max(prop, na.rm = TRUE))

  p <- ggplot(prop_df, aes(.data[[group_var]], prop)) +
    geom_boxplot(aes(fill = .data[[group_var]]), outlier.shape = NA, alpha = 0.6) +
    geom_line(aes(group = sample), colour = "grey40", alpha = 0.6, linewidth = 0.4) +   # pairs: same sample across groups
    geom_point(size = 1.5) +
    facet_wrap(~ module_simple, scales = "free_y") +
    labs(y = ylab, x = group_var) +
    theme_bw(base_size = 9) + theme(legend.position = "none")

  if (nrow(pv_df) > 0) {
    ann <- merge(pv_df, ymax, by = "module_simple")
    ann$label <- sprintf("p=%.3f", ann$p)
    ann$y <- ann$ymax * 1.1
    glevels <- sort(unique(prop_df[[group_var]]))
    ann$x1 <- match(ann$g1, glevels); ann$x2 <- match(ann$g2, glevels)
    ann$xmid <- (ann$x1 + ann$x2) / 2
    p <- p +
      geom_segment(data = ann, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE) +
      geom_text(data = ann, aes(x = xmid, y = y * 1.03, label = label), inherit.aes = FALSE, size = 2.8)
  }
  ggsave(outfile, p, width = 10, height = 8, dpi = 300, limitsize = FALSE)
}

# heatmap tiles get a text label (percentage) when the value exceeds LABEL_CUTOFF
plot_prop_heatmap <- function(prop_df, group_var, module_levels, outfile) {
  pooled <- prop_df %>%
    dplyr::group_by(.data[[group_var]], module_simple) %>%
    dplyr::summarise(mean_prop = mean(prop), .groups = "drop")
  mods <- intersect(module_levels, unique(pooled$module_simple))
  grps <- sort(unique(pooled[[group_var]]))
  mat <- matrix(0, nrow = length(mods), ncol = length(grps), dimnames = list(mods, grps))
  for (r in seq_len(nrow(pooled)))
    mat[pooled$module_simple[r], as.character(pooled[[group_var]][r])] <- pooled$mean_prop[r]
  ht <- ComplexHeatmap::Heatmap(mat, name = "mean proportion",
    cluster_rows = FALSE, cluster_columns = FALSE,
    row_names_gp = grid::gpar(fontsize = 9), column_title = paste("module proportion by", group_var),
    cell_fun = function(j, i, x, y, width, height, fill) {
      v <- mat[i, j]
      if (v > LABEL_CUTOFF) grid::grid.text(sprintf("%.0f%%", v * 100), x, y, gp = grid::gpar(fontsize = 8))
    })
  png(outfile, width = max(4, length(grps) * 1.2 + 2), height = max(4, length(mods) * 0.4 + 2), units = "in", res = 200)
  ComplexHeatmap::draw(ht)
  dev.off()
}

# fixed circular layout, shared across every network figure
layout_df <- data.frame(module = modules6,
                         angle = seq(0, 2 * pi, length.out = length(modules6) + 1)[seq_along(modules6)])
layout_df$x <- cos(layout_df$angle); layout_df$y <- sin(layout_df$angle)

compute_module_network <- function(module_anno_vec) {
  n_total <- length(module_anno_vec)
  parts_list <- strsplit(module_anno_vec, "/", fixed = TRUE)
  nodes <- data.frame(module = modules6,
                       prop = sapply(modules6, function(m) sum(module_anno_vec == m) / max(n_total, 1)))
  edges <- do.call(rbind, lapply(combn(modules6, 2, simplify = FALSE), function(pr) {
    both <- sum(vapply(parts_list, function(p) pr[1] %in% p && pr[2] %in% p, logical(1)))
    data.frame(from = pr[1], to = pr[2], prop = both / max(n_total, 1))
  }))
  list(nodes = nodes, edges = edges, n = n_total)
}

plot_module_network <- function(nodes, edges, title, size_max) {
  nd <- merge(nodes, layout_df, by = "module")
  nd$module <- factor(nd$module, levels = modules6)
  ed <- merge(edges, layout_df[, c("module", "x", "y")], by.x = "from", by.y = "module")
  ed <- merge(ed, layout_df[, c("module", "x", "y")], by.x = "to", by.y = "module", suffixes = c("1", "2"))
  ed <- ed[ed$prop > 0, ]

  p <- ggplot() +
    (if (nrow(ed) > 0) geom_segment(data = ed, aes(x = x1, y = y1, xend = x2, yend = y2,
        linewidth = prop, alpha = prop), colour = "#999999", lineend = "round")) +
    geom_point(data = nd, aes(x, y, size = prop, colour = module)) +
    geom_text(data = nd, aes(x * 1.25, y * 1.25, label = module), size = 3) +
    scale_colour_manual(values = module_pal_base, guide = "none") +
    scale_size_area(max_size = 20, limits = c(0, size_max), name = "single-module\nproportion") +
    scale_linewidth(range = c(0.2, 6), guide = "none") +
    scale_alpha(range = c(0.2, 0.9), guide = "none") +
    coord_fixed(xlim = c(-1.6, 1.6), ylim = c(-1.6, 1.6)) +
    theme_void(base_size = 10) +
    labs(title = title)
  p
}

# put single-module rows last in a dataframe so geom_point draws them on top
prioritise_rows <- function(d, colour_var, priority_names) d[order(d[[colour_var]] %in% priority_names), ]

# put Transition/Neg rows first (drawn at the bottom) — used for the spatial
# plots, so the definite single-module/Normal calls stay on top instead of
# being obscured by the ambiguous/unscored cells.
order_transition_neg_bottom <- function(d, colour_var) {
  is_bottom <- as.character(d[[colour_var]]) %in% c("Transition", "Tumour Transition", "Neg", "Tumour Neg")
  d[order(!is_bottom), ]
}

paths   <- system("realpath ~/VisHD/LUT-245-*/", intern = TRUE)
samples <- basename(paths)

# ── Phase 0: lightweight scan to find globally-promoted combos ────────────────
cat("==== Phase 0: module_anno combo frequencies from the 7.4 calls ====\n")
combo_counts <- as.list(table(calls$module_anno))
is_combo_nm <- grepl("/", names(combo_counts), fixed = TRUE)
n_combo_cells <- sum(unlist(combo_counts)[is_combo_nm])   # cells that would otherwise be "Transition"
combo_props <- unlist(combo_counts) / n_combo_cells
promoted_combos <- names(combo_props)[is_combo_nm & combo_props >= PROMOTE_CUTOFF]
cat("Promoted combos (>=", PROMOTE_CUTOFF * 100, "% of", n_combo_cells, "multi-module (Transition) cells):\n")
if (length(promoted_combos) == 0) cat("  (none)\n") else
  print(round(sort(combo_props[promoted_combos], decreasing = TRUE) * 100, 1))

promoted_colors <- setNames(promoted_pal_pool(length(promoted_combos))[seq_along(promoted_combos)],
                             promoted_combos)
module_simple_pal <- c(Normal = NORMAL_COL, Neg = NEG_COL, Transition = TRANSITION_COL, module_pal_base, promoted_colors)
# Reuses module_simple_pal's own values (not a separate reconstruction) so the
# tumour side of final_annotation_simple is always colour-identical to it.
tumour_side_pal <- setNames(
  module_simple_pal[c(modules6, "Neg", "Transition", names(promoted_colors))],
  paste0("Tumour ", c(modules6, "Neg", "Transition", names(promoted_colors)))
)
final_anno_simple_pal <- c(normal_ct_pal, tumour_side_pal)
module_levels_tumour <- c("Neg", "Transition", modules6, promoted_combos)

# ── Phase 1 (Tier A): per-sample loop, accumulating data for Tiers B/C/D ──────
grouping_vars <- c("SpaNorm_snn_res.1", "banksy_clusters", "pearson_clusters",
                    "category", "subclone", "compartment")
if (TUMOUR_ONLY) grouping_vars <- c("pearson_clusters", "pearson_clusters_batch", "category", "subclone")
vars <- list(module_simple = module_simple_pal, final_annotation_simple = final_anno_simple_pal)

agg_long_list  <- list()
prop_rows_cat  <- list()
prop_rows_sub  <- list()
ucell_rows     <- list()
net_meta_list  <- list()

for (arg in seq_along(paths)) {
  i <- samples[arg]
  cat("\n====", i, "====\n")
  if (TUMOUR_ONLY) {
    srt <- subset(big, cells = calls$cell[calls$slide == i])
    for (im in Images(srt)) srt[[im]] <- NULL
    hit <- match(colnames(srt), calls$cell)
    srt$module_anno <- calls$module_anno[hit]
    srt$compartment <- "Tumour"
    srt$final_annotation <- paste("Tumour", srt$module_anno)
    srt[["tfov"]] <- CreateFOV(coords = CreateCentroids(data.frame(x = srt$x_centroid, y = srt$y_centroid,
                                                                    row.names = colnames(srt))),
                               type = "centroids", assay = "Spatial")
  } else {
    setwd(paths[arg])
    srt <- apply_74_calls(qs_read("tumour_normal_anno_srt.qs2"), i)
  }

  srt$module_simple           <- collapse_module_label(srt$module_anno, promoted_combos)
  srt$final_annotation_simple <- collapse_final_anno_label(srt$final_annotation, promoted_combos)

  meta <- srt@meta.data
  meta$category <- ifelse(grepl("^CB", meta$category), "CB", meta$category)

  sample_dir  <- file.path(viz_root, i)
  dim_dir     <- file.path(sample_dir, "dimplot")
  spatial_dir <- file.path(sample_dir, "spatial")
  bar_dir     <- file.path(sample_dir, "barplots")
  for (d in c(dim_dir, spatial_dir, bar_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

  var_pals <- list()
  for (vn in names(vars)) {
    x <- as.character(meta[[vn]])
    pal <- sub_pal(x, vars[[vn]])
    fcol <- paste0(vn, "_f")
    srt@meta.data[[fcol]] <- factor(x, levels = names(pal))
    var_pals[[vn]] <- list(col = fcol, pal = pal)
  }
  priority_names <- list(module_simple = modules6, final_annotation_simple = single_module_final_names)

  reducs <- if (TUMOUR_ONLY) list(pearsonumap = "pearsonumap", pearsonbatchumap = "pearsonbatchumap") else
    list(umap = "umap", pearsonumap = "pearsonumap")
  if ("banksy0.2.umap" %in% Reductions(srt)) reducs$banksyumap <- "banksy0.2.umap"

  for (rn in names(reducs)) for (vn in names(vars)) {
    ord <- intersect(priority_names[[vn]], names(var_pals[[vn]]$pal))
    p <- DimPlot(srt, reduction = reducs[[rn]], group.by = var_pals[[vn]]$col, cols = var_pals[[vn]]$pal,
                 order = if (length(ord) > 0) ord else NULL) +
      ggtitle(paste(i, rn, vn))
    ggsave(file.path(dim_dir, sprintf("dimplot_%s_%s.png", rn, vn)), p,
           width = 8, height = 7, dpi = 300, limitsize = FALSE)
  }

  for (vn in names(vars)) {
    p <- ImageDimPlot(srt, fov = if (TUMOUR_ONLY) "tfov" else NULL, group.by = var_pals[[vn]]$col, cols = var_pals[[vn]]$pal,
                       border.color = "#00000000", size = 0.3) + ggtitle(paste(i, vn))
    ggsave(file.path(spatial_dir, sprintf("imagedimplot_%s.png", vn)), p,
           width = 8, height = 7, dpi = 200, limitsize = FALSE)
  }

  for (gv in grouping_vars) {
    barplot_comp(meta, gv, "module_simple", module_simple_pal,
                 file.path(bar_dir, sprintf("barplot_%s_by_module_simple.png", gv)))
    barplot_comp(meta, gv, "final_annotation_simple", final_anno_simple_pal,
                 file.path(bar_dir, sprintf("barplot_%s_by_final_annotation_simple.png", gv)))
  }

  # accumulate Tier B
  have_reduc <- function(r) r %in% Reductions(srt)
  emb <- function(r) if (have_reduc(r)) as.data.frame(Embeddings(srt, r)[, 1:2]) else
    setNames(data.frame(matrix(NA_real_, ncol(srt), 2)), c("V1", "V2"))
  u  <- emb("umap");        colnames(u)  <- c("umap1", "umap2")
  pu <- emb("pearsonumap"); colnames(pu) <- c("pumap1", "pumap2")
  pb <- emb("pearsonbatchumap"); colnames(pb) <- c("pbumap1", "pbumap2")
  centroids <- if (TUMOUR_ONLY) data.frame(cell = colnames(srt), x = srt$x_centroid, y = srt$y_centroid) else get_centroids(srt)

  agg_long_list[[i]] <- data.frame(
    slide = i, compartment = meta$compartment, category = meta$category,
    subclone = as.character(meta$subclone),
    module_simple = as.character(meta$module_simple),
    final_annotation_simple = as.character(meta$final_annotation_simple),
    umap1 = u$umap1, umap2 = u$umap2, pumap1 = pu$pumap1, pumap2 = pu$pumap2,
    pbumap1 = pb$pbumap1, pbumap2 = pb$pbumap2,
    x_centroid = centroids$x, y_centroid = centroids$y
  )

  # accumulate Tier C/D (tumour cells only)
  tmeta <- meta[meta$compartment == "Tumour", ]
  if (nrow(tmeta) > 0) {
    prop_rows_cat[[i]] <- tmeta %>%
      dplyr::count(category, module_simple, name = "n") %>%
      dplyr::group_by(category) %>% dplyr::mutate(prop = n / sum(n)) %>% dplyr::ungroup() %>%
      dplyr::mutate(sample = i)
    prop_rows_sub[[i]] <- tmeta %>%
      dplyr::filter(as.character(subclone) %in% c("1", "2")) %>%
      dplyr::count(subclone, module_simple, name = "n") %>%
      dplyr::group_by(subclone) %>% dplyr::mutate(prop = n / sum(n)) %>% dplyr::ungroup() %>%
      dplyr::mutate(sample = i)
    gd_ucell_cols <- grep("_gd_UCell$", colnames(tmeta), value = TRUE)
    if (length(gd_ucell_cols) > 0)   # per-sample mean groupdeg UCell by category (CB/DT)
      ucell_rows[[i]] <- tmeta %>%
        dplyr::group_by(category) %>%
        dplyr::summarise(dplyr::across(dplyr::all_of(gd_ucell_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
        tidyr::pivot_longer(-category, names_to = "module_simple", values_to = "prop") %>%
        dplyr::mutate(module_simple = sub("_gd_UCell$", "", module_simple), sample = i)
    net_meta_list[[i]] <- data.frame(
      sample = i, category = tmeta$category, subclone = as.character(tmeta$subclone),
      module_anno = as.character(tmeta$module_anno)
    )
  }

  rm(srt); gc()
}

# ── Tier B: cross-sample aggregate ──────────────────────────────────────────
agg_big_df <- do.call(rbind, agg_long_list)
agg_big_df$module_simple <- factor(agg_big_df$module_simple, levels = names(module_simple_pal))
agg_big_df$final_annotation_simple <- factor(agg_big_df$final_annotation_simple, levels = names(final_anno_simple_pal))

slide_levels <- names(agg_long_list)
n_slides <- length(slide_levels)
ncf <- min(4, n_slides)
nr  <- ceiling(n_slides / ncf)

agg_umap_dir <- file.path(agg_dir, "umap")
agg_spa_dir  <- file.path(agg_dir, "spatial")
agg_tbl_dir  <- file.path(agg_dir, "combined_tables")
for (d in c(agg_umap_dir, agg_spa_dir, agg_tbl_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
write.csv(agg_big_df, file.path(agg_tbl_dir, "per_cell_long.csv"), row.names = FALSE)

# aggregate embedding ("dimplot") scatter — single-module points drawn last/on top
save_agg_scatter <- function(xcol, ycol, colour_var, pal, title, file, pooled = FALSE) {
  d <- agg_big_df[!is.na(agg_big_df[[xcol]]), ]
  if (nrow(d) == 0) { message("No ", xcol, " embedding — skipping ", file); return(invisible(NULL)) }
  prio <- if (colour_var == "module_simple") modules6 else single_module_final_names
  d <- prioritise_rows(d, colour_var, prio)
  p <- ggplot(d, aes(.data[[xcol]], .data[[ycol]], colour = .data[[colour_var]])) +
    geom_point(size = 0.3) +
    (if (!pooled) facet_wrap(~ slide, ncol = ncf, scales = if (TUMOUR_ONLY) "fixed" else "free")) +
    scale_colour_manual(values = pal, name = colour_var) +
    labs(title = title, x = "UMAP_1", y = "UMAP_2") +
    theme_bw(base_size = 8)
  if (pooled) ggsave(file, p, width = 8, height = 7, dpi = 300, limitsize = FALSE)
  else ggsave(file, p, width = ncf * 3.2, height = nr * 3.2, dpi = 300, limitsize = FALSE)
}
save_agg_scatter("umap1", "umap2", "module_simple", module_simple_pal,
                  "SpaNorm UMAP — module (simplified)", file.path(agg_umap_dir, "spanorm_module_simple_by_slide.png"))
save_agg_scatter("umap1", "umap2", "final_annotation_simple", final_anno_simple_pal,
                  "SpaNorm UMAP — final annotation (simplified)", file.path(agg_umap_dir, "spanorm_final_annotation_simple_by_slide.png"))
save_agg_scatter("pumap1", "pumap2", "module_simple", module_simple_pal,
                  "Pearson UMAP — module (simplified)", file.path(agg_umap_dir, "pearson_module_simple_by_slide.png"))
save_agg_scatter("pumap1", "pumap2", "final_annotation_simple", final_anno_simple_pal,
                  "Pearson UMAP — final annotation (simplified)", file.path(agg_umap_dir, "pearson_final_annotation_simple_by_slide.png"))

if (TUMOUR_ONLY) for (vn in c("module_simple", "final_annotation_simple")) {
  pal_v <- if (vn == "module_simple") module_simple_pal else final_anno_simple_pal
  for (emb_nm in c("pbumap", "pumap")) {
    lab <- if (emb_nm == "pbumap") "Pearson batch-corrected UMAP" else "Pearson UMAP"
    xy  <- paste0(emb_nm, 1:2)
    tag <- if (emb_nm == "pbumap") "pearsonbatch" else "pearson"
    save_agg_scatter(xy[1], xy[2], vn, pal_v, paste(lab, "—", vn, "(all tumour cells)"),
                     file.path(agg_umap_dir, sprintf("%s_%s_pooled.png", tag, vn)), pooled = TRUE)
  }
  save_agg_scatter("pbumap1", "pbumap2", vn, pal_v, paste("Pearson batch-corrected UMAP —", vn),
                   file.path(agg_umap_dir, sprintf("pearsonbatch_%s_by_slide.png", vn)))
}

# facet_wrap(scales="free") + coord_fixed() is rejected by the installed ggplot2 — one
# fixed-aspect ggplot per slide, combined via patchwork (fix already used in 9.2).
save_agg_scatter_sp <- function(colour_var, pal, title, file) {
  d_sp <- agg_big_df[!is.na(agg_big_df$x_centroid), ]
  if (nrow(d_sp) == 0) { message("No centroids — skipping ", file); return(invisible(NULL)) }
  plots <- lapply(slide_levels, function(s) {
    d <- d_sp[d_sp$slide == s, ]
    d <- order_transition_neg_bottom(d, colour_var)
    ggplot(d, aes(x_centroid, y_centroid, colour = .data[[colour_var]])) +
      geom_point(size = 0.2) +
      coord_fixed() + scale_y_reverse() +
      scale_colour_manual(values = pal, name = colour_var) +
      labs(title = s) + theme_bw(base_size = 8)
  })
  p <- patchwork::wrap_plots(plots, ncol = ncf) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(title = title)
  ggsave(file, p, width = ncf * 3.2, height = nr * 3.2, dpi = 300, limitsize = FALSE)
}
save_agg_scatter_sp("module_simple", module_simple_pal, "Tissue centroids — module (simplified)",
                     file.path(agg_spa_dir, "spatial_module_simple_by_slide.png"))
save_agg_scatter_sp("final_annotation_simple", final_anno_simple_pal, "Tissue centroids — final annotation (simplified)",
                     file.path(agg_spa_dir, "spatial_final_annotation_simple_by_slide.png"))

# ── Tier C: module proportion statistics (tumour cells only) ─────────────────
prop_cat_df <- do.call(rbind, prop_rows_cat)
prop_sub_df <- do.call(rbind, prop_rows_sub)
write.csv(prop_cat_df, file.path(prop_dir, "proportion_table_by_category.csv"), row.names = FALSE)
write.csv(prop_sub_df, file.path(prop_dir, "proportion_table_by_subclone.csv"), row.names = FALSE)

plot_prop_barplot(prop_cat_df, "category", module_levels_tumour, module_simple_pal,
                   file.path(prop_dir, "barplot_module_simple_by_category.png"))
plot_prop_barplot(prop_sub_df, "subclone", module_levels_tumour, module_simple_pal,
                   file.path(prop_dir, "barplot_module_simple_by_subclone.png"))
plot_prop_boxplot(prop_cat_df, "category", module_levels_tumour,
                   file.path(prop_dir, "boxplot_module_proportion_by_category.png"))
plot_prop_boxplot(prop_sub_df, "subclone", module_levels_tumour,
                   file.path(prop_dir, "boxplot_module_proportion_by_subclone.png"))
if (length(ucell_rows) > 0) {
  ucell_cat_df <- do.call(rbind, ucell_rows)
  write.csv(ucell_cat_df, file.path(prop_dir, "UCell_mean_table_by_category.csv"), row.names = FALSE)
  plot_prop_boxplot(ucell_cat_df, "category", unique(ucell_cat_df$module_simple),
                     file.path(prop_dir, "boxplot_UCell_by_category.png"), ylab = "per-sample mean UCell")
}
plot_prop_heatmap(prop_cat_df, "category", module_levels_tumour,
                   file.path(prop_dir, "heatmap_module_by_category.png"))
plot_prop_heatmap(prop_sub_df, "subclone", module_levels_tumour,
                   file.path(prop_dir, "heatmap_module_by_subclone.png"))

# ── Tier D: module co-expression network (tumour cells only, raw module_anno) ─
net_meta_all <- do.call(rbind, net_meta_list)
cat_vals <- c("CB", "DT")

# one node-size scale for every network figure: limit = max node proportion over all scopes
net_scopes <- c(lapply(net_meta_list, function(d) d$module_anno),
                unlist(lapply(net_meta_list, function(d) lapply(cat_vals, function(cv) d$module_anno[d$category == cv])), recursive = FALSE),
                lapply(cat_vals, function(cv) net_meta_all$module_anno[net_meta_all$category == cv]))
net_size_max <- max(vapply(Filter(function(v) length(v) > 0, net_scopes),
                           function(v) max(compute_module_network(v)$nodes$prop), numeric(1)))

# D1: per sample, faceted
per_sample_nets <- lapply(names(net_meta_list), function(s) {
  res <- compute_module_network(net_meta_list[[s]]$module_anno)
  plot_module_network(res$nodes, res$edges, title = s, size_max = net_size_max)
})
ggsave(file.path(net_dir, "network_by_sample.png"),
       patchwork::wrap_plots(per_sample_nets, ncol = ncf, guides = "collect") +
         patchwork::plot_annotation(title = "Module co-expression network — per sample"),
       width = ncf * 3.5, height = nr * 3.5, dpi = 300, limitsize = FALSE)

# D2: per category, faceted by sample (one file per category)
for (cat_val in cat_vals) {
  plots <- Filter(Negate(is.null), lapply(names(net_meta_list), function(s) {
    d <- net_meta_list[[s]]; d <- d[d$category == cat_val, ]
    if (nrow(d) == 0) return(NULL)
    res <- compute_module_network(d$module_anno)
    plot_module_network(res$nodes, res$edges, title = s, size_max = net_size_max)
  }))
  if (length(plots) == 0) next
  ggsave(file.path(net_dir, sprintf("network_%s_by_sample.png", cat_val)),
         patchwork::wrap_plots(plots, ncol = ncf, guides = "collect") +
           patchwork::plot_annotation(title = paste("Module co-expression network —", cat_val, "by sample")),
         width = ncf * 3.5, height = ceiling(length(plots) / ncf) * 3.5, dpi = 300, limitsize = FALSE)
}

# D3: per category, pooled across samples
pooled_plots <- Filter(Negate(is.null), lapply(cat_vals, function(cat_val) {
  d <- net_meta_all[net_meta_all$category == cat_val, ]
  if (nrow(d) == 0) return(NULL)
  res <- compute_module_network(d$module_anno)
  plot_module_network(res$nodes, res$edges, title = cat_val, size_max = net_size_max)
}))
ggsave(file.path(net_dir, "network_by_category_pooled.png"),
       patchwork::wrap_plots(pooled_plots, ncol = 2, guides = "collect") +
         patchwork::plot_annotation(title = "Module co-expression network — pooled by category"),
       width = 8, height = 5, dpi = 300, limitsize = FALSE)

# node/edge tables across all three scopes, for reproducibility
node_rows <- list(); edge_rows <- list()
add_scope <- function(scope_type, sample, category, module_anno_vec) {
  res <- compute_module_network(module_anno_vec)
  node_rows[[length(node_rows) + 1]] <<- cbind(scope = scope_type, sample = sample, category = category, res$nodes)
  edge_rows[[length(edge_rows) + 1]] <<- cbind(scope = scope_type, sample = sample, category = category, res$edges)
}
for (s in names(net_meta_list)) add_scope("sample", s, NA, net_meta_list[[s]]$module_anno)
for (s in names(net_meta_list)) for (cat_val in cat_vals) {
  d <- net_meta_list[[s]]; d <- d[d$category == cat_val, ]
  if (nrow(d) > 0) add_scope("sample_category", s, cat_val, d$module_anno)
}
for (cat_val in cat_vals) {
  d <- net_meta_all[net_meta_all$category == cat_val, ]
  if (nrow(d) > 0) add_scope("category_pooled", NA, cat_val, d$module_anno)
}
write.csv(do.call(rbind, node_rows), file.path(net_dir, "network_nodes.csv"), row.names = FALSE)
write.csv(do.call(rbind, edge_rows), file.path(net_dir, "network_edges.csv"), row.names = FALSE)

cat("\n==================== 9.6 module_viz done ====================\n")

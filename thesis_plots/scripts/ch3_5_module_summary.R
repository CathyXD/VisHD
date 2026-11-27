# thesis_plots/scripts/ch3_5_module_summary.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 5 — summary figures for the post-treatment tumour
#           modules (groupdeg DT-1..DT-5, names kept as DT-1..DT-5), built from saved
#           tables only (no Seurat object):
#             (a) pseudobulk identity heatmap (mean UCell per groupdeg_pos x category x slide)
#             (b) per-sample module proportion, Pre vs Post (paired lines, Wilcoxon)
#             (c) per-sample mean module UCell, Pre vs Post (paired lines, Wilcoxon)
#             (d) module co-expression networks (per sample; Pre/Post per sample; pooled)
#             (e) top-3 recurrent enriched pathways per module (per-sample pos vs neg GSEA)
#             (f) top-3 positive / top-3 negative pathways per module (pseudobulk DESeq2 GSEA)
#
# Reproduces:
#   7.4.2.binned_continuum_heatmap.R -> 7.4.tumour_integration_pearson/groupdeg/pseudobulk_identity_heatmap.png
#   9.6.module_viz.R tumour (Tier C)  -> 9.6.module_viz/tumour_only/proportions/boxplot_module_proportion_by_category.png
#                                        9.6.module_viz/tumour_only/proportions/boxplot_UCell_by_category.png
#   9.6.module_viz.R tumour (Tier D)  -> 9.6.module_viz/tumour_only/network/network_{by_sample,CB_by_sample,
#                                        DT_by_sample,by_category_pooled}.png
#   6.4.2.1.redraw_top3_pathways_1x5.R -> 6.4.merged_module_analysis/pathway_enrichment/top_pathways_top3_per_module_pos.png
#   6.4.2.2.DESeq2_signature_top_pathways.R -> 6.4.merged_module_analysis/DESeq2_signature_pos/
#                                        top_pathways_top3pos_top3neg_per_module.png
#
# Input   : ~/VisHD/7.4.tumour_integration_pearson/groupdeg/pseudobulk_identity_UCell.csv
#           ~/VisHD/9.6.module_viz/tumour_only/aggregate/combined_tables/per_cell_long.csv
#             (tumour cells: slide, category, module_simple) -> proportions recomputed, zero-filled
#           ~/VisHD/9.6.module_viz/tumour_only/proportions/UCell_mean_table_by_category.csv
#           ~/VisHD/9.6.module_viz/tumour_only/network/network_nodes.csv, network_edges.csv
#           ~/VisHD/6.4.merged_module_analysis/pathway_enrichment/top3_pathways_per_module_pos.csv
#           ~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos/top_pathways_top3pos_top3neg_per_module.csv
#
# Output  : ~/VisHD/thesis_plots/chapter 3/5/   (sizes width x height)
#             network_module_coexpression_pre_by_sample.pdf   (8 x 4 cm)
#             network_module_coexpression_post_by_sample.pdf  (8 x 4 cm)
#             barplot_top3pos_top3neg_pathways_per_module.pdf (18 x 4 cm; modules side by side)
#           ~/VisHD/thesis_plots/chapter 3/supplementary/   (no size in the guide)
#             heatmap_pseudobulk_tumour_identity_ucell.pdf     (16 x 6 cm)
#             boxplot_module_proportion_pre_post.pdf          (12 x 10 cm)
#             boxplot_module_ucell_pre_post.pdf               (12 x 7 cm)
#             network_module_coexpression_by_sample.pdf       (16 x 9 cm)
#             network_module_coexpression_pre_post_pooled.pdf (10 x 5.5 cm)
#             barplot_top3_recurrent_pathways_per_module.pdf  (16 x 5 cm)
#           <section>/source_data/<same name>.csv for each PDF
#             + boxplot_module_proportion_pre_post_stats.csv, boxplot_module_ucell_pre_post_stats.csv
#             + network_*_edges.csv (node table under the PDF name, edges alongside)
#
# Run     : light (tables only), e.g. on the login node:
#           cd $MYSCRATCH && module load singularity/4.3.5-slurm &&
#           singularity exec -c -B $MYSCRATCH:$HOME spatial_4.5v6.sif \
#             Rscript ~/VisHD/thesis_plots/scripts/ch3_5_module_summary.R
#           or: sbatch --mem=20G --time=0:30:00 thesis_plots/run_thesis.slurm scripts/ch3_5_module_summary.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(stringr); library(ComplexHeatmap); library(igraph)
})

sec <- "5"
out <- chapter_dir(sec)
V  <- path.expand("~/VisHD")
mods <- names(pal_module)                                    # DT-1..DT-5

# Gene-set collection colours: pal_geneset (00_palettes.R)

# Module-label order: singles, promoted combos, Transition, Neg
module_levels <- function(x) {
  x <- unique(as.character(x))
  c(intersect(mods, x), sort(grep("/", x, value = TRUE)), intersect(c("Transition", "Neg"), x))
}

# ── (a) pseudobulk identity heatmap ─────────────────────────────────────────
pb <- read.csv(file.path(V, "7.4.tumour_integration_pearson/groupdeg/pseudobulk_identity_UCell.csv"),
               check.names = FALSE)                          # already filtered (>=10 cells) and ordered
colnames(pb) <- prepost(colnames(pb))
pb$pos <- prepost(pb$pos); pb$category <- prepost(pb$category)
pb$slide <- short_slide(pb$slide)   # "07" ... "20"
pos_mat <- sapply(mods, function(m) vapply(strsplit(pb$pos, "/", fixed = TRUE),
                                           function(p) paste0(m, "+") %in% p, logical(1)))
mat <- t(as.matrix(pb[, mods]))
ann_df <- as.data.frame(ifelse(pos_mat, "Positive", "Negative")); colnames(ann_df) <- mods
ann_col <- setNames(lapply(mods, function(m) c(Negative = "grey90", Positive = "black")), mods)
gp_ann <- grid::gpar(fontsize = 5)
lgd_par <- list(title_gp = grid::gpar(fontsize = 6), labels_gp = grid::gpar(fontsize = 5),
                grid_height = unit(2, "mm"), grid_width = unit(2, "mm"))
top_ann <- HeatmapAnnotation(df = ann_df, col = ann_col, annotation_name_side = "left",
                             annotation_name_gp = gp_ann, simple_anno_size = unit(1.5, "mm"),
                             show_legend = c(TRUE, rep(FALSE, length(mods) - 1)),
                             annotation_legend_param = c(list(title = "Module call"), lgd_par),
                             gap = unit(0.3, "mm"))
bot_ann <- HeatmapAnnotation(Category = pb$category, Slide = pb$slide,
                             col = list(Category = pal_category, Slide = pal_slide[unique(pb$slide)]),
                             annotation_name_side = "left", annotation_name_gp = gp_ann,
                             simple_anno_size = unit(1.5, "mm"),
                             annotation_legend_param = list(Category = c(list(at = c("Pre", "Post")), lgd_par), Slide = lgd_par),
                             gap = unit(0.3, "mm"))
ht <- Heatmap(mat, name = "Mean UCell",
              col = circlize::colorRamp2(c(0, 0.25, 0.5), unname(pal_diverging[c("low", "mid", "high")])),
              cluster_rows = FALSE, cluster_columns = FALSE, show_column_names = FALSE,
              top_annotation = top_ann, bottom_annotation = bot_ann,
              row_names_gp = grid::gpar(fontsize = 6), heatmap_legend_param = lgd_par)
# no size in the guide -> supplementary
save_thesis(ht, file.path(chapter_dir("supplementary"), "heatmap_pseudobulk_tumour_identity_ucell.pdf"), 16, 6)
save_source(pb, "supplementary", "heatmap_pseudobulk_tumour_identity_ucell")

# ── (b)/(c) Pre vs Post boxplots ─────────────────────────────────────────────
# Wilcoxon rank-sum (unpaired, as 9.6); grey lines join the same sample.
prepost_box <- function(d, ylab, name, ncol, w, h, sec_out = sec) {
  d$category <- factor(d$category, levels = c("Pre", "Post"))
  d$module   <- factor(d$module, levels = module_levels(d$module))
  st <- d %>% group_by(module) %>%
    summarise(n_pre = sum(category == "Pre"), n_post = sum(category == "Post"),
              p = wilcox.test(value[category == "Pre"], value[category == "Post"])$p.value,
              y = max(value) * 1.1, .groups = "drop") %>%
    mutate(label = sprintf("p = %.3f", p), test = "Wilcoxon rank-sum (two-sided, unpaired)")
  p <- ggplot(d, aes(category, value)) +
    geom_boxplot(aes(fill = category), outlier.shape = NA, alpha = 0.6, linewidth = 0.25) +
    geom_line(aes(group = sample), colour = "grey40", alpha = 0.6, linewidth = 0.25) +
    geom_point(size = 0.5) +
    geom_segment(data = st, aes(x = 1, xend = 2, y = y, yend = y), linewidth = 0.25, inherit.aes = FALSE) +
    geom_text(data = st, aes(x = 1.5, y = y * 1.04, label = label), vjust = 0, size = 5 / .pt,
              inherit.aes = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    scale_fill_manual(values = pal_category) +
    facet_wrap(~ module, scales = "free_y", ncol = ncol) +
    labs(x = "Category", y = ylab)
  p <- rasterise_points(thesis_style(p) + theme(legend.position = "none"))
  save_thesis(p, file.path(chapter_dir(sec_out), paste0(name, ".pdf")), w, h)
  save_source(d, sec_out, name)
  save_source(st, sec_out, paste0(name, "_stats"))
}

# Default (ZERO_FILL = FALSE): use the ORIGINAL 9.6 per-sample proportion table
#   (9.6.module_viz/tumour_only/proportions/proportion_table_by_category.csv), which
#   omits samples with zero cells of a module (n = 5-7) and reproduces the original
#   Wilcoxon p-values exactly (e.g. DT-1 p = 0.035).
# ZERO_FILL = TRUE (alternative): recount from per_cell_long.csv and treat a missing
#   module as proportion 0 (n = 8 per group) — changes p-values (DT-1 p = 0.27).
ZERO_FILL <- FALSE
if (!ZERO_FILL) {
  prop <- read.csv(file.path(V, "9.6.module_viz/tumour_only/proportions/proportion_table_by_category.csv")) %>%
    transmute(sample, category = prepost(category), module = prepost(module_simple), n, value = prop)
} else {
  pcl <- read.csv(file.path(V, "9.6.module_viz/tumour_only/aggregate/combined_tables/per_cell_long.csv"))
  pcl <- pcl[pcl$compartment == "Tumour", ]
  prop <- pcl %>% mutate(category = prepost(category), module = prepost(module_simple)) %>%
    count(sample = slide, category, module, name = "n") %>%
    complete(nesting(sample, category), module, fill = list(n = 0)) %>%
    group_by(sample, category) %>% mutate(value = n / sum(n)) %>% ungroup()
}
prepost_box(prop, "Per-sample proportion", "boxplot_module_proportion_pre_post", 3, 12, 10,
            sec_out = "supplementary")   # no guide size

uc <- read.csv(file.path(V, "9.6.module_viz/tumour_only/proportions/UCell_mean_table_by_category.csv")) %>%
  transmute(sample, category = prepost(category), module = prepost(module_simple), value = prop)
prepost_box(uc, "Per-sample mean UCell", "boxplot_module_ucell_pre_post", 3, 12, 7,
            sec_out = "supplementary")   # no guide size

# ── (d) co-expression networks ───────────────────────────────────────────────
# Fixed circular layout (igraph layout_in_circle == 9.6's cos/sin angles), nodes = single-module
# proportion (one size scale for every figure), edges = pair co-occurrence proportion.
nodes <- read.csv(file.path(V, "9.6.module_viz/tumour_only/network/network_nodes.csv"))
edges <- read.csv(file.path(V, "9.6.module_viz/tumour_only/network/network_edges.csv"))
nodes$module <- prepost(nodes$module); edges$from <- prepost(edges$from); edges$to <- prepost(edges$to)
nodes$category <- prepost(nodes$category); edges$category <- prepost(edges$category)
lay <- layout_in_circle(make_full_graph(length(mods)))
layout_df <- data.frame(module = mods, x = lay[, 1], y = lay[, 2])
size_max <- max(nodes$prop)

plot_network <- function(scope, panel_var, name, ncol, w, h, cat_val = NULL, sec_out = sec) {
  nd <- nodes[nodes$scope == scope, ]; ed <- edges[edges$scope == scope, ]
  if (!is.null(cat_val)) { nd <- nd[nd$category == cat_val, ]; ed <- ed[ed$category == cat_val, ] }
  nd$panel <- nd[[panel_var]]; ed$panel <- ed[[panel_var]]
  lv <- if (panel_var == "category") c("Pre", "Post") else sort(unique(nd$panel))
  nd$panel <- factor(nd$panel, levels = lv); ed$panel <- factor(ed$panel, levels = lv)
  nd <- merge(nd, layout_df, by = "module")
  ed <- merge(ed, setNames(layout_df, c("from", "x1", "y1")), by = "from")
  ed <- merge(ed, setNames(layout_df, c("to", "x2", "y2")), by = "to")
  ed <- ed[ed$prop > 0, ]
  p <- ggplot() +
    geom_segment(data = ed, aes(x = x1, y = y1, xend = x2, yend = y2, linewidth = prop, alpha = prop),
                 colour = "#999999", lineend = "round") +
    geom_point(data = nd, aes(x, y, size = prop, colour = module)) +
    geom_text(data = nd, aes(x * 1.45, y * 1.45, label = module), size = 4 / .pt) +
    scale_colour_manual(values = pal_module, guide = "none") +
    scale_size_area(max_size = if (w < 10) 3 else 6, limits = c(0, size_max), name = "Single-module\nproportion") +
    scale_linewidth(range = c(0.1, if (w < 10) 1.2 else 2.5), guide = "none") +
    scale_alpha(range = c(0.2, 0.9), guide = "none") +
    coord_fixed(xlim = c(-1.9, 1.9), ylim = c(-1.9, 1.9)) +
    facet_wrap(~ panel, ncol = ncol)
  p <- thesis_style(p) + theme(axis.line = element_blank(), axis.text = element_blank(),
                               axis.ticks = element_blank(), axis.title = element_blank(),
                               panel.spacing = unit(0.5, "mm"), legend.key.size = unit(0.2, "cm"))
  save_thesis(p, file.path(chapter_dir(sec_out), paste0(name, ".pdf")), w, h)
  save_source(nd[, c("panel", "module", "prop", "x", "y")], sec_out, name)
  save_source(ed[, c("panel", "from", "to", "prop")], sec_out, paste0(name, "_edges"))
}
# guide: network_CB_by_sample / network_DT_by_sample 4 x 8 (h x w); the rest have no size -> supplementary
plot_network("sample",          "sample",   "network_module_coexpression_by_sample",      4, 16, 9,
             sec_out = "supplementary")
plot_network("sample_category", "sample",   "network_module_coexpression_pre_by_sample",  4, 8, 4, "Pre")
plot_network("sample_category", "sample",   "network_module_coexpression_post_by_sample", 4, 8, 4, "Post")
plot_network("category_pooled", "category", "network_module_coexpression_pre_post_pooled", 2, 10, 5.5,
             sec_out = "supplementary")

# ── (e)/(f) pathway bar charts ───────────────────────────────────────────────
# Display labels as in 6.4.2.2: collection prefix dropped, words capitalised, source tag appended.
special <- c(AR = "AR", MYC = "MYC", EMT = "EMT", RNA = "RNA", TRNA = "tRNA", DNA = "DNA",
             TNFA = "TNFα", NFKB = "NF-κB", STK33 = "STK33", KRAS = "KRAS", RELA = "RELA",
             G2 = "G2", V1 = "V1", ATP = "ATP", UP = "Up", DN = "Dn")
cap_word <- function(w) {
  if (!nzchar(w)) return(w)
  parts <- vapply(strsplit(w, "[-.]")[[1]], function(core) {
    up <- toupper(core)
    if (!is.na(special[up])) special[[up]]
    else if (grepl("[0-9]", up)) up
    else paste0(toupper(substr(core, 1, 1)), tolower(substring(core, 2)))
  }, "")
  seps <- regmatches(w, gregexpr("[-.]", w))[[1]]
  paste0(parts, c(seps, ""), collapse = "")
}
clean_label <- function(id, geneset) {
  tag <- switch(geneset, Hallmark = " (Hallmark)", C6 = " (C6)",
                C5 = paste0(" (", sub("^GO(BP|CC|MF)_.*$", "\\1", id), ")"), "")
  x <- gsub("_", " ", sub("^(HALLMARK|GOBP|GOCC|GOMF)_", "", id))
  x <- sub("^LYSINE N METHYL", "LYSINE N-METHYL", x)
  w <- vapply(strsplit(x, " ", fixed = TRUE)[[1]], cap_word, "")
  small <- tolower(w) %in% c("via", "of", "and", "in", "to", "the", "for", "by") & seq_along(w) > 1
  w[small] <- tolower(w[small])
  paste0(paste(w, collapse = " "), tag)
}
bar_panels <- function(d, yvar, ylab, name, w, h, text_var = NULL, zero_line = FALSE,
                       vertical = FALSE, wrap = 28, sec_out = sec) {
  d <- d %>% mutate(module = factor(prepost(signature), levels = mods),
                    label = str_wrap(mapply(clean_label, ID, geneset), width = wrap),
                    plot_id = paste(module, label, sep = "||"))
  d$plot_id <- factor(d$plot_id, levels = rev(d$plot_id))
  p <- ggplot(d, aes(plot_id, .data[[yvar]], fill = geneset)) + geom_col(width = 0.8) +
    coord_flip() +
    (if (vertical) facet_grid(module ~ ., scales = "free_y", space = "free_y")
     else facet_wrap(~ module, scales = "free_y", nrow = 1)) +
    scale_x_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
    scale_fill_manual(values = pal_geneset, name = "Gene set") +
    labs(x = NULL, y = ylab)
  if (!is.null(text_var))
    p <- p + geom_text(aes(label = .data[[text_var]]), hjust = -0.3, size = 5 / .pt) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.25)))
  if (zero_line) {
    rng <- max(abs(d[[yvar]])) * 1.1
    p <- p + geom_hline(yintercept = 0, linewidth = 0.25) +
      scale_y_continuous(limits = c(-rng, rng), breaks = c(-3, 0, 3))   # few ticks: narrow panels
  }
  p <- thesis_style(p) + theme(axis.text.y = element_text(size = 5, lineheight = 0.8),
                               legend.position = if (vertical) "right" else "bottom",
                               legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
                               panel.spacing = unit(1, "mm"))
  save_thesis(p, file.path(chapter_dir(sec_out), paste0(name, ".pdf")), w, h)
  save_source(select(d, -plot_id), sec_out, name)
}

top3 <- read.csv(file.path(V, "6.4.merged_module_analysis/pathway_enrichment/top3_pathways_per_module_pos.csv")) %>%
  group_by(signature) %>% arrange(desc(n_recur), desc(mean_NES), .by_group = TRUE) %>% ungroup()
bar_panels(top3, "mean_NES", "Average NES", "barplot_top3_recurrent_pathways_per_module",
           16, 5, text_var = "n_recur", sec_out = "supplementary")   # no guide size

top6 <- read.csv(file.path(V, "6.4.merged_module_analysis/DESeq2_signature_pos/top_pathways_top3pos_top3neg_per_module.csv")) %>%
  group_by(signature) %>% arrange(desc(NES), .by_group = TRUE) %>% ungroup()
# guide 4 x 18 (h x w): modules side by side (1 x 5)
bar_panels(top6, "NES", "NES", "barplot_top3pos_top3neg_pathways_per_module", 18, 4, zero_line = TRUE,
           vertical = FALSE, wrap = 36)
cat("Done.\n")

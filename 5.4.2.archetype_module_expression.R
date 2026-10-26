#!/usr/bin/env Rscript
# 5.4.2.archetype_module_expression.R   (run-once)
# Archetype-module counterpart of 5.4.tumour_expression_proportion.R's AR/NE panels.
# For each archetype module in public_signature/clean_module.Rds (AR, Inflammation,
# NE1, NE2, Cycling, Glycolysis), in tumour cells only, DT vs CB:
#   - per-gene positive-proportion boxplots (paired Wilcoxon across samples)
#   - per-gene pseudobulk SpaNorm z-score heatmap (genes x sample_category)
#   - per-cell module score (AddModuleScore, SpaNorm): per-sample boxplot,
#     DT-vs-CB boxplot of sample means, and a module x sample_category heatmap
# Outputs go in 5.4.expression_proportion/png/ next to the 5.4 figures.
#
#   Rscript 5.4.2.archetype_module_expression.R

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ComplexHeatmap)
  library(circlize)
  library(AUCell, lib.loc = "~/R_Library/4.5")
})

samples  <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
              "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
base_dir <- "~/VisHD"
outdir   <- file.path(base_dir, "5.4.expression_proportion")
png_dir  <- file.path(outdir, "png")
dir.create(png_dir, showWarnings = FALSE, recursive = TRUE)

mods <- readRDS(file.path(base_dir, "public_signature", "clean_module.Rds"))
if (length(mods) == 6)                       # same naming as 7.1.normalcell_integration_pearson.r
  names(mods) <- c("AR", "Inflammation", "NE1", "NE2", "Cycling", "Glycolysis")
mods <- lapply(mods, unique)
mod_genes <- unique(unlist(mods, use.names = FALSE))
cat("Modules:", paste(names(mods), lengths(mods), sep = "=", collapse = ", "), "\n")

cat_cols <- c(CB = "steelblue", DT = "firebrick")
# Wrap a title/subtitle so it fits a figure `width_in` inches wide (cpi = characters per inch).
wrap_to <- function(x, width_in, cpi) paste(strwrap(x, floor(width_in * cpi)), collapse = "\n")

# ── Per-sample aggregation (no per-cell gene table kept) ──────────────────────
prop_list <- list(); pb_list <- list(); score_list <- list(); auc_list <- list()
for (s in samples) {
  f <- file.path(base_dir, s, "tumour", "tumour_srt.qs2")
  if (!file.exists(f)) { message("Skipping ", s, " - missing tumour_srt.qs2"); next }
  message("Loading ", s)
  obj <- qs_read(f)
  obj$category_bin <- ifelse(obj$category == "DT", "DT",
                       ifelse(grepl("^CB", obj$category), "CB", NA_character_))
  avail  <- intersect(mod_genes, rownames(obj))
  counts <- GetAssayData(obj, assay = "Spatial", layer = "counts")[avail, , drop = FALSE]
  expr   <- GetAssayData(obj, assay = "SpaNorm", layer = "data")[avail, , drop = FALSE]

  for (cat_v in c("DT", "CB")) {
    cells <- colnames(obj)[!is.na(obj$category_bin) & obj$category_bin == cat_v]
    if (length(cells) == 0) next
    prop_list[[length(prop_list) + 1]] <- data.frame(
      sample = s, gene = avail, category = cat_v, n_cells = length(cells),
      prop = Matrix::rowSums(counts[, cells, drop = FALSE] > 0) / length(cells))
    pb_list[[length(pb_list) + 1]] <- data.frame(
      sample = s, gene = avail, category = cat_v,
      value = Matrix::rowMeans(expr[, cells, drop = FALSE]))
  }

  # module scores on SpaNorm data; modules need >= 2 genes present
  DefaultAssay(obj) <- "SpaNorm"
  feats <- lapply(mods, intersect, rownames(obj))
  keep  <- names(feats)[lengths(feats) >= 2]
  obj   <- AddModuleScore(obj, features = feats[keep], name = "ArchMod")
  for (k in seq_along(keep))
    score_list[[length(score_list) + 1]] <- data.frame(
      sample = s, cell = colnames(obj), module = keep[k],
      score = obj@meta.data[[paste0("ArchMod", k)]], category = obj$category_bin)
  # AUCell on the full raw counts (rank-based, per cell); modules need >= 2 genes.
  # Per-cell AUC is averaged within each sample x category (pseudobulk) below.
  counts_full <- GetAssayData(obj, assay = "Spatial", layer = "counts")
  sets_auc    <- lapply(mods, intersect, rownames(counts_full))
  sets_auc    <- sets_auc[lengths(sets_auc) >= 2]
  rankings    <- AUCell_buildRankings(counts_full, plotStats = FALSE, verbose = FALSE)
  auc_mat     <- getAUC(AUCell_calcAUC(sets_auc, rankings, verbose = FALSE))   # modules x cells
  for (cat_v in c("DT", "CB")) {
    cells <- colnames(obj)[!is.na(obj$category_bin) & obj$category_bin == cat_v]
    if (length(cells) == 0) next
    auc_list[[length(auc_list) + 1]] <- data.frame(
      sample = s, category = cat_v, item = rownames(auc_mat),
      value = rowMeans(auc_mat[, cells, drop = FALSE]), stringsAsFactors = FALSE)
  }
  rm(obj, counts, expr, counts_full, rankings, auc_mat); gc()
}
prop_df  <- bind_rows(prop_list)
pb_df    <- bind_rows(pb_list)
score_df <- bind_rows(score_list) %>% filter(!is.na(category))
write.csv(prop_df,  file.path(outdir, "archetype_module_gene_proportion.csv"), row.names = FALSE)
write.csv(pb_df,    file.path(outdir, "archetype_module_gene_pseudobulk.csv"), row.names = FALSE)

# ── Paired Wilcoxon (DT vs CB across samples) ────────────────────────────────
paired_p <- function(d, value) {
  w <- d %>% select(sample, category, all_of(value)) %>%
    pivot_wider(names_from = category, values_from = all_of(value))
  ok <- !is.na(w$DT) & !is.na(w$CB)
  if (sum(ok) < 3) return(NA_real_)
  tryCatch(wilcox.test(w$DT[ok], w$CB[ok], paired = TRUE)$p.value, error = function(e) NA_real_)
}
gene_p <- prop_df %>% group_by(gene) %>%
  summarise(p = paired_p(cur_data(), "prop"), .groups = "drop") %>%
  mutate(p_lab = ifelse(is.na(p), "p = NA", sprintf("p = %.3g", p)))
write.csv(gene_p, file.path(outdir, "archetype_module_gene_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)

# per-sample mean score, per module and category
score_mean <- score_df %>% group_by(module, sample, category) %>%
  summarise(mean_score = mean(score), .groups = "drop")
mod_p <- score_mean %>% group_by(module) %>%
  summarise(p = paired_p(cur_data(), "mean_score"), .groups = "drop") %>%
  mutate(p_lab = ifelse(is.na(p), "p = NA", sprintf("p = %.3g", p)))
write.csv(mod_p, file.path(outdir, "archetype_module_score_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)
write.csv(score_mean, file.path(outdir, "archetype_module_score_sample_means.csv"), row.names = FALSE)

# ── Boxplots: per-gene positive proportion, one figure per module ────────────
for (m in names(mods)) {
  d <- prop_df %>% filter(gene %in% mods[[m]]) %>%
    mutate(gene = factor(gene, levels = intersect(mods[[m]], unique(gene))))
  if (nrow(d) == 0) next
  n_g <- nlevels(droplevels(d$gene)); n_col <- min(6, n_g); n_row <- ceiling(n_g / n_col)
  ann <- d %>% group_by(gene) %>% summarise(y = max(prop, na.rm = TRUE) * 1.08, .groups = "drop") %>%
    left_join(gene_p, by = "gene")
  p <- ggplot(d, aes(category, prop, fill = category)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +   # joins CB and DT of the same sample
    geom_point(size = 1.5) +
    geom_text(data = ann, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE, size = 2.8) +
    facet_wrap(~ gene, scales = "free_y", ncol = n_col) +
    scale_fill_manual(values = cat_cols) +
    scale_x_discrete(labels = c(CB = "CB\n(pre)", DT = "DT\n(post)")) +
    labs(title = wrap_to(paste0("Positive expression proportion, CB vs DT (Archetype ", m, ")"), max(n_col * 2, 6), 11),
         subtitle = wrap_to("Each point = one sample; lines join the CB and DT values of the same sample; p = paired Wilcoxon", max(n_col * 2, 6), 15),
         x = NULL, y = "Proportion of cells with count > 0") +
    theme_classic() + theme(legend.position = "none", plot.title = element_text(size = 11),
                            plot.subtitle = element_text(size = 8), strip.text = element_text(size = 9, face = "bold"))
  ggsave(file.path(png_dir, paste0("2_boxplot_DT_vs_CB_Archetype_", m, ".png")),
         p, width = max(n_col * 2, 6), height = n_row * 2.8 + 0.6, dpi = 200, limitsize = FALSE)
}

# ── Module-score boxplots ────────────────────────────────────────────────────
n_m <- length(unique(score_df$module)); n_col <- min(3, n_m); n_row <- ceiling(n_m / n_col)
p_sample <- ggplot(score_df, aes(sample, score, fill = category)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.7) +
  facet_wrap(~ module, scales = "free_y", ncol = n_col) +
  scale_fill_manual(values = cat_cols) +
  labs(title = "Archetype module scores - DT vs CB", x = NULL, y = "Module score") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        strip.text = element_text(size = 9, face = "bold"))
ggsave(file.path(png_dir, "3b_boxplot_archetype_module_scores.png"),
       p_sample, width = n_col * 4, height = n_row * 2.8, dpi = 200, limitsize = FALSE)

ann_m <- score_mean %>% group_by(module) %>%
  summarise(y = max(mean_score) * 1.08 + 0.001, .groups = "drop") %>% left_join(mod_p, by = "module")
p_pooled <- ggplot(score_mean, aes(category, mean_score, fill = category)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +
  geom_point(size = 1.5) +
  geom_text(data = ann_m, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE, size = 2.8) +
  facet_wrap(~ module, scales = "free_y", ncol = n_col) +
  scale_fill_manual(values = cat_cols) +
  labs(title = "Archetype module score, sample means - paired Wilcoxon", x = NULL,
       y = "Mean module score (per sample)") +
  theme_classic() + theme(legend.position = "none", strip.text = element_text(size = 9, face = "bold"))
ggsave(file.path(png_dir, "2_boxplot_DT_vs_CB_Archetype_module_scores.png"),
       p_pooled, width = n_col * 2.6, height = n_row * 2.8, dpi = 200, limitsize = FALSE)


# ── Heatmaps: pseudobulk row z-score, columns = sample_category, split CB | DT ─
plot_heatmap <- function(df, tag, item_order = NULL) {
  if (nrow(df) == 0) return(invisible(NULL))
  df <- df %>% mutate(sample_category = paste0(sample, "_", category))
  mat_df <- df %>% select(item, sample_category, value) %>%
    pivot_wider(names_from = sample_category, values_from = value)
  mat <- as.matrix(mat_df[, -1, drop = FALSE]); rownames(mat) <- mat_df$item
  if (!is.null(item_order)) mat <- mat[intersect(item_order, rownames(mat)), , drop = FALSE]
  mat <- mat[, sort(colnames(mat)), drop = FALSE]
  z <- t(scale(t(mat)))            # row z-score across the sample_category columns
  z[!is.finite(z)] <- 0            # constant rows / missing sample_category
  m <- min(3, max(abs(z))); if (m == 0) m <- 1
  col_fun <- colorRamp2(c(-m, 0, m), c("#2166ac", "white", "#b2182b"))
  ht <- Heatmap(z, name = "row z-score",
    col = col_fun,
    cluster_rows = nrow(z) > 1, cluster_columns = TRUE,
    column_split = factor(sub("^.*_", "", colnames(z)), levels = c("CB", "DT")),
    top_annotation = HeatmapAnnotation(Category = sub("^.*_", "", colnames(z)),
                                       col = list(Category = cat_cols)),
    column_title = paste0("Pseudobulk expression, row z-score (", tag, "); columns split CB | DT"),
    row_names_gp = grid::gpar(fontsize = 8), column_names_gp = grid::gpar(fontsize = 8))
  out_file <- file.path(png_dir, paste0("4_heatmap_pseudobulk_zscore_", tag, ".pdf"))
  pdf(out_file, width = max(8, ncol(z) * 0.5), height = max(6, nrow(z) * 0.18 + 2))
  draw(ht); dev.off()
  message("Saved heatmap: ", out_file)
}
# Aggregate per module with AUCell on raw counts (one row per module, 6 rows):
# per-cell AUC -> mean per sample x category (pseudobulk) -> row z-score (plot_heatmap).
module_auc <- bind_rows(auc_list)
write.csv(module_auc, file.path(outdir, "archetype_module_AUCell_pseudobulk.csv"), row.names = FALSE)

# ── Boxplot: AUCell score of each archetype module, CB vs DT ─────────────────
# AUCell AUC per cell (rank-based, raw counts) averaged per sample x category; one point per
# sample, lines join CB and DT of the same sample, paired Wilcoxon across samples.
auc_df <- module_auc %>% rename(module = item, mean_auc = value) %>%
  mutate(module = factor(module, levels = names(mods)))
auc_p <- bind_rows(lapply(levels(auc_df$module), function(m) {
  w  <- auc_df %>% filter(module == m) %>% select(sample, category, mean_auc) %>%
    pivot_wider(names_from = category, values_from = mean_auc)
  ok <- !is.na(w$DT) & !is.na(w$CB)
  p  <- if (sum(ok) >= 3) tryCatch(wilcox.test(w$DT[ok], w$CB[ok], paired = TRUE)$p.value,
                                   error = function(e) NA_real_) else NA_real_
  data.frame(module = m, n_pairs = sum(ok), mean_CB = mean(w$CB[ok]), mean_DT = mean(w$DT[ok]),
             n_DT_higher = sum(w$DT[ok] > w$CB[ok]), p_paired_wilcoxon = p)
})) %>% mutate(p_lab = sprintf("p = %.3g\nDT higher in %d/%d", p_paired_wilcoxon, n_DT_higher, n_pairs),
               module = factor(module, levels = names(mods)))
write.csv(auc_p, file.path(outdir, "archetype_module_AUCell_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)
ann_auc <- auc_df %>% group_by(module) %>% summarise(y = max(mean_auc), .groups = "drop") %>%
  left_join(auc_p, by = "module")
p_auc <- ggplot(auc_df, aes(category, mean_auc, fill = category)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +
  geom_point(size = 1.8) +
  geom_text(data = ann_auc, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE, size = 2.8, vjust = -0.2) +
  facet_wrap(~ module, scales = "free_y", ncol = n_col) +
  scale_fill_manual(values = cat_cols) +
  scale_x_discrete(labels = c(CB = "CB (pre)", DT = "DT (post)")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
  labs(title = "AUCell score of each archetype module, CB vs DT",
       subtitle = wrap_to("Each point = mean per-cell AUCell score of one sample (AUCell on raw counts); lines join CB and DT of the same sample; p = paired Wilcoxon, unadjusted", n_col * 2.8, 15),
       x = NULL, y = "Mean AUCell score per sample") +
  theme_classic() + theme(legend.position = "none", strip.text = element_text(size = 9, face = "bold"),
                          plot.title = element_text(size = 12), plot.subtitle = element_text(size = 8))
ggsave(file.path(png_dir, "5_boxplot_AUCell_score_DT_vs_CB_Archetype_modules.png"),
       p_auc, width = n_col * 2.8, height = n_row * 3.1 + 0.6, dpi = 200, limitsize = FALSE)
plot_heatmap(module_auc, "Archetype_modules_AUCell", names(mods))
plot_heatmap(score_mean %>% rename(item = module, value = mean_score),
             "Archetype_module_scores", names(mods))

message("\nDone. Results in: ", png_dir)

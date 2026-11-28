#!/usr/bin/env Rscript
# 6.4.2.merged_module_aggregate.R   (run-once, after 6.4.1.merged_module_analysis.R array 1-8)
# Merged-module counterpart of 6.4.DT_signature_analysis_aggregate.R +
# 6.4.DT_signature_DEseq2.R, combined into one file. Reads the per-sample
# outputs written by 6.4.1.merged_module_analysis.R (meta.Rds, sp_group.qs2,
# sp_pos.qs2, module_group_deg/enrich_*.Rds) and:
#   Part A mirrors 6.4.DT_signature_analysis_aggregate.R (cross-sample
#     boxplots, positivity, Module_group composition, per-cell Wilcoxon,
#     spatial grids, recurrent pathway enrichment).
#   Part B mirrors 6.4.DT_signature_DEseq2.R (pseudobulk DESeq2 on
#     Module_group vs "Neg", one contrast per non-Neg level).
#
# Part A also writes the top-3 recurrent pathways per module summary (formerly
# 6.4.top_pathways_summary.R): pathway_enrichment/top3_pathways_per_module_pos.csv + .png
#
#   Rscript 6.4.2.merged_module_aggregate.R

suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
  library(SeuratObject)
  library(qs2)
  library(patchwork)
  library(ggpubr)
  library(RColorBrewer)
  library(data.table)
  library(DESeq2, lib.loc = "~/R_Library/4.5")
  library(ggrepel)
  library(clusterProfiler)
  library(enrichplot)
  library(ComplexHeatmap)
  library(circlize)
})

# ── Config ──────────────────────────────────────────────────────────────────
samples <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
             "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")

base_dir <- "~/VisHD"
source(file.path(base_dir, "functions.R"))        # binarise_expression(), run_gsea_panel(), pathwayenrich_plot()

# module gene sets — the cleaned groupgene from 6.3.2.clean_groupgene.R (same set
# 6.4.1.merged_module_analysis.R scored per sample)
groupdeg_f <- file.path(base_dir, "6.3.archetype_module_Jaccard",
  "clean_groupgene", "groupgene_clean.Rds")
if (!file.exists(groupdeg_f))
  stop("Missing ", groupdeg_f, " — run 6.3.2.clean_groupgene.R first")
groupdeg <- readRDS(groupdeg_f)

module_names <- paste0("module_", names(groupdeg))
banksy_col   <- "BANKSY_0.2_snn_res.1"            # only BANKSY clustering in tumour_srt.qs2

# gene sets for Module_group DEG pathway enrichment (run_gsea_panel(), functions.R)
Hall <- readRDS(file.path(base_dir, "Hall.Rds"))
C6   <- readRDS(file.path(base_dir, "C6.Rds"))
C5   <- readRDS(file.path(base_dir, "C5.Rds"))
gene_sets <- list(Hallmark = Hall, C6 = C6, C5 = C5)

outdir <- file.path(base_dir, "6.4.merged_module_analysis")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

pos_pal <- c(neg = "grey85", pos = "indianred")

# Fixed Module_group levels/palette (Neg + every signature combination) so the
# colours are consistent across samples in the aggregate spatial grid. Palette
# is generated generically (not hardcoded per group name) since the merged
# groupdeg group count/names are not fixed.
group_combos  <- unlist(lapply(seq_along(module_names), function(k)
  combn(sub("^module_", "", module_names), k, FUN = function(x) paste(x, collapse = "/"))))
group_levels  <- c("Neg", group_combos)
single_combos <- group_combos[!grepl("/", group_combos)]        # one signature positive
multi_combos  <- group_combos[grepl("/", group_combos)]         # >= 2 signatures positive
group_pal     <- c(Neg = "lightgrey",
                    setNames(brewer.pal(max(3, length(single_combos)), "Set1")[seq_along(single_combos)],
                             single_combos),
                    setNames(colorRampPalette(brewer.pal(12, "Set3"))(length(multi_combos)),
                             multi_combos))[group_levels]

## ===============================================================================
## Part A — cross-sample aggregate (mirrors 6.4.DT_signature_analysis_aggregate.R)
## ===============================================================================

box_dir  <- file.path(outdir, "boxplots")
sts_dir  <- file.path(outdir, "stats")
spt_dir  <- file.path(outdir, "spatial")
path_dir <- file.path(outdir, "pathway_enrichment")
for (d in c(box_dir, sts_dir, spt_dir, path_dir))
  dir.create(d, showWarnings = FALSE, recursive = TRUE)

# ── Load per-sample outputs ────────────────────────────────────────────────────
meta_list <- list()
sp_pos    <- setNames(vector("list", length(module_names)), module_names)  # ImageDimPlots
sp_group  <- list()                                                        # Module_group maps
for (s in samples) {
  meta_f <- file.path(outdir, s, "meta.Rds")
  if (!file.exists(meta_f)) { message("Skipping ", s, " — no meta.Rds (not yet processed)"); next }
  meta_list[[s]] <- readRDS(meta_f)
  sp_group_f <- file.path(outdir, s, "sp_group.qs2")
  if (file.exists(sp_group_f)) sp_group[[s]] <- qs_read(sp_group_f)
  sp_pos_f <- file.path(outdir, s, "sp_pos.qs2")
  if (file.exists(sp_pos_f)) {
    sp_pos_s <- qs_read(sp_pos_f)
    for (m in names(sp_pos_s)) sp_pos[[m]][[s]] <- sp_pos_s[[m]]
  }
}
if (!length(meta_list)) stop("No per-sample outputs found — run 6.4.1.merged_module_analysis.R (array 1-8) first")

# ── Save per-cell binarisation results ────────────────────────────────────────
# idcol="slide" stamps each cell with its sample (per-sample objects lack one);
# fill=TRUE tolerates samples whose scorable signatures (hence columns) differ.
metas <- data.table::rbindlist(meta_list, idcol = "slide", fill = TRUE)
write.csv(metas, file.path(outdir, "metas.csv"), row.names = FALSE)
saveRDS(metas, file.path(outdir, "metas.Rds"))

# ── Long-format per-cell tables ───────────────────────────────────────────────
metas_df <- as.data.frame(metas)
# collapse category to broad CB vs DT (drop CB 0/CB 1 sub-levels) for all category comparisons
if ("category" %in% names(metas_df))
  metas_df$category <- ifelse(grepl("^CB", metas_df$category), "CB", metas_df$category)
present_modules <- intersect(module_names, names(metas_df))
present_pos     <- intersect(paste0(present_modules, "_pos"), names(metas_df))
present_modules <- sub("_pos$", "", present_pos)                  # keep score/pos paired
group_cols      <- intersect(c("category", "subclone", banksy_col, "Module_group"), names(metas_df))

score_long <- metas_df %>%
  select(slide, all_of(group_cols), all_of(present_modules)) %>%
  pivot_longer(all_of(present_modules), names_to = "module", values_to = "score")

pos_long <- metas_df %>%
  select(slide, all_of(group_cols), all_of(present_pos)) %>%
  pivot_longer(all_of(present_pos), names_to = "module", values_to = "pos") %>%
  mutate(module = sub("_pos$", "", module), pos = as.character(pos))

# Module score vs AR / FOLH1 correlation plots now live in
# 7.4.4.signature_AR_FOLH1_correlation.R (from the 7.4 integrated tumour object).

# ── Per-cell boxplots: module score by group, facet module (rows) × sample (cols)
# Each point is one cell; a per-panel Wilcoxon/Kruskal p-value is annotated.
make_cell_box <- function(group_col, drop_vals, title, file) {
  d <- score_long %>%
    filter(!is.na(.data[[group_col]]), !.data[[group_col]] %in% drop_vals, !is.na(score)) %>%
    mutate(grp = factor(.data[[group_col]]))
  if (nrow(d) == 0 || dplyr::n_distinct(d$grp) < 2) return(invisible())
  p <- ggplot(d, aes(grp, score, fill = grp)) +
    geom_boxplot(outlier.size = 0.1, outlier.alpha = 0.15, lwd = 0.3) +
    facet_grid(module ~ slide, scales = "free", space = "free_x") +
    stat_compare_means(label = "p.format", size = 2,
                       method = if (nlevels(d$grp) > 2) "kruskal.test" else "wilcox.test") +
    scale_fill_brewer(palette = "Set2", guide = "none") +
    labs(x = NULL, y = "module score", title = title) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
  ggsave(file, p, width = length(samples) * 2.2 + 1,
         height = length(present_modules) * 2.5 + 1, dpi = 200, limitsize = FALSE)
}
make_cell_box("category", character(0),
  "Per-cell module score by category", file.path(box_dir, "boxplot_category.png"))
make_cell_box("subclone", c("Normal", "Removed"),
  "Per-cell module score by subclone", file.path(box_dir, "boxplot_subclone.png"))
make_cell_box("Module_group", character(0),
  "Per-cell module score by Module_group", file.path(box_dir, "boxplot_module_group.png"))

# ── Positivity bar plots: proportion positive per group, facet module × sample ─
make_pos_bar <- function(group_col, drop_vals, palette, title, file) {
  d <- pos_long %>%
    filter(!is.na(.data[[group_col]]), !.data[[group_col]] %in% drop_vals, !is.na(pos)) %>%
    mutate(grp = factor(.data[[group_col]])) %>%
    group_by(slide, module, grp) %>%
    summarise(prop_pos = mean(pos == "pos"), n = dplyr::n(), .groups = "drop")
  if (nrow(d) > 0) {
    p <- ggplot(d, aes(grp, prop_pos, fill = grp)) +
      geom_col() +
      facet_grid(module ~ slide, scales = "free_x", space = "free_x") +
      scale_fill_brewer(palette = palette, guide = "none") +
      labs(x = NULL, y = "proportion positive", title = title) +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
    ggsave(file, p, width = length(samples) * 2.6 + 1,
           height = length(present_modules) * 2.2 + 1, dpi = 200, limitsize = FALSE)
  }
  d %>% mutate(grouping = group_col)
}
bar_cat <- make_pos_bar("category", character(0), "Set2",
  "Signature positivity by category", file.path(box_dir, "positivity_barplot_category.png"))
bar_sub <- make_pos_bar("subclone", c("Normal", "Removed"), "Set1",
  "Signature positivity by subclone", file.path(box_dir, "positivity_barplot_subclone.png"))
bar_bk  <- make_pos_bar(banksy_col, character(0), "Set3",
  "Signature positivity by BANKSY_0.2 cluster", file.path(box_dir, "positivity_barplot_banksy.png"))

write.csv(bind_rows(bar_cat, bar_sub, bar_bk),
          file.path(sts_dir, "positivity_proportions.csv"), row.names = FALSE)

# ── Positivity boxplot by category: one point per sample, Wilcoxon significance
make_pos_box <- function(d, title, file, paired = FALSE) {
  d <- d %>% mutate(grp = droplevels(factor(grp)))
  if (paired) {
    # paired test needs every group in each (slide, module); order rows so pairs align
    d <- d %>% group_by(module, slide) %>% filter(dplyr::n_distinct(grp) == nlevels(d$grp)) %>%
      ungroup() %>% arrange(module, grp, slide)
  }
  if (nrow(d) == 0 || dplyr::n_distinct(d$grp) < 2) return(invisible())
  comparisons <- combn(levels(d$grp), 2, simplify = FALSE)
  p <- ggplot(d, aes(grp, prop_pos)) +
    geom_boxplot(outlier.shape = NA, fill = "grey92") +
    {if (paired) geom_line(aes(group = slide), colour = "grey50", linewidth = 0.3)} +
    geom_point(size = 1.5, alpha = 0.8,
               position = if (paired) "identity" else position_jitter(width = 0.12, height = 0)) +
    facet_wrap(~ module, scales = "free_y") +
    stat_compare_means(comparisons = comparisons, method = "wilcox.test", paired = paired,
                       label = "p.signif", size = 2.5) +
    labs(x = "category", y = "proportion positive (per sample)", title = title) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file, p, width = length(present_modules) * 2.5 + 1, height = 4.5,
         dpi = 200, limitsize = FALSE)
}
make_pos_box(bar_cat, "Signature positivity by category (points = samples, paired Wilcoxon)",
  file.path(box_dir, "boxplot_positivity_by_category.png"), paired = TRUE)
make_pos_box(bar_sub, "Signature positivity by subclone (points = samples)",
  file.path(box_dir, "boxplot_positivity_by_subclone.png"))
make_pos_box(bar_bk, "Signature positivity by BANKSY_0.2 cluster (points = samples)",
  file.path(box_dir, "boxplot_positivity_by_banksy.png"))

# ── Module_group composition: proportion of each label per group, facet sample ─
make_group_comp <- function(group_col, drop_vals, title, file) {
  d <- metas_df %>%
    filter(!is.na(.data[[group_col]]), !.data[[group_col]] %in% drop_vals,
           !is.na(Module_group)) %>%
    mutate(grp = droplevels(factor(.data[[group_col]])),    # drop x levels absent after filtering
           Module_group = factor(Module_group, levels = group_levels)) %>%
    group_by(slide, grp, Module_group, .drop = T) %>%
    summarise(n = dplyr::n(), .groups = "drop_last") %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()
  if (nrow(d) == 0) return(invisible())
  p <- ggplot(d, aes(grp, prop, fill = Module_group)) +
    geom_col() +
    facet_grid(.~slide, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = group_pal, drop = TRUE) +
    labs(x = NULL, y = "proportion of cells", fill = "Module_group", title = title) +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6))
  ggsave(file, p, width = length(samples) * 2.6 + 1, height = 4.5, dpi = 200, limitsize = FALSE)
  d %>% mutate(grouping = group_col)
}
comp_cat <- make_group_comp("category", character(0),
  "Module_group composition by category", file.path(box_dir, "module_group_composition_category.png"))
comp_sub <- make_group_comp("subclone", c("Normal", "Removed"),
  "Module_group composition by subclone", file.path(box_dir, "module_group_composition_subclone.png"))
comp_bk  <- make_group_comp(banksy_col, character(0),
  "Module_group composition by BANKSY_0.2 cluster", file.path(box_dir, "module_group_composition_banksy.png"))
write.csv(bind_rows(comp_cat, comp_sub, comp_bk),
          file.path(sts_dir, "module_group_composition.csv"), row.names = FALSE)

# ── Per-cell Wilcoxon: pairwise module-score test per (sample, module, grouping)
cell_wilcox <- function(group_col, drop_vals) {
  d <- score_long %>%
    filter(!is.na(.data[[group_col]]), !.data[[group_col]] %in% drop_vals, !is.na(score))
  out <- list()
  for (s in unique(d$slide)) for (m in unique(d$module)) {
    sub  <- d %>% filter(slide == s, module == m)
    grps <- sort(unique(as.character(sub[[group_col]])))
    if (length(grps) < 2) next
    for (pr in combn(grps, 2, simplify = FALSE)) {
      a <- sub$score[sub[[group_col]] == pr[1]]
      b <- sub$score[sub[[group_col]] == pr[2]]
      if (length(a) < 3 || length(b) < 3) next
      p <- tryCatch(wilcox.test(a, b)$p.value, error = function(e) NA_real_)
      out[[length(out) + 1]] <- tibble(slide = s, module = m, group1 = pr[1], group2 = pr[2],
                                       n1 = length(a), n2 = length(b), p = p)
    }
  }
  res <- bind_rows(out)
  if (nrow(res)) res$p_adj <- p.adjust(res$p, method = "BH")
  res
}
write.csv(bind_rows(mutate(cell_wilcox("category", character(0)), grouping = "category"),
                    mutate(cell_wilcox("subclone", c("Normal", "Removed")), grouping = "subclone")),
          file.path(sts_dir, "wilcoxon_percell_modulescore.csv"), row.names = FALSE)

# ── Spatial grid: signatures (rows) × samples (columns), positive cells red ───
build_grid <- function(plotmat) {
  cells <- list()
  for (m in module_names) for (s in samples) {
    p <- plotmat[[m]][[s]]
    cells[[length(cells) + 1]] <- if (is.null(p)) patchwork::plot_spacer() else p
  }
  wrap_plots(cells, nrow = length(module_names), ncol = length(samples), byrow = TRUE)
}
if (any(lengths(sp_pos) > 0))
  ggsave(file.path(spt_dir, "positive_cells_imagedimplot_all.png"), build_grid(sp_pos),
         width = length(samples) * 4, height = length(module_names) * 4,
         dpi = 150, limitsize = FALSE)

# ── Spatial grid: Module_group label, one panel per sample ────────────────────
if (length(sp_group) > 0)
  ggsave(file.path(spt_dir, "module_group_imagedimplot_all.png"),
         wrap_plots(sp_group[samples[samples %in% names(sp_group)]], nrow = 2) &
           scale_fill_manual(values = group_pal, drop = FALSE),
         width = length(sp_group) * 3, height = 10, dpi = 150, limitsize = FALSE)

# ── Aggregate Module_group pathway enrichment across samples ──────────────────
# Recurrent = significant (p.adjust < 0.05) in >= min_recur samples for a given
# (Module_group, geneset, pathway); top_n most-recurrent pathways per Module_group
# are plotted as a bar chart.
enrich_files <- list.files(outdir, pattern = "^enrich_modulegroup\\.Rds$",
                           recursive = TRUE, full.names = TRUE)
if (length(enrich_files) > 0) {
  enrich_long <- bind_rows(lapply(enrich_files, function(f) {
    s  <- basename(dirname(dirname(f)))          # .../<sample>/module_group_deg/enrich_modulegroup.Rds
    el <- readRDS(f)
    bind_rows(lapply(names(el), function(gs) bind_rows(lapply(names(el[[gs]]), function(m) {
      res <- el[[gs]][[m]]
      if (is.null(res) || nrow(res@result) == 0) return(NULL)
      as.data.frame(res@result) %>% mutate(slide = s, geneset = gs, Module_group = m)
    }))))
  }))
  write.csv(enrich_long, file.path(path_dir, "all_pathway_enrichment_long.csv"), row.names = FALSE)

  min_recur <- 2   # a pathway must be significant in >=2 samples to count as "recurrent"
  top_n     <- 10
  recur <- enrich_long %>%
    filter(p.adjust < 0.05) %>%
    group_by(Module_group, geneset, ID) %>%
    summarise(n_recur = dplyr::n_distinct(slide), mean_NES = mean(NES), .groups = "drop") %>%
    filter(n_recur >= min_recur)
  write.csv(recur, file.path(path_dir, "recurrent_pathways.csv"), row.names = FALSE)

  for (m in unique(recur$Module_group)) {
    d <- recur %>% filter(Module_group == m) %>%
      arrange(desc(n_recur), desc(abs(mean_NES))) %>% slice_head(n = top_n) %>%
      mutate(ID = factor(ID, levels = rev(ID)))
    if (nrow(d) == 0) next
    p <- ggplot(d, aes(ID, n_recur, fill = geneset)) +
      geom_col() +
      coord_flip() +
      labs(x = NULL, y = sprintf("# samples significant (of %d)", length(samples)),
           fill = "gene set", title = sprintf("Top recurrent enriched pathways — %s", m)) +
      theme_bw(base_size = 9)
    ggsave(file.path(path_dir, sprintf("top_pathways_%s.png", gsub("/", "-", m))), p,
           width = 8, height = max(3, nrow(d) * 0.35 + 1), dpi = 150, limitsize = FALSE)
  }
}

# ── Aggregate per-signature (pos vs neg) pathway enrichment across samples ────
# Recurrent = significant (p.adjust < 0.05) in >= min_recur samples for a given
# (signature, geneset, pathway); top_n most-recurrent pathways per signature
# are plotted as a bar chart.
enrich_pos_files <- list.files(outdir, pattern = "^enrich_.*_pos\\.Rds$",
                               recursive = TRUE, full.names = TRUE)
if (length(enrich_pos_files) > 0) {
  enrich_pos_long <- bind_rows(lapply(enrich_pos_files, function(f) {
    s   <- basename(dirname(dirname(f)))          # .../<sample>/module_group_deg/enrich_<sig>_pos.Rds
    lab <- sub("^enrich_(.*)_pos\\.Rds$", "\\1", basename(f))
    el  <- readRDS(f)
    bind_rows(lapply(names(el), function(gs) bind_rows(lapply(names(el[[gs]]), function(m) {
      res <- el[[gs]][[m]]
      if (is.null(res) || nrow(res@result) == 0) return(NULL)
      as.data.frame(res@result) %>% mutate(slide = s, geneset = gs, signature = lab)
    }))))
  }))
  write.csv(enrich_pos_long, file.path(path_dir, "all_pathway_enrichment_signature_pos_long.csv"),
            row.names = FALSE)

  min_recur_pos <- 1   # a pathway must be significant in >=1 sample to count as "recurrent"
  top_n_pos     <- 15
  recur_pos <- enrich_pos_long %>%
    filter(p.adjust < 0.05) %>%
    filter(NES > 0) %>%
    group_by(signature, geneset, ID) %>%
    summarise(n_recur = dplyr::n_distinct(slide), mean_NES = mean(NES), .groups = "drop") %>%
    filter(n_recur >= min_recur_pos)
  write.csv(recur_pos, file.path(path_dir, "recurrent_pathways_signature_pos.csv"), row.names = FALSE)

  for (lab in unique(recur_pos$signature)) {
    d <- recur_pos %>% filter(signature == lab) %>%
      arrange(desc(n_recur), desc(abs(mean_NES))) %>% slice_head(n = top_n_pos) %>%
      mutate(ID = str_wrap(gsub("_", " ", ID), width = 20),
             ID = factor(ID, levels = rev(ID)))
    if (nrow(d) == 0) next
    p <- ggplot(d, aes(ID, mean_NES, fill = geneset)) +
      geom_col() +
      geom_text(aes(label = n_recur), hjust = -0.2, size = 3) +
      coord_flip() +
      labs(x = NULL, y = "Average NES score",
           fill = "gene set", title = sprintf("Top recurrent enriched pathways — %s+ (pos vs neg)", lab)) +
      theme_bw(base_size = 9)
    ggsave(file.path(path_dir, sprintf("top_pathways_%s_pos.png", gsub("/", "-", lab))), p,
           width = 8, height = max(3, nrow(d) * 0.35 + 1), dpi = 150, limitsize = FALSE)
  }

  # Top-3 most recurrent pathways per signature, combined into one faceted figure
  # (merged in from the former 6.4.top_pathways_summary.R)
  top_n_summary <- 3
  top3 <- recur_pos %>%
    group_by(signature) %>%
    arrange(desc(n_recur), desc(mean_NES), .by_group = TRUE) %>%
    slice_head(n = top_n_summary) %>%
    ungroup()
  write_csv(top3, file.path(path_dir, "top3_pathways_per_module_pos.csv"))

  d_top <- top3 %>%
    group_by(signature) %>%
    arrange(desc(n_recur), desc(mean_NES), .by_group = TRUE) %>%
    mutate(ID_wrap = str_wrap(gsub("_", " ", ID), width = 25),
           plot_id = paste(signature, ID_wrap, sep = "||")) %>%
    ungroup() %>%
    mutate(plot_id = factor(plot_id, levels = rev(plot_id)))
  n_sig_top <- dplyr::n_distinct(d_top$signature)
  p_top <- ggplot(d_top, aes(plot_id, mean_NES, fill = geneset)) +
    geom_col() +
    geom_text(aes(label = n_recur), hjust = -0.2, size = 8) +
    coord_flip() +
    facet_wrap(~ signature, scales = "free_y", nrow = 1) +
    scale_x_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
    labs(x = NULL, y = "Average NES score", fill = "gene set",
         title = sprintf("Top %d recurrent enriched pathways\nper module (pos vs neg)", top_n_summary)) +
    theme_bw(base_size = 24) +
    theme(strip.text = element_text(face = "bold"))
  ggsave(file.path(path_dir, "top_pathways_top3_per_module_pos.png"), p_top,
         width = n_sig_top * 6, height = 5.5, dpi = 150, limitsize = FALSE)
}

message("\nDone. 6.4.2.merged_module_aggregate Part A written to ", outdir)

## ===============================================================================
## Part B — pseudobulk DESeq2 on Module_group vs "Neg" (mirrors 6.4.DT_signature_DEseq2.R)
## ===============================================================================

deseq_outdir <- file.path(outdir, "DESeq2")
png_dir      <- file.path(deseq_outdir, "png")
dir.create(png_dir, showWarnings = FALSE, recursive = TRUE)

min_cells       <- 10   # minimum cells to keep a pseudobulk sample
min_samples_grp <- 2    # a Module_group level needs pseudobulks in >=2 samples to be tested

# Gene sets for per-contrast GSEA (same collections as 5.3.1.integrate_DESeq2_deg.R)
archetype_module <- readRDS(file.path(base_dir, "public_signature/clean_module.Rds"))
meta_programs <- readxl::read_excel(
  file.path(base_dir, "public_signature/meta_programs_2025-01-29.xlsx"),
  sheet = "Malignant", col_names = TRUE
) |>
  purrr::map(~ as.character(na.omit(.x)))

list_to_term2gene <- function(lst) {
  data.frame(
    term = rep(names(lst), lengths(lst)),
    gene = unlist(lst, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}
Archetype <- list_to_term2gene(archetype_module)
MetaProgM <- list_to_term2gene(meta_programs)
gene_sets_deseq <- list(Hallmark = Hall, C6 = C6, C5 = C5,
                        Archetype = Archetype, MetaProgMalignant = MetaProgM)

# ── 1. Load the integrated tumour object from 7.4 + join per-cell Module_group ──
# 7.4.1.tumour_integration_pearson.R already merged all tumour_srt.qs2 (cell names
# <slide>_<barcode>, JoinLayers done), so no per-sample loading/merging is needed.
integrated_f <- file.path(base_dir, "7.4.tumour_integration_pearson", "integrated_pearson_srt.qs2")
if (!file.exists(integrated_f))
  stop("Missing ", integrated_f, " — run 7.4.1.tumour_integration_pearson.R first")
srt_merged <- qs_read(integrated_f)
DefaultAssay(srt_merged) <- "Spatial"
srt_merged$sample_id <- as.character(srt_merged$slide)

# Module_group per cell from the per-sample 6.4.merged_module_analysis meta.Rds (read in Part A)
mg_vec <- unlist(lapply(names(meta_list), function(s) {
  x <- meta_list[[s]]
  setNames(as.character(x$Module_group), paste0(s, "_", rownames(x)))
}))
srt_merged$Module_group <- unname(mg_vec[colnames(srt_merged)])
cat("Integrated object:", ncol(srt_merged), "cells,", nrow(srt_merged), "genes;",
    sum(!is.na(srt_merged$Module_group)), "cells with a Module_group\n")

# ── 3. Pseudobulk aggregation (sample x Module_group) ─────────────────────────
meta        <- srt_merged@meta.data %>% filter(!is.na(Module_group))
valid_cells <- rownames(meta)

counts_raw <- GetAssayData(srt_merged, assay = "Spatial", layer = "counts")[, valid_cells]

group_ids     <- setNames(paste0(meta$sample_id, "__", meta$Module_group), valid_cells)
unique_groups <- unique(group_ids)
cat(length(unique_groups), "pseudobulk groups before filtering\n")

# Sum counts per group (sparse-friendly)
pb_counts <- vapply(unique_groups, function(g) {
  cells_g <- names(group_ids)[group_ids == g]
  Matrix::rowSums(counts_raw[, cells_g, drop = FALSE])
}, numeric(nrow(counts_raw)))

pb_meta <- data.frame(
  group        = unique_groups,
  sample_id    = sub("__.*", "", unique_groups),
  Module_group = sub(".*__", "", unique_groups),
  n_cells      = as.integer(table(group_ids)[unique_groups]),
  row.names    = unique_groups,
  stringsAsFactors = FALSE
)
pb_meta   <- pb_meta %>% filter(n_cells >= min_cells)
pb_counts <- pb_counts[, rownames(pb_meta), drop = FALSE]
cat(nrow(pb_meta), "pseudobulks retained (>=", min_cells, "cells)\n")

# Keep only Module_group levels seen in >= min_samples_grp distinct samples —
# a level present in only one sample would alias with that sample's blocking
# term and make the ~sample_id + Module_group design matrix rank-deficient.
grp_n_samples <- pb_meta %>%
  dplyr::distinct(sample_id, Module_group) %>%
  dplyr::count(Module_group, name = "n_samples")
keep_groups <- grp_n_samples %>% dplyr::filter(n_samples >= min_samples_grp) %>% dplyr::pull(Module_group)
if (!"Neg" %in% keep_groups) stop("'Neg' Module_group not present in enough samples — cannot run contrasts.")

pb_meta   <- pb_meta %>% filter(Module_group %in% keep_groups)
pb_counts <- pb_counts[, rownames(pb_meta), drop = FALSE]
cat(length(keep_groups), "Module_group levels retained:", paste(keep_groups, collapse = ", "), "\n")

if (nrow(pb_meta) < 4) stop("Too few pseudobulk samples for DESeq2 — check cell numbers.")

# Filter lowly expressed genes: ≥10 counts in ≥(n_pseudobulk / 5) samples
keep_genes <- rowSums(pb_counts >= 10) >= max(2, floor(nrow(pb_meta) / 5))
pb_counts  <- pb_counts[keep_genes, ]
cat(sum(keep_genes), "genes retained after count filtering\n")

# ── 4. DESeq2 (single fit; contrasts pulled per Module_group level below) ─────
pb_meta$Module_group <- factor(pb_meta$Module_group, levels = c("Neg", setdiff(keep_groups, "Neg")))
pb_meta$sample_id    <- factor(pb_meta$sample_id)

dds <- DESeqDataSetFromMatrix(
  countData = as.matrix(pb_counts),
  colData   = pb_meta,
  design    = ~sample_id + Module_group
)
dds <- DESeq(dds, parallel = FALSE)
cat("DESeq2 done\n")

saveRDS(dds, file.path(deseq_outdir, "deseq2_dds.Rds"))
write.csv(pb_meta, file.path(deseq_outdir, "pseudobulk_meta.csv"), row.names = FALSE)

# PCA of pseudobulk samples
vsd      <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup = c("Module_group", "sample_id"), returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"))
p_pca <- ggplot(pca_data, aes(PC1, PC2, colour = Module_group, shape = sample_id)) +
  geom_point(size = 3) +
  labs(title = "PCA — pseudobulk samples (VST)",
       x = paste0("PC1: ", pct_var[1], "% variance"),
       y = paste0("PC2: ", pct_var[2], "% variance"),
       colour = "Module_group", shape = "Sample") +
  theme_classic()
ggsave(file.path(png_dir, "0_PCA_pseudobulk.png"), p_pca, width = 9, height = 6, dpi = 200)

# ── 5. Module_group vs Neg contrasts ──────────────────────────────────────────
contrast_levels <- setdiff(levels(pb_meta$Module_group), "Neg")
summary_list <- list()

for (lvl in contrast_levels) {
  lvl_safe <- gsub("[^A-Za-z0-9]+", "_", lvl)
  cat("\nContrast:", lvl, "vs Neg\n")

  res    <- results(dds, contrast = c("Module_group", lvl, "Neg"), alpha = 0.05)
  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    arrange(padj)

  saveRDS(res_df, file.path(deseq_outdir, sprintf("deseq2_res_%s_vs_Neg.Rds", lvl_safe)))
  write.csv(res_df, file.path(deseq_outdir, sprintf("deseq2_res_%s_vs_Neg.csv", lvl_safe)),
            row.names = FALSE)

  n_sig <- sum(!is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.5)
  cat("  significant DEGs (padj<0.05, |lfc|>0.5):", n_sig, "\n")
  summary_list[[lvl]] <- data.frame(Module_group = lvl, n_sig_DEGs = n_sig)

  # Volcano plot
  p_vol <- res_df %>%
    filter(!is.na(pvalue)) %>%
    mutate(
      sig       = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1.25,
      direction = case_when(
        sig & log2FoldChange > 0 ~ "Up",
        sig & log2FoldChange < 0 ~ "Down",
        TRUE ~ "NS"
      ),
      label = ifelse(sig, gene, NA_character_)
    ) %>%
    ggplot(aes(log2FoldChange, -log10(pvalue + 1e-300), colour = direction, label = label)) +
    geom_point(size = 0.8, alpha = 0.7) +
    geom_text_repel(size = 2.5, max.overlaps = 25, na.rm = TRUE) +
    scale_colour_manual(values = c(NS = "grey70", Up = "firebrick", Down = "royalblue")) +
    geom_vline(xintercept = c(-1.25, 1.25), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    labs(title = sprintf("%s vs Neg — pseudobulk DESeq2", lvl),
         subtitle = paste0(n_sig, " DEGs  |  positive = ", lvl),
         x = "log2 Fold Change", y = "-log10(p-value)") +
    theme_classic() + theme(legend.position = "none")
  ggsave(file.path(png_dir, sprintf("volcano_%s_vs_Neg.png", lvl_safe)),
         p_vol, width = 7, height = 5, dpi = 200)

  # Heatmap of top DEGs (VST z-scores), restricted to this contrast's Neg + lvl samples
  sig_genes <- res_df %>% filter(!is.na(padj), padj < 0.05) %>% mutate(score = abs(log2FoldChange) / padj)
  top_up    <- sig_genes %>% filter(log2FoldChange > 0) %>% slice_max(score, n = 30)
  top_down  <- sig_genes %>% filter(log2FoldChange < 0) %>% slice_max(score, n = 30)
  top_genes <- bind_rows(top_up, top_down) %>% pull(gene)

  if (length(top_genes) >= 5) {
    hm_samples <- rownames(pb_meta)[pb_meta$Module_group %in% c("Neg", lvl)]
    mat_hm <- assay(vsd)[top_genes, hm_samples, drop = FALSE]
    mat_hm <- t(scale(t(mat_hm)))
    mat_hm[mat_hm >  3] <-  3
    mat_hm[mat_hm < -3] <- -3

    col_fun   <- colorRamp2(c(-3, 0, 3), c("#2166AC", "white", "#B2182B"))
    grp_col   <- setNames(c("grey70", "firebrick"), c("Neg", lvl))
    samp_lvls <- levels(pb_meta$sample_id)
    samp_col  <- setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(samp_lvls)), samp_lvls)

    ha <- HeatmapAnnotation(
      Module_group = pb_meta[hm_samples, "Module_group"],
      Sample       = pb_meta[hm_samples, "sample_id"],
      col          = list(Module_group = grp_col, Sample = samp_col),
      annotation_name_side = "left"
    )

    png(file.path(png_dir, sprintf("heatmap_%s_vs_Neg.png", lvl_safe)),
        width = 1600, height = 2000, res = 200)
    draw(Heatmap(
      mat_hm,
      name              = "z-score",
      col               = col_fun,
      top_annotation    = ha,
      show_row_names    = TRUE,
      show_column_names = TRUE,
      row_names_gp      = gpar(fontsize = 7),
      column_names_gp   = gpar(fontsize = 7),
      column_title      = sprintf("Top %d DEGs — %s vs Neg", length(top_genes), lvl),
      clustering_method_columns = "ward.D2",
      column_split      = droplevels(pb_meta[hm_samples, "Module_group"])
    ))
    dev.off()
    cat("  heatmap saved\n")
  }

  # GSEA enrichment on this contrast's significant genes
  sig_df <- res_df %>% filter(!is.na(padj), padj < 0.05) %>% arrange(desc(log2FoldChange))
  if (nrow(sig_df) > 0) {
    gene_list   <- setNames(sig_df$log2FoldChange, sig_df$gene)
    enrich_list <- lapply(gene_sets_deseq, function(gs) {
      tryCatch(
        clusterProfiler::GSEA(gene_list, TERM2GENE = gs, verbose = FALSE),
        error   = function(e) NULL,
        warning = function(w) NULL
      )
    })
    saveRDS(enrich_list, file.path(deseq_outdir, sprintf("enrich_%s_vs_Neg.Rds", lvl_safe)))

    pathwayenrich_dotplot(enrich_list, file.path(png_dir, sprintf("GSEA_%s_vs_Neg_dotplot.pdf", lvl_safe)))
    cat("  GSEA done\n")
  } else {
    cat("  no significant DEGs — skipping GSEA\n")
  }
}

summary_df <- bind_rows(summary_list) %>% arrange(desc(n_sig_DEGs))
write.csv(summary_df, file.path(deseq_outdir, "DEG_summary.csv"), row.names = FALSE)
print(summary_df)

## ===============================================================================
## Part C — pseudobulk DESeq2 per signature, binarised pos vs neg cells
## ===============================================================================
# One contrast per signature (module_*_pos from 6.4.1.merged_module_analysis.R):
# pseudobulk counts per (sample, pos/neg), design ~sample_id + status, DESeq2, then
# GSEA on the significant genes. Results go in DESeq2_signature_pos/<signature>/.

sigpos_outdir <- file.path(outdir, "DESeq2_signature_pos")
dir.create(sigpos_outdir, showWarnings = FALSE, recursive = TRUE)

cnt_all <- GetAssayData(srt_merged, assay = "Spatial", layer = "counts")
sid_all <- setNames(as.character(srt_merged$sample_id), colnames(srt_merged))

run_signature_pos_deseq <- function(m) {
  lab      <- sub("^module_", "", m)
  lab_safe <- gsub("[^A-Za-z0-9]+", "_", lab)
  col      <- paste0(m, "_pos")
  sig_dir  <- file.path(sigpos_outdir, lab_safe)
  sig_png  <- file.path(sig_dir, "png")
  dir.create(sig_png, showWarnings = FALSE, recursive = TRUE)
  cat("\nSignature:", lab, "(pos vs neg)\n")

  # per-cell pos/neg call, keyed like the merged object's cell names (<sample>_<barcode>)
  pos_vec <- unlist(lapply(names(meta_list), function(s) {
    x <- meta_list[[s]]
    if (!col %in% names(x)) return(NULL)
    setNames(as.character(x[[col]]), paste0(s, "_", rownames(x)))
  }))
  cells   <- intersect(names(pos_vec)[!is.na(pos_vec)], colnames(cnt_all))
  if (length(cells) == 0) { cat("  no cells with", col, "— skipping\n"); return(invisible(NULL)) }

  grp <- factor(paste0(sid_all[cells], "__", pos_vec[cells]))
  G   <- Matrix::sparse.model.matrix(~ 0 + grp)
  colnames(G) <- sub("^grp", "", colnames(G))
  pb_counts <- as.matrix(cnt_all[, cells, drop = FALSE] %*% G)

  pb_m <- data.frame(
    group     = colnames(pb_counts),
    sample_id = sub("__.*", "", colnames(pb_counts)),
    status    = factor(sub(".*__", "", colnames(pb_counts)), levels = c("neg", "pos")),
    n_cells   = as.integer(Matrix::colSums(G)),
    row.names = colnames(pb_counts),
    stringsAsFactors = FALSE
  ) %>% filter(n_cells >= min_cells)

  # paired design needs a neg AND a pos pseudobulk in each retained sample
  has_both <- names(which(rowSums(table(pb_m$sample_id, pb_m$status) > 0) == 2))
  pb_m     <- pb_m %>% filter(sample_id %in% has_both)
  if (length(has_both) < min_samples_grp) {
    cat("  only", length(has_both), "sample(s) with both pos and neg pseudobulks — skipping\n")
    return(invisible(NULL))
  }
  pb_m$sample_id <- factor(pb_m$sample_id)
  pb_counts <- pb_counts[, rownames(pb_m), drop = FALSE]
  cat("  ", nrow(pb_m), "pseudobulks from", length(has_both), "samples\n")

  keep_g    <- rowSums(pb_counts >= 10) >= max(2, floor(nrow(pb_m) / 5))
  pb_counts <- pb_counts[keep_g, ]

  dds <- DESeqDataSetFromMatrix(countData = pb_counts, colData = pb_m,
                                design = ~sample_id + status)
  dds <- DESeq(dds, parallel = FALSE)
  saveRDS(dds, file.path(sig_dir, "deseq2_dds.Rds"))
  write.csv(pb_m, file.path(sig_dir, "pseudobulk_meta.csv"), row.names = FALSE)

  res_df <- as.data.frame(results(dds, contrast = c("status", "pos", "neg"), alpha = 0.05)) %>%
    tibble::rownames_to_column("gene") %>%
    arrange(padj)
  saveRDS(res_df, file.path(sig_dir, "deseq2_res_pos_vs_neg.Rds"))
  write.csv(res_df, file.path(sig_dir, "deseq2_res_pos_vs_neg.csv"), row.names = FALSE)

  n_sig <- sum(!is.na(res_df$padj) & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 0.5)
  cat("  significant DEGs (padj<0.05, |lfc|>0.5):", n_sig, "\n")

  p_vol <- res_df %>%
    filter(!is.na(pvalue)) %>%
    mutate(
      sig       = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1.25,
      direction = case_when(sig & log2FoldChange > 0 ~ "Up",
                            sig & log2FoldChange < 0 ~ "Down",
                            TRUE ~ "NS"),
      label     = ifelse(sig, gene, NA_character_)
    ) %>%
    ggplot(aes(log2FoldChange, -log10(pvalue + 1e-300), colour = direction, label = label)) +
    geom_point(size = 0.8, alpha = 0.7) +
    geom_text_repel(size = 2.5, max.overlaps = 25, na.rm = TRUE) +
    scale_colour_manual(values = c(NS = "grey70", Up = "firebrick", Down = "royalblue")) +
    geom_vline(xintercept = c(-1.25, 1.25), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    labs(title = sprintf("%s+ vs %s- — pseudobulk DESeq2", lab, lab),
         subtitle = paste0(n_sig, " DEGs  |  positive = ", lab, "+"),
         x = "log2 Fold Change", y = "-log10(p-value)") +
    theme_classic() + theme(legend.position = "none")
  ggsave(file.path(sig_png, "volcano_pos_vs_neg.png"), p_vol, width = 7, height = 5, dpi = 200)

  # GSEA for this DESeq2 result now lives in 6.4.3.signature_pos_GSEA.R (full Wald-stat ranking)
  invisible(data.frame(signature = lab, n_pseudobulks = nrow(pb_m),
                       n_samples = length(has_both), n_sig_DEGs = n_sig))
}

sigpos_summary <- lapply(present_modules, function(m)
  tryCatch(run_signature_pos_deseq(m),
           error = function(e) { message("  ", m, " failed: ", conditionMessage(e)); NULL }))
sigpos_summary <- bind_rows(sigpos_summary)
if (nrow(sigpos_summary) > 0) {
  write.csv(sigpos_summary, file.path(sigpos_outdir, "DEG_summary.csv"), row.names = FALSE)
  print(sigpos_summary)
}

cat("\nDone. 6.4.2.merged_module_aggregate complete. Outputs in", outdir, "\n")

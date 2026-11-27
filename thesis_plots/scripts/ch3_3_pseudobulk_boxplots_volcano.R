#!/usr/bin/env Rscript
# ch3_3_pseudobulk_boxplots_volcano.R  — thesis Chapter 3, section 3
# -----------------------------------------------------------------------------
# Purpose: redraw the pseudobulk z-score boxplots (Pre vs Post, paired per sample)
#   and the AR-gene volcano plot of the paired DESeq2 Post-vs-Pre result.
#
# Reproduces:
#   5.4.5.pseudobulk_signature_zscore.R
#     png/5_boxplot_pseudobulk_zscore_AR_NE_genes_DT_vs_CB.png
#     png/5_boxplot_pseudobulk_zscore_gene_panels_DT_vs_CB.png
#     png/pseudobulk_zscore_per_gene/5_boxplot_pseudobulk_zscore_per_gene_AR_FOLH1.png
#     png/pseudobulk_zscore_per_gene/5_boxplot_pseudobulk_zscore_per_gene_AR_genes.png
#   5.4.3.redraw_heatmaps.R
#     png/6_volcano_paired_sample_DT_vs_CB_AR_genes.png
#
# Inputs:
#   ~/VisHD/5.4.expression_proportion/pseudobulk_zscore_signature_scores.csv
#   ~/VisHD/5.4.expression_proportion/pseudobulk_zscore_signature_wilcoxon_DT_vs_CB.csv
#   ~/VisHD/5.4.expression_proportion/pseudobulk_zscore_per_gene_values.csv
#   ~/VisHD/5.4.expression_proportion/pseudobulk_zscore_per_gene_wilcoxon_DT_vs_CB.csv
#   ~/VisHD/5.3.DESeq2_results/paired_sample/deseq2_res_DT_vs_CB.Rds
#
# Outputs (~/VisHD/thesis_plots/chapter 3/3/; sizes width x height cm):
#   boxplot_pseudobulk_zscore_AR_NE_signatures_pre_post.pdf            4 x 3  (+ source_data/<same>.csv, <same>_stats.csv)
#   boxplot_pseudobulk_zscore_epithelial_subtype_signatures_pre_post.pdf 8 x 3 (Club/Hillock/Basal/Luminal; + csv + _stats.csv)
#   boxplot_pseudobulk_zscore_AR_FOLH1_per_gene_pre_post.pdf           4 x 3  (+ source_data csv + _stats.csv)
#   volcano_paired_deseq2_post_vs_pre_AR_genes.pdf                     4 x 3  (+ source_data csv)
# Supplementary (~/VisHD/thesis_plots/chapter 3/supplementary/, no size in the guide):
#   boxplot_pseudobulk_zscore_AR_genes_per_gene_pre_post.pdf           13 x 8 (+ source_data csv + _stats.csv)
#   Cohort-faceted versions of the three section-3 boxplots (cohort A = P07/P09/P10,
#   1 cycle; B = P11/P15/P16/P17/P20, 2 cycles; paired Wilcoxon re-run within each cohort):
#   boxplot_pseudobulk_zscore_AR_NE_signatures_pre_post_by_cohort.pdf          11 x 5 (+ csv + _stats.csv)
#   boxplot_pseudobulk_zscore_epithelial_subtype_signatures_pre_post_by_cohort.pdf 10 x 7 (+ csv + _stats.csv)
#   boxplot_pseudobulk_zscore_AR_FOLH1_per_gene_pre_post_by_cohort.pdf         11 x 5 (+ csv + _stats.csv)
#   boxplot_pseudobulk_zscore_AR_genes_per_gene_pre_post_by_cohort.pdf         13 x 14 (+ csv + _stats.csv)
#
# Run (light, tables only):
#   cd ~/VisHD && sbatch --mem=20G --time=0:30:00 thesis_plots/run_thesis.slurm scripts/ch3_3_pseudobulk_boxplots_volcano.R
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(ggrepel)
})
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")

SECTION <- "3"
out_dir <- chapter_dir(SECTION)
in_dir  <- path.expand("~/VisHD/5.4.expression_proportion")

# Gene-panel signatures, in the order of 5.4.5 `panels`
panel_names <- c("AR_FOLH1", "AR_genes", "NE_genes", "DEGs_up_in_DT", "DEGs_up_in_CB", "Epithelial",
                 "Epithelial_Club", "Epithelial_Hillock", "Epithelial_Basal", "Epithelial_Luminal",
                 "Senescence_core", "Proliferation", "SASP", "DDR", "Luminal_identity",
                 "Plasticity_NE", "Plasticity_EMT")
ar_genes <- c("AR", "FOLH1", "KLK3", "NKX3-1", "TMPRSS2", "KLK4", "STEAP2", "STEAP1")
nice <- function(x) prepost(gsub("_", " ", x))

scores   <- read.csv(file.path(in_dir, "pseudobulk_zscore_signature_scores.csv"))
sig_st   <- read.csv(file.path(in_dir, "pseudobulk_zscore_signature_wilcoxon_DT_vs_CB.csv"))
gene_val <- read.csv(file.path(in_dir, "pseudobulk_zscore_per_gene_values.csv"))
gene_st  <- read.csv(file.path(in_dir, "pseudobulk_zscore_per_gene_wilcoxon_DT_vs_CB.csv"))

# ── Paired boxplot: box = category, points coloured by slide, lines join samples ─
# compact = TRUE for the small guide sizes (4 x 3 / 8 x 3 cm): one-line p label,
# slide legend under the plot in 2 rows.
paired_box <- function(d, ann, ncol_f, ylab, compact = FALSE, facet = ~ panel) {
  if (compact) {
    ann$p_lab <- sprintf("p = %.2g", ann$p_paired_wilcoxon)
    ylab <- sub(" of ", "\nof ", ylab)                     # fits the 3 cm height
  }
  ggplot(d, aes(category, value)) +
    geom_boxplot(aes(fill = category), alpha = 0.6, outlier.shape = NA,
                 linewidth = 0.25, width = 0.6) +
    geom_line(aes(group = sample), colour = "grey50", linewidth = 0.2) +
    geom_point(aes(colour = sample), size = 0.8) +
    geom_text(data = ann, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE,
              size = 5 / .pt, vjust = -0.2, lineheight = 0.9) +
    facet_wrap(facet, scales = "free_y", ncol = ncol_f) +
    scale_fill_manual(values = pal_category, guide = "none") +
    scale_colour_manual(values = pal_slide, name = "Slide") +
    scale_y_continuous(expand = expansion(mult = c(0.05, if (compact) 0.2 else 0.35))) +
    labs(x = NULL, y = ylab) +
    theme_thesis() +
    theme(legend.key.size = unit(0.2, "cm")) +
    (if (compact) list(guides(colour = guide_legend(nrow = 2, override.aes = list(size = 0.8))),
                       theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                             legend.box.spacing = unit(1, "mm"), legend.title = element_blank(),
                             legend.key.size = unit(0.15, "cm"), panel.spacing = unit(1, "mm")))
     else NULL)
}

# ── Signature-level figures ──────────────────────────────────────────────────
plot_signatures <- function(sigs, name, ncol_f, w, h, sec = SECTION, compact = FALSE,
                            lab = nice) {
  d <- scores %>% filter(signature %in% sigs) %>%
    transmute(panel = factor(lab(signature), levels = lab(sigs)), signature, sample,
              category = factor(prepost(category), levels = c("Pre", "Post")),
              n_genes, n_cells, value = mean_z)
  st <- sig_st %>% filter(signature %in% sigs) %>%
    mutate(panel = factor(lab(signature), levels = lab(sigs)))
  ann <- d %>% group_by(panel) %>% summarise(y = max(value), .groups = "drop") %>%
    left_join(st, by = "panel") %>%
    mutate(p_lab = sprintf("p = %.3g\nPost higher in %d/%d", p_paired_wilcoxon, n_DT_higher, n_pairs))
  p <- paired_box(d, ann, ncol_f, "Mean z-score of log2 CPM", compact)
  save_thesis(p, file.path(chapter_dir(sec), paste0(name, ".pdf")), w, h)
  save_source(d %>% select(-panel) %>% rename(mean_z = value), sec, name)
  save_source(st %>% select(-panel) %>%
                rename(mean_Pre = mean_CB, mean_Post = mean_DT, n_Post_higher = n_DT_higher) %>%
                mutate(signature = prepost(signature)),
              sec, paste0(name, "_stats"))
  invisible(d)
}

# ── Cohort-faceted version (supplementary): same paired Wilcoxon as 5.4.5
# (wilcox.test(Post, Pre, paired = TRUE), needs >= 3 pairs), run within each cohort.
# Note: with n = 3 pairs (cohort A) the smallest attainable exact p is 0.25.
plot_by_cohort <- function(d, name, ylab, ncol_f, w, h) {
  d <- d %>% mutate(cohort = factor(paste("Cohort", COHORT[as.character(sample)]),
                                    levels = c("Cohort A", "Cohort B")))
  st <- d %>% select(panel, cohort, sample, category, value) %>%
    pivot_wider(names_from = category, values_from = value) %>%
    filter(!is.na(Pre), !is.na(Post)) %>%
    group_by(panel, cohort) %>%
    summarise(n_pairs = n(), mean_Pre = mean(Pre), mean_Post = mean(Post),
              n_Post_higher = sum(Post > Pre),
              p_paired_wilcoxon = if (n() >= 3) wilcox.test(Post, Pre, paired = TRUE)$p.value
                                  else NA_real_, .groups = "drop")
  ann <- d %>% group_by(panel, cohort) %>% summarise(y = max(value), .groups = "drop") %>%
    left_join(st, by = c("panel", "cohort")) %>%
    mutate(p_lab = sprintf("p = %.2g\nPost higher in %d/%d", p_paired_wilcoxon, n_Post_higher, n_pairs))
  p <- paired_box(d, ann, ncol_f, ylab, facet = ~ panel + cohort)
  save_thesis(p, file.path(chapter_dir("supplementary"), paste0(name, ".pdf")), w, h)
  save_source(d %>% select(-panel), "supplementary", name)
  save_source(st %>% mutate(panel = as.character(panel)), "supplementary", paste0(name, "_stats"))
}
# guide sizes are height x width (cm); save_thesis takes width, height
d_arne <- plot_signatures(c("AR_genes", "NE_genes"),
                "boxplot_pseudobulk_zscore_AR_NE_signatures_pre_post", 2, 4, 3, compact = TRUE)
# guide: only the 4 epithelial sub-programme panels (Club, Hillock, Basal, Luminal)
d_epi <- plot_signatures(c("Epithelial_Club", "Epithelial_Hillock", "Epithelial_Basal", "Epithelial_Luminal"),
                "boxplot_pseudobulk_zscore_epithelial_subtype_signatures_pre_post", 4, 8, 3,
                compact = TRUE, lab = function(x) sub("^Epithelial_", "", x))   # strips: Club, Hillock, ...

# ── Per-gene figures ─────────────────────────────────────────────────────────
plot_per_gene <- function(sig, genes, name, ncol_f, w, h, sec = SECTION, compact = FALSE) {
  genes <- intersect(genes, gene_val$gene)
  d <- gene_val %>% filter(gene %in% genes) %>%
    transmute(panel = factor(gene, levels = genes), gene, sample,
              category = factor(prepost(category), levels = c("Pre", "Post")),
              n_cells, value = z)
  st <- gene_st %>% filter(signature == sig, gene %in% genes) %>%
    mutate(panel = factor(gene, levels = genes))
  ann <- d %>% group_by(panel) %>% summarise(y = max(value), .groups = "drop") %>%
    left_join(st, by = "panel") %>% mutate(p_lab = sprintf("p = %.2g", p_paired_wilcoxon))
  p <- paired_box(d, ann, ncol_f, "Z-score of log2 CPM", compact)
  save_thesis(p, file.path(chapter_dir(sec), paste0(name, ".pdf")), w, h)
  save_source(d %>% select(-panel) %>% rename(z = value), sec, name)
  save_source(st %>% select(-panel) %>%
                rename(mean_Pre = mean_CB, mean_Post = mean_DT, n_Post_higher = n_DT_higher),
              sec, paste0(name, "_stats"))
  invisible(d)
}
d_arfolh1 <- plot_per_gene("AR_FOLH1", c("AR", "FOLH1"),
              "boxplot_pseudobulk_zscore_AR_FOLH1_per_gene_pre_post", 2, 4, 3, compact = TRUE)
# no size in the guide -> supplementary
d_argenes <- plot_per_gene("AR_genes", ar_genes,
              "boxplot_pseudobulk_zscore_AR_genes_per_gene_pre_post", 4, 13, 8, sec = "supplementary")

# ── Cohort-faceted supplementary boxplots ────────────────────────────────────
plot_by_cohort(d_arne, "boxplot_pseudobulk_zscore_AR_NE_signatures_pre_post_by_cohort",
               "Mean z-score of log2 CPM", 4, 11, 5)
plot_by_cohort(d_epi, "boxplot_pseudobulk_zscore_epithelial_subtype_signatures_pre_post_by_cohort",
               "Mean z-score of log2 CPM", 4, 10, 7)
plot_by_cohort(d_arfolh1, "boxplot_pseudobulk_zscore_AR_FOLH1_per_gene_pre_post_by_cohort",
               "Z-score of log2 CPM", 4, 11, 5)
plot_by_cohort(d_argenes, "boxplot_pseudobulk_zscore_AR_genes_per_gene_pre_post_by_cohort",
               "Z-score of log2 CPM", 4, 13, 14)

# ── Volcano: paired DESeq2 Post vs Pre, AR genes highlighted ─────────────────
# guide rule (volcano_thesis): padj < 0.05 & |log2FC| > 1 coloured, sides labelled Pre / Post.
# Labels: AR genes only (outlined) — the guide's top-20-per-side is illegible at 4 x 3 cm
# and this plot's purpose is the AR genes (as the original 6_volcano_..._AR_genes).
res <- readRDS(path.expand("~/VisHD/5.3.DESeq2_results/paired_sample/deseq2_res_DT_vs_CB.Rds"))
v <- volcano_thesis(as.data.frame(res), n_label = 0, highlight = ar_genes)
vname <- "volcano_paired_deseq2_post_vs_pre_AR_genes"
save_thesis(v$plot, file.path(out_dir, paste0(vname, ".pdf")), 4, 3)
save_source(v$data, SECTION, vname)
message("Done.")

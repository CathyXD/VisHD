#!/usr/bin/env Rscript
# 5.4.3.redraw_heatmaps.R   (run-once)
# Redraws, from the cached tables of 5.4.tumour_expression_proportion.R and WITHOUT
# rerunning its per-gene spatial plots / per-sample loops:
#   1. pseudobulk heatmaps (row z-score, columns split CB | DT)
#   2. per-gene positive-proportion boxplots with CB-DT lines joining each sample
#   4. volcano plots from 5.3.DESeq2_results/paired_sample, one per gene set, set genes labelled
# plot_signature_heatmap(), make_prop_plots(), plot_signature_paired_boxplot() and the gene
# lists are taken from 5.4 itself (parsed, not copied) so the two cannot drift apart.
#
# Reads (5.4.expression_proportion/): spanorm_expression_per_cell.Rds,
#   signature_scores_per_cell.Rds, expression_proportion.Rds, wilcoxon_DT_vs_CB.csv,
#   each sample's tumour/metabolism_KEGG_score.csv,
#   5.3.DESeq2_results/paired_sample/deseq2_res_DT_vs_CB.Rds, public_signature/clean_module.Rds
#
#   Rscript 5.4.3.redraw_heatmaps.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggrepel)
})

# ── Pull definitions from 5.4 (top-level assignments only) ───────────────────
src   <- path.expand("~/VisHD/5.4.tumour_expression_proportion.R")
exprs <- parse(src)
want  <- c("samples", "base_dir", "outdir", "png_dir", "deg_path", "top_degs",
           "ar_genes", "ne_genes", "epithelial_genes", "epi_genes", "epi_subtype",
           "signature_panels", "key_genes", "plot_signature_heatmap",
           "epithelial_genes", "deg_up_DT", "deg_up_CB", "make_prop_plots", "plot_panel",
           "wrap_to", "plot_signature_paired_boxplot")
for (e in exprs) {
  is_assign <- is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])
  if (is_assign && as.character(e[[2]]) %in% want) eval(e)
  # the if-block that fills top_degs from the 5.3 DESeq2 result
  if (is.call(e) && identical(e[[1]], as.name("if")) && any(grepl("top_degs", deparse(e)))) eval(e)
}
stopifnot(exists("plot_signature_heatmap"), exists("ar_genes"), exists("signature_panels"))
cat("Loaded definitions from 5.4; DEGs:", length(top_degs), "\n")

# ── Cached tables ────────────────────────────────────────────────────────────
spanorm_df   <- readRDS(file.path(outdir, "spanorm_expression_per_cell.Rds"))
sig_score_df <- readRDS(file.path(outdir, "signature_scores_per_cell.Rds"))

gene_pseudobulk <- spanorm_df %>%
  filter(!is.na(category)) %>%
  group_by(gene, sample, category) %>%
  summarise(value = mean(expression), .groups = "drop") %>%
  rename(item = gene) %>%
  mutate(sample_category = paste0(sample, "_", category))

sig_pseudobulk <- sig_score_df %>% filter(!is.na(category)) %>%
  group_by(item = signature, sample, category) %>%
  summarise(value = mean(score), .groups = "drop") %>%
  mutate(sample_category = paste0(sample, "_", category))

# Metabolism: per-sample KEGG AUCell score, averaged within category. The cell ->
# category map comes from the cached per-cell table (every cell appears there).
cell_cat <- spanorm_df %>% filter(!is.na(category)) %>% distinct(sample, cell, category)
met_list <- list()
for (s in samples) {
  met_csv <- file.path(base_dir, s, "tumour", "metabolism_KEGG_score.csv")
  if (!file.exists(met_csv)) { message("Skipping metabolism for ", s); next }
  met_mat <- as.matrix(read.csv(met_csv, row.names = 1, check.names = FALSE))
  cc <- cell_cat %>% filter(sample == s)
  for (cat_v in c("DT", "CB")) {
    cells <- intersect(colnames(met_mat), cc$cell[cc$category == cat_v])
    if (length(cells) == 0) next
    met_list[[length(met_list) + 1]] <- data.frame(
      sample = s, category = cat_v, item = rownames(met_mat),
      value = rowMeans(met_mat[, cells, drop = FALSE]),
      sample_category = paste0(s, "_", cat_v), stringsAsFactors = FALSE)
  }
}
met_pseudobulk <- bind_rows(met_list)

# ── Same calls as the end of 5.4 ─────────────────────────────────────────────
plot_signature_heatmap(filter(gene_pseudobulk, item %in% key_genes), "AR_FOLH1", key_genes)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% ar_genes),  "AR_genes", ar_genes)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% ne_genes),  "NE_genes", ne_genes)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% top_degs),  "DEGs")
plot_signature_heatmap(filter(gene_pseudobulk, item %in% epi_genes), "Epithelial", epi_genes, row_split_vec = epi_subtype)
plot_signature_heatmap(met_pseudobulk, "Metabolism")
plot_signature_heatmap(sig_pseudobulk, "Signature_scores", names(signature_panels))

# ── 2. per-gene positive-proportion boxplots (paired lines) ──────────────────
prop_df   <- readRDS(file.path(outdir, "expression_proportion.Rds"))
wilcox_df <- read.csv(file.path(outdir, "wilcoxon_DT_vs_CB.csv"), stringsAsFactors = FALSE)
make_prop_plots(filter(prop_df,  gene %in% key_genes), wilcox_df, "AR_FOLH1", plots = "box")
make_prop_plots(filter(prop_df, !gene %in% key_genes), wilcox_df, "DEGs",     plots = "box")
plot_panel(ar_genes,  "AR_genes")
plot_panel(ne_genes,  "NE_genes")
plot_panel(epi_genes, "Epithelial")


# ── 3b. per-sample signature scores, CB vs DT (paired) ────────────────────────
plot_signature_paired_boxplot(sig_score_df)

# ── 4. volcano plots per gene set (5.3 paired_sample DESeq2, DT vs CB) ────────
# y = -log10(p-value), significance = padj < 0.05 & |log2FC| > 1.25 (as the 5.3 volcanos and 5.4 DEG panel);
# positive log2FC = higher in DT. Grey = all other genes; coloured and labelled = genes of the set.
plot_volcano_geneset <- function(res, genes, tag, lfc_cut = 1.25, padj_cut = 0.05, max_label = 60) {
  genes <- unique(genes)
  d <- res %>% filter(!is.na(pvalue)) %>%
    mutate(in_set = gene %in% genes, y = -log10(pvalue),
           direction = case_when(
             !is.na(padj) & padj < padj_cut & log2FoldChange >  lfc_cut ~ "Up in DT (post)",
             !is.na(padj) & padj < padj_cut & log2FoldChange < -lfc_cut ~ "Up in CB (pre)",
             TRUE ~ "Not significant"))
  n_set <- sum(d$in_set)
  if (n_set == 0) { message("No genes of ", tag, " in DESeq2 result - skipping volcano"); return(invisible(NULL)) }
  lab <- d %>% filter(in_set) %>% arrange(pvalue) %>% slice_head(n = max_label)
  note <- if (n_set > max_label) paste0("; top ", max_label, " by p-value labelled") else ""
  p <- ggplot(d, aes(log2FoldChange, y)) +
    geom_point(data = filter(d, !in_set), colour = "grey85", size = 0.5) +
    geom_point(data = filter(d, in_set), aes(colour = direction), size = 2) +
    geom_text_repel(data = lab, aes(label = gene, colour = direction), size = 3,
                    max.overlaps = Inf, box.padding = 0.4, segment.size = 0.2, show.legend = FALSE) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = c("Up in DT (post)" = "firebrick", "Up in CB (pre)" = "royalblue",
                                   "Not significant" = "grey40"), name = NULL) +
    labs(title = paste0("DESeq2 DT vs CB (paired by sample): ", tag, " genes"),
         subtitle = sprintf("%d of %d %s genes in the DESeq2 result%s | dashed: |log2FC| = %.2f and p = 0.05 | positive log2FC = higher in DT",
                            n_set, length(genes), tag, note, lfc_cut),
         x = "log2 fold change (DT / CB)", y = "-log10(p-value)") +
    theme_classic() + theme(plot.subtitle = element_text(size = 7), legend.position = "bottom")
  ggsave(file.path(png_dir, paste0("6_volcano_paired_sample_DT_vs_CB_", tag, ".png")),
         p, width = 7.5, height = 6, dpi = 200)
}
res_paired <- readRDS(deg_path)
arch_mods <- readRDS(file.path(base_dir, "public_signature", "clean_module.Rds"))
if (length(arch_mods) == 6) names(arch_mods) <- c("AR", "Inflammation", "NE1", "NE2", "Cycling", "Glycolysis")
volcano_sets <- c(list(AR_FOLH1 = key_genes, AR_genes = ar_genes, NE_genes = ne_genes,
                       Epithelial = epi_genes, DEGs = top_degs),
                  setNames(arch_mods, paste0("Archetype_", names(arch_mods))))
for (n in names(volcano_sets)) plot_volcano_geneset(res_paired, volcano_sets[[n]], n)

message("\nDone. Heatmaps, boxplots and volcano plots redrawn in: ", png_dir)

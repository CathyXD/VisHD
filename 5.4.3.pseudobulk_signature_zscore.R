#!/usr/bin/env Rscript
# 5.4.3.pseudobulk_signature_zscore.R   (run-once)
# Signature comparison CB vs DT on pseudobulk samples (sample x category):
#   1. sum raw Spatial counts of the tumour cells per sample x category (min_cells per pseudobulk)
#   2. log2(CPM + 1), CPM from the total counts of the pseudobulk
#   3. z-score each gene across all pseudobulks (CB and DT columns together)
#   4. signature score = mean gene z-score over the signature's genes
# One point per sample, lines join CB and DT of the same sample, paired Wilcoxon across samples.
# Same scoring as PN_paper/pseudobulk_signature.R, applied to the 5.4 gene sets and the
# archetype modules. Gene sets are parsed from 5.4.1.tumour_expression_proportion.R.
#
# Writes (5.4.expression_proportion/): pseudobulk_zscore_signature_scores.csv,
#   pseudobulk_zscore_signature_wilcoxon_DT_vs_CB.csv, pseudobulk_counts_sample_category.rds,
#   png/5_boxplot_pseudobulk_zscore_gene_panels_DT_vs_CB.png,
#   png/5_boxplot_pseudobulk_zscore_archetype_modules_DT_vs_CB.png,
#   png/5_boxplot_pseudobulk_zscore_senescence_panels_DT_vs_CB.png
#   pseudobulk_zscore_per_gene_values.csv, pseudobulk_zscore_per_gene_wilcoxon_DT_vs_CB.csv,
#   png/pseudobulk_zscore_per_gene/5_boxplot_pseudobulk_zscore_per_gene_<signature>.png
#     (one figure per signature, one panel per gene; signatures with more than max_genes genes
#      show the max_genes genes with the smallest paired p-values)
#
#   Rscript 5.4.3.pseudobulk_signature_zscore.R

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

min_cells <- 50   # drop pseudobulks built from fewer cells
max_genes <- 40   # genes shown per per-gene figure

# ── Definitions from 5.4 (top-level assignments only) ────────────────────────
src   <- path.expand("~/VisHD/5.4.1.tumour_expression_proportion.R")
exprs <- parse(src)
want  <- c("samples", "base_dir", "outdir", "png_dir", "deg_path", "top_degs", "deg_up_DT", "deg_up_CB",
           "ar_genes", "ne_genes", "epithelial_genes", "epi_genes", "senescence_genes", "key_genes", "wrap_to")
for (e in exprs) {
  is_assign <- is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])
  if (is_assign && as.character(e[[2]]) %in% want) eval(e)
  if (is.call(e) && identical(e[[1]], as.name("if")) && any(grepl("top_degs", deparse(e)))) eval(e)
}
stopifnot(exists("ne_genes"), exists("deg_up_DT"), exists("wrap_to"))

panels <- c(list(AR_FOLH1 = key_genes, AR_genes = ar_genes, NE_genes = ne_genes,
                 DEGs_up_in_DT = deg_up_DT, DEGs_up_in_CB = deg_up_CB, Epithelial = epi_genes),
            setNames(epithelial_genes, paste0("Epithelial_", names(epithelial_genes))),
            senescence_genes)
mods <- readRDS(file.path(base_dir, "public_signature", "clean_module.Rds"))
if (length(mods) == 6) names(mods) <- c("AR", "Inflammation", "NE1", "NE2", "Cycling", "Glycolysis")
mods <- setNames(mods, paste0("Archetype_", names(mods)))
sigs <- lapply(c(panels, mods), unique)

# ── Pseudobulk counts per sample x category ──────────────────────────────────
pb <- list(); ncell <- list()
for (s in samples) {
  f <- file.path(base_dir, s, "tumour", "tumour_srt.qs2")
  if (!file.exists(f)) { message("Skipping ", s, " - missing tumour_srt.qs2"); next }
  message("Loading ", s)
  obj <- qs_read(f)
  cat_bin <- ifelse(obj$category == "DT", "DT", ifelse(grepl("^CB", obj$category), "CB", NA_character_))
  counts  <- GetAssayData(obj, assay = "Spatial", layer = "counts")
  for (cat_v in c("CB", "DT")) {
    idx <- which(!is.na(cat_bin) & cat_bin == cat_v)
    if (length(idx) < min_cells) { message("  ", s, " ", cat_v, ": ", length(idx), " cells < ", min_cells, ", dropped"); next }
    key <- paste(s, cat_v, sep = "|")
    pb[[key]]    <- Matrix::rowSums(counts[, idx, drop = FALSE])
    ncell[[key]] <- length(idx)
  }
  rm(obj, counts); gc()
}
pb_mat <- do.call(cbind, pb)
saveRDS(list(counts = pb_mat, n_cells = unlist(ncell)), file.path(outdir, "pseudobulk_counts_sample_category.rds"))

# ── log2 CPM, gene-wise z-score across pseudobulks ───────────────────────────
lcpm <- log2(t(t(pb_mat) / colSums(pb_mat)) * 1e6 + 1)
z    <- t(scale(t(lcpm[rowSums(lcpm) > 0, , drop = FALSE])))
z    <- z[rowSums(is.finite(z)) == ncol(z), , drop = FALSE]    # drop constant genes

meta <- tibble(id = colnames(pb_mat), n_cells = unlist(ncell)[colnames(pb_mat)]) %>%
  separate(id, c("sample", "category"), sep = "\\|", remove = FALSE)

scores <- bind_rows(lapply(names(sigs), function(sg) {
  g <- intersect(sigs[[sg]], rownames(z))
  if (length(g) < 2) return(NULL)
  meta %>% mutate(signature = sg, n_genes = length(g), mean_z = colMeans(z[g, id, drop = FALSE]))
}))
write.csv(scores %>% select(sample, category, signature, n_genes, n_cells, mean_z),
          file.path(outdir, "pseudobulk_zscore_signature_scores.csv"), row.names = FALSE)

# ── Paired Wilcoxon per signature ────────────────────────────────────────────
stats <- bind_rows(lapply(unique(scores$signature), function(sg) {
  w  <- scores %>% filter(signature == sg) %>% select(sample, category, mean_z) %>%
    pivot_wider(names_from = category, values_from = mean_z)
  ok <- !is.na(w$DT) & !is.na(w$CB)
  p  <- if (sum(ok) >= 3) tryCatch(wilcox.test(w$DT[ok], w$CB[ok], paired = TRUE)$p.value,
                                   error = function(e) NA_real_) else NA_real_
  data.frame(signature = sg, n_genes_used = scores$n_genes[scores$signature == sg][1],
             n_genes_in_set = length(sigs[[sg]]), n_pairs = sum(ok),
             mean_CB = mean(w$CB[ok]), mean_DT = mean(w$DT[ok]),
             n_DT_higher = sum(w$DT[ok] > w$CB[ok]), p_paired_wilcoxon = p)
}))
write.csv(stats, file.path(outdir, "pseudobulk_zscore_signature_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)
print(stats)

# ── Boxplots (paired lines) ──────────────────────────────────────────────────
plot_group <- function(sig_names, title, file, ncol_f, width, height) {
  d <- scores %>% filter(signature %in% sig_names)
  if (nrow(d) == 0) return(invisible(NULL))
  st <- stats %>% filter(signature %in% sig_names)
  lab_levels <- sig_names[sig_names %in% d$signature]
  nice <- function(x) factor(gsub("_", " ", x), levels = gsub("_", " ", lab_levels))
  d  <- d %>% mutate(signature = nice(signature))
  ann <- d %>% group_by(signature) %>% summarise(y = max(mean_z), .groups = "drop") %>%
    left_join(st %>% mutate(signature = nice(signature),
                            p_lab = sprintf("p = %.3g\nDT higher in %d/%d", p_paired_wilcoxon, n_DT_higher, n_pairs)),
              by = "signature")
  p <- ggplot(d, aes(category, mean_z, fill = category)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +
    geom_point(size = 1.8) +
    geom_text(data = ann, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE, size = 2.8, vjust = -0.2) +
    facet_wrap(~ signature, scales = "free_y", ncol = ncol_f) +
    scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
    scale_x_discrete(labels = c(CB = "CB (pre)", DT = "DT (post)")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(title = title,
         subtitle = wrap_to("Pseudobulk per sample x category: raw counts summed, log2 CPM, each gene z-scored across all pseudobulks, signature = mean z of its genes. Each point = one sample; lines join CB and DT of the same sample; p = paired Wilcoxon, unadjusted", width, 15),
         x = NULL, y = "Mean z-score of log2 CPM") +
    theme_classic() + theme(legend.position = "none", strip.text = element_text(size = 9, face = "bold"),
                            plot.title = element_text(size = 12), plot.subtitle = element_text(size = 8))
  ggsave(file.path(png_dir, file), p, width = width, height = height, dpi = 200)
}
plot_group(names(panels), "Gene-panel signatures, CB vs DT (pseudobulk mean z-score)",
           "5_boxplot_pseudobulk_zscore_gene_panels_DT_vs_CB.png", 5, 14, 6.6)
plot_group(c("AR_genes", "NE_genes"), "AR and NE gene panels, CB vs DT (pseudobulk mean z-score)",
           "5_boxplot_pseudobulk_zscore_AR_NE_genes_DT_vs_CB.png", 2, 6, 4.8)
plot_group(paste0("Epithelial_", c("Club", "Hillock", "Basal", "Luminal")),
           "Epithelial subtype panels, CB vs DT (pseudobulk mean z-score)",
           "5_boxplot_pseudobulk_zscore_epithelial_subtypes_DT_vs_CB.png", 4, 11, 4.8)
plot_group(names(senescence_genes), "Senescence, proliferation, SASP, DDR, luminal and plasticity panels, CB vs DT (pseudobulk mean z-score)",
           "5_boxplot_pseudobulk_zscore_senescence_panels_DT_vs_CB.png", 4, 11, 6.6)
plot_group(names(mods), "Archetype-module signatures, CB vs DT (pseudobulk mean z-score)",
           "5_boxplot_pseudobulk_zscore_archetype_modules_DT_vs_CB.png", 3, 8.5, 6.6)
# ── Per-gene z-scores: one figure per signature, one panel per gene ───────────
all_genes <- unique(unlist(lapply(sigs, intersect, rownames(z))))
gene_long <- as_tibble(z[all_genes, , drop = FALSE], rownames = "gene") %>%
  pivot_longer(-gene, names_to = "id", values_to = "z") %>%
  left_join(meta %>% select(id, sample, category, n_cells), by = "id")
write.csv(gene_long %>% select(gene, sample, category, n_cells, z),
          file.path(outdir, "pseudobulk_zscore_per_gene_values.csv"), row.names = FALSE)
gene_stats <- bind_rows(lapply(split(gene_long, gene_long$gene), function(d) {
  w  <- d %>% select(sample, category, z) %>% pivot_wider(names_from = category, values_from = z)
  ok <- !is.na(w$DT) & !is.na(w$CB)
  p  <- if (sum(ok) >= 3) tryCatch(wilcox.test(w$DT[ok], w$CB[ok], paired = TRUE)$p.value,
                                   error = function(e) NA_real_) else NA_real_
  data.frame(gene = d$gene[1], n_pairs = sum(ok), mean_CB = mean(w$CB[ok]), mean_DT = mean(w$DT[ok]),
             n_DT_higher = sum(w$DT[ok] > w$CB[ok]), p_paired_wilcoxon = p)
}))
sig_gene_stats <- bind_rows(lapply(names(sigs), function(sg)
  gene_stats %>% filter(gene %in% sigs[[sg]]) %>% mutate(signature = sg, .before = 1)))
write.csv(sig_gene_stats, file.path(outdir, "pseudobulk_zscore_per_gene_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)

gene_dir <- file.path(png_dir, "pseudobulk_zscore_per_gene")
dir.create(gene_dir, showWarnings = FALSE, recursive = TRUE)
plot_genes <- function(sg) {
  genes <- intersect(sigs[[sg]], rownames(z))
  if (length(genes) < 1) return(invisible(NULL))
  n_all  <- length(genes)
  st     <- gene_stats %>% filter(gene %in% genes)
  capped <- n_all > max_genes
  if (capped) genes <- (st %>% arrange(p_paired_wilcoxon, desc(abs(mean_DT - mean_CB))) %>% slice_head(n = max_genes))$gene
  n <- length(genes)
  d <- gene_long %>% filter(gene %in% genes) %>% mutate(gene = factor(gene, levels = genes))
  ann <- d %>% group_by(gene) %>% summarise(y = max(z), .groups = "drop") %>%
    left_join(st %>% mutate(gene = factor(gene, levels = genes),
                            p_lab = sprintf("p = %.2g", p_paired_wilcoxon)), by = "gene")
  ncol_f <- if (n <= 4) n else if (n <= 10) 5 else if (n <= 20) 6 else 8
  width  <- max(6.5, ncol_f * 1.9 + 0.8); height <- ceiling(n / ncol_f) * 2.5 + 1.4
  cap_txt <- if (capped) paste0("Top ", max_genes, " of ", n_all, " genes by paired p-value. ") else ""
  pl <- ggplot(d, aes(category, z, fill = category)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +
    geom_point(size = 1.3) +
    geom_text(data = ann, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE, size = 2.6, vjust = -0.3) +
    facet_wrap(~ gene, scales = "free_y", ncol = ncol_f) +
    scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
    scale_x_discrete(labels = c(CB = "CB", DT = "DT")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(title = wrap_to(paste0("Per-gene z-score of log2 CPM in the ", gsub("_", " ", sg), " signature, CB vs DT"), width, 9),
         subtitle = wrap_to(paste0(cap_txt, "Pseudobulk per sample x category, each gene z-scored across all pseudobulks. Each point = one sample; lines join CB and DT of the same sample; p = paired Wilcoxon per gene, unadjusted"), width, 14),
         x = NULL, y = "z-score of log2 CPM") +
    theme_classic() + theme(legend.position = "none", strip.text = element_text(size = 8, face = "bold"),
                            plot.title = element_text(size = 11), plot.subtitle = element_text(size = 8))
  ggsave(file.path(gene_dir, paste0("5_boxplot_pseudobulk_zscore_per_gene_", sg, ".png")),
         pl, width = width, height = height, dpi = 200, limitsize = FALSE)
}
for (sg in names(sigs)) plot_genes(sg)

message("\nDone. Results in: ", outdir)

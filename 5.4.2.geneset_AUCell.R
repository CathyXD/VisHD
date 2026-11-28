#!/usr/bin/env Rscript
# 5.4.2.geneset_AUCell.R   (run-once)
# AUCell score of each 5.4 gene set (AR+FOLH1, AR genes, NE genes, DEGs up in DT / up in CB,
# Epithelial and its four sub-programs) in tumour cells, CB vs DT. AUCell is rank-based on the
# raw counts of every cell, so the per-sample objects have to be reloaded (the cached 5.4
# tables only hold the 176 tested genes). Per-cell AUC is averaged per sample x category; one
# point per sample, lines join CB and DT of the same sample, paired Wilcoxon across samples.
# Replaces the earlier SpaNorm average-expression boxplots.
# Gene sets are parsed from 5.4.1.tumour_expression_proportion.R so the two cannot drift apart.
#
# Writes (5.4.expression_proportion/): AUCell_geneset_per_sample.csv,
#   AUCell_geneset_wilcoxon_DT_vs_CB.csv, png/5_boxplot_AUCell_score_DT_vs_CB_<set>.png
#
#   Rscript 5.4.2.geneset_AUCell.R

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(AUCell, lib.loc = "~/R_Library/4.5")
})

# ── Definitions from 5.4 (top-level assignments only) ────────────────────────
src   <- path.expand("~/VisHD/5.4.1.tumour_expression_proportion.R")
exprs <- parse(src)
want  <- c("samples", "base_dir", "outdir", "png_dir", "deg_path", "top_degs", "deg_up_DT", "deg_up_CB",
           "ar_genes", "ne_genes", "epithelial_genes", "epi_genes", "key_genes", "wrap_to")
for (e in exprs) {
  is_assign <- is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]])
  if (is_assign && as.character(e[[2]]) %in% want) eval(e)
  if (is.call(e) && identical(e[[1]], as.name("if")) && any(grepl("top_degs", deparse(e)))) eval(e)
}
stopifnot(exists("ne_genes"), exists("deg_up_DT"), exists("wrap_to"))

sets <- c(list(AR_FOLH1 = key_genes, AR_genes = ar_genes, NE_genes = ne_genes,
               DEGs_up_in_DT = deg_up_DT, DEGs_up_in_CB = deg_up_CB, Epithelial = epi_genes),
          setNames(epithelial_genes, paste0("Epithelial_", names(epithelial_genes))))
sets <- lapply(sets, unique)
cat("Gene sets:", paste(names(sets), lengths(sets), sep = "=", collapse = ", "), "\n")

# ── Per-sample AUCell (raw counts), averaged within category ─────────────────
auc_list <- list()
for (s in samples) {
  f <- file.path(base_dir, s, "tumour", "tumour_srt.qs2")
  if (!file.exists(f)) { message("Skipping ", s, " - missing tumour_srt.qs2"); next }
  message("Loading ", s)
  obj <- qs_read(f)
  cat_bin <- ifelse(obj$category == "DT", "DT", ifelse(grepl("^CB", obj$category), "CB", NA_character_))
  counts  <- GetAssayData(obj, assay = "Spatial", layer = "counts")
  sets_s  <- lapply(sets, intersect, rownames(counts))
  sets_s  <- sets_s[lengths(sets_s) >= 2]        # AUCell needs >= 2 genes present
  rankings <- AUCell_buildRankings(counts, plotStats = FALSE, verbose = FALSE)
  auc_mat  <- getAUC(AUCell_calcAUC(sets_s, rankings, verbose = FALSE))   # sets x cells
  for (cat_v in c("DT", "CB")) {
    cells <- colnames(obj)[!is.na(cat_bin) & cat_bin == cat_v]
    if (length(cells) == 0) next
    auc_list[[length(auc_list) + 1]] <- data.frame(
      sample = s, category = cat_v, gene_set = rownames(auc_mat), n_cells = length(cells),
      mean_auc = rowMeans(auc_mat[, cells, drop = FALSE]), stringsAsFactors = FALSE)
  }
  rm(obj, counts, rankings, auc_mat); gc()
}
auc_df <- bind_rows(auc_list)
write.csv(auc_df, file.path(outdir, "AUCell_geneset_per_sample.csv"), row.names = FALSE)

# ── Boxplot + paired Wilcoxon per gene set ───────────────────────────────────
stats <- list()
for (tag in names(sets)) {
  d <- auc_df %>% filter(gene_set == tag)
  if (nrow(d) == 0) next
  w  <- d %>% select(sample, category, mean_auc) %>% pivot_wider(names_from = category, values_from = mean_auc)
  ok <- !is.na(w$DT) & !is.na(w$CB)
  p  <- if (sum(ok) >= 3) tryCatch(wilcox.test(w$DT[ok], w$CB[ok], paired = TRUE)$p.value,
                                   error = function(e) NA_real_) else NA_real_
  n_up <- sum(w$DT[ok] > w$CB[ok])
  stats[[tag]] <- data.frame(gene_set = tag, n_genes_in_set = length(sets[[tag]]), n_pairs = sum(ok),
                             mean_CB = mean(w$CB[ok]), mean_DT = mean(w$DT[ok]),
                             n_DT_higher = n_up, p_paired_wilcoxon = p)
  p_lab <- ifelse(is.na(p), "p = NA", sprintf("paired Wilcoxon p = %.3g\nDT higher in %d/%d", p, n_up, sum(ok)))
  pl <- ggplot(d, aes(category, mean_auc, fill = category)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +
    geom_point(size = 2) +
    annotate("text", x = 1.5, y = max(d$mean_auc), label = p_lab, size = 3, vjust = -0.3) +
    scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
    scale_x_discrete(labels = c(CB = "CB (pre)", DT = "DT (post)")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.3))) +
    labs(title = wrap_to(paste0("AUCell score of the ", gsub("_", " ", tag), " gene set, CB vs DT"), 5.5, 11),
         subtitle = wrap_to(paste0(length(sets[[tag]]), " genes; each point = mean per-cell AUCell score of one sample (AUCell on raw counts); lines join CB and DT of the same sample"), 5.5, 15),
         x = NULL, y = "Mean AUCell score per sample") +
    theme_classic() + theme(legend.position = "none", plot.title = element_text(size = 11),
                            plot.subtitle = element_text(size = 8))
  ggsave(file.path(png_dir, paste0("5_boxplot_AUCell_score_DT_vs_CB_", tag, ".png")),
         pl, width = 5.5, height = 5, dpi = 200)
}
stats <- bind_rows(stats)
write.csv(stats, file.path(outdir, "AUCell_geneset_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)
print(stats)
message("\nDone. Results in: ", outdir)

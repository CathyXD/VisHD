#!/usr/bin/env Rscript
# 5.4.1.tumour_expression_proportion.R
# Per-gene proportion of cells with positive expression (counts > 0):
# DT vs CB across all tumour samples.
# Output: bar plots (positive proportion per sample x category) and
# DT-vs-CB boxplots with paired Wilcoxon p-values.

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})
source("~/VisHD/functions.R")

# ── Config ────────────────────────────────────────────────────────────────────
samples  <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
              "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
base_dir <- "~/VisHD"
outdir   <- file.path(base_dir, "5.4.expression_proportion")
png_dir  <- file.path(outdir, "png")
dir.create(png_dir, showWarnings = FALSE, recursive = TRUE)
# Wrap a title/subtitle so it fits a figure `width_in` inches wide (cpi = characters per inch).
wrap_to <- function(x, width_in, cpi) paste(strwrap(x, floor(width_in * cpi)), collapse = "\n")

# ── Gene set: AR + FOLH1 + all DEGs (padj<0.05, |lfc|>1.25) from 5.2 ─────────
deg_path <- file.path(base_dir, "5.3.DESeq2_results", "paired_sample", "deseq2_res_DT_vs_CB.Rds")
top_degs <- character(0)
deg_up_DT <- deg_up_CB <- character(0)
if (file.exists(deg_path)) {
  res_df <- readRDS(deg_path) %>% filter(!is.na(pvalue))
  top_degs <- res_df %>%
    filter(!is.na(padj), padj < 0.05, abs(log2FoldChange) > 1.25) %>%
    pull(gene)
  deg_up_DT <- res_df %>% filter(!is.na(padj), padj < 0.05, log2FoldChange >  1.25) %>% pull(gene)
  deg_up_CB <- res_df %>% filter(!is.na(padj), padj < 0.05, log2FoldChange < -1.25) %>% pull(gene)
  cat("Loaded", length(top_degs), "DEGs (padj<0.05, |lfc|>1.25) from", deg_path, "\n")
} else {
  message("DEG file not found - proceeding with AR + FOLH1 only.")
}
# Curated marker panels for individual per-gene comparison (SLC18A1 = VMAT1)
ar_genes <- c("AR", "FOLH1", "KLK3", "NKX3-1", "TMPRSS2", "KLK4", "STEAP2", "STEAP1")
ne_genes <- c("CHGA", "CHGB", "SCG2", "SLC18A1", "SYNGR4", "NPB", "PTPN5", "HDAC9", "SYP", "ENO2", "NCAM1", "ELAVL4", "GABRG2", "GABRA1", "GABRB2")

# Epithelial signature: four sub-programs (Club/Hillock/Basal/Luminal)
epithelial_genes <- list(
  Club    = c("SCGB1A3", "WFDC2", "LCN2", "MMP7", "KRT4", "TACSTD2", "SCGB3A1"),
  Hillock = c("KRT13", "S100A16", "S100A14", "KRT19"),
  Basal   = c("TP63", "KRT14", "KRT5"),
  Luminal = c("KLK4", "KLK3", "KLK2", "ACPP", "AR")
)
epi_genes   <- unlist(epithelial_genes, use.names = FALSE)
epi_subtype <- setNames(rep(names(epithelial_genes), lengths(epithelial_genes)), epi_genes)

# Senescence / treatment-response panels. LMNB1 falls in senescence (inverse marker);
# Proliferation is the contrast; PRKDC = DNA-PKcs (AR-linked); Luminal_identity should be
# preserved and the Plasticity panels should stay flat (CDH1 is the epithelial EMT anchor).
senescence_genes <- list(
  Senescence_core  = c("CDKN1A", "CDKN2A", "CDKN1B", "TP53", "MDM2", "GADD45A", "RB1", "E2F1", "LMNB1"),
  Proliferation    = c("MKI67", "TOP2A", "PCNA", "CCNB1", "CCNE1", "AURKA", "PLK1", "BIRC5"),
  SASP             = c("IL6", "IL1A", "IL1B", "CXCL8", "CXCL1", "CXCL2", "CCL2", "SERPINE1", "MMP3", "MMP9",
                       "IGFBP3", "IGFBP7", "TGFB1"),
  DDR              = c("ATM", "ATR", "CHEK1", "CHEK2", "H2AX", "PRKDC", "XRCC5", "XRCC6", "RAD51", "BRCA1",
                       "BRCA2", "TP53BP1"),
  Luminal_identity = c("AR", "KLK3", "KLK2", "NKX3-1", "TMPRSS2", "FOLH1", "HOXB13", "FOXA1", "GATA2",
                       "STEAP1", "STEAP2", "TACSTD2"),
  Plasticity_NE    = c("CHGA", "SYP", "INSM1", "NCAM1", "ASCL1", "SOX2", "POU3F2", "FOXA2"),
  Plasticity_EMT   = c("VIM", "ZEB1", "SNAI2", "CDH1", "CDH2")
)
sen_genes   <- unique(unlist(senescence_genes, use.names = FALSE))
sen_program <- setNames(rep(names(senescence_genes), lengths(senescence_genes)),
                        unlist(senescence_genes, use.names = FALSE))

# Gene panels scored per-cell as AddModuleScore signatures (mirrors the
# clean_module scoring convention in 4.1.tumour_split.R)
signature_panels <- c(
  list(AR_genes = ar_genes, NE_genes = ne_genes),
  setNames(epithelial_genes, paste0("Epithelial_", names(epithelial_genes))),
  senescence_genes
)

genes <- unique(c("AR", "FOLH1", top_degs, ar_genes, ne_genes, epi_genes, sen_genes))
cat("Testing", length(genes), "genes total\n")

# ── Spatial dark_feature_plots (per gene, per sample) + SpaNorm expression ───
dark_dir <- file.path(png_dir, "dark_feature_plots")
dir.create(dark_dir, showWarnings = FALSE, recursive = TRUE)
dark_plots   <- setNames(vector("list", length(genes)), genes)
spanorm_list <- list()

# Tissue coordinates for a per-sample object: FOV centroids, falling back to
# x_centroid/y_centroid meta.data (mirrors dark_feature_plot()'s own fallback).
.get_srt_coords <- function(srt) {
  coords <- tryCatch(Seurat::GetTissueCoordinates(srt, which = "centroids"),
                      error = function(e) NULL)
  if (!is.null(coords)) {
    id_col <- intersect(c("cell", "barcode", "id"), names(coords))
    idx <- match(colnames(srt), coords[[id_col[1]]])
    return(data.frame(x = coords$x[idx], y = coords$y[idx]))
  }
  if (all(c("x_centroid", "y_centroid") %in% colnames(srt@meta.data)))
    return(data.frame(x = srt$x_centroid, y = srt$y_centroid))
  stop(".get_srt_coords: no FOV and no x_centroid/y_centroid meta.data.")
}

# ── Per-sample proportion calculation ─────────────────────────────────────────
prop_list <- list()
met_pseudobulk_list <- list()
sig_score_list <- list()
for (s in samples) {
  f <- file.path(base_dir, s, "tumour", "tumour_srt.qs2")
  if (!file.exists(f)) { message("Skipping ", s, " - missing tumour_srt.qs2"); next }
  message("Loading ", s)
  obj <- qs_read(f)
  obj$category_bin <- ifelse(obj$category == "DT", "DT",
                       ifelse(grepl("^CB", obj$category), "CB", NA_character_))
  DefaultAssay(obj) <- "Spatial"
  available <- intersect(genes, rownames(obj))
  if (length(available) == 0) next

  counts <- GetAssayData(obj, assay = "Spatial", layer = "counts")[available, , drop = FALSE]

  # SpaNorm expression + spatial coords for this sample's available genes
  spanorm_mat <- GetAssayData(obj, assay = "SpaNorm", layer = "data")[available, , drop = FALSE]
  xy <- .get_srt_coords(obj)
  spanorm_list[[length(spanorm_list) + 1]] <- data.frame(
    sample     = s,
    cell       = rep(colnames(obj), length(available)),
    gene       = rep(available, each = ncol(obj)),
    expression = as.vector(as.matrix(t(spanorm_mat))),
    category   = rep(obj$category_bin, length(available)),
    pos        = as.vector(as.matrix(t(counts))) > 0,
    x          = rep(xy$x, length(available)),
    y          = rep(xy$y, length(available)),
    stringsAsFactors = FALSE
  )

  # Metabolism: pseudobulk mean AUCell score per KEGG pathway, per category
  # (scMetabolism output from 4.3.public_signature_exp.R)
  met_csv <- file.path(base_dir, s, "tumour", "metabolism_KEGG_score.csv")
  if (file.exists(met_csv)) {
    met_mat <- as.matrix(read.csv(met_csv, row.names = 1, check.names = FALSE))
    cat_by_cell <- setNames(obj$category_bin, colnames(obj))
    common_cells <- intersect(colnames(met_mat), names(cat_by_cell))
    for (cat_v in c("DT", "CB")) {
      cells <- common_cells[cat_by_cell[common_cells] == cat_v]
      cells <- cells[!is.na(cells)]
      if (length(cells) == 0) next
      met_pseudobulk_list[[length(met_pseudobulk_list) + 1]] <- data.frame(
        sample     = s,
        category   = cat_v,
        pathway    = rownames(met_mat),
        mean_score = Matrix::rowMeans(met_mat[, cells, drop = FALSE]),
        stringsAsFactors = FALSE
      )
    }
  } else {
    message("Skipping metabolism for ", s, " - missing metabolism_KEGG_score.csv")
  }

  # Per-signature module score (AddModuleScore on SpaNorm data), per cell
  DefaultAssay(obj) <- "SpaNorm"
  for (sig_name in names(signature_panels)) {
    sig_genes <- intersect(signature_panels[[sig_name]], rownames(obj))
    if (length(sig_genes) < 2) next
    obj <- AddModuleScore(obj, features = list(sig_genes), name = "SigScore")
    sig_score_list[[length(sig_score_list) + 1]] <- data.frame(
      sample    = s,
      cell      = colnames(obj),
      signature = sig_name,
      score     = obj$SigScore1,
      category  = obj$category_bin,
      stringsAsFactors = FALSE
    )
    obj$SigScore1 <- NULL
  }
  DefaultAssay(obj) <- "Spatial"

  # Per-gene dark_feature_plot for this sample, titled with the sample name
  # (samples are combined side-by-side per gene once the loop finishes)
  for (g in available) {
    dark_plots[[g]][[s]] <- dark_feature_plot(obj, features = g, pt_size_range = c(0.01, 1.2),
                                               assay = "SpaNorm", layer = "data") &
      ggtitle(s)
  }

  for (cat_v in c("DT", "CB")) {
    cells <- colnames(obj)[!is.na(obj$category_bin) & obj$category_bin == cat_v]
    if (length(cells) == 0) next
    pos_count <- Matrix::rowSums(counts[, cells, drop = FALSE] > 0)
    prop_list[[length(prop_list) + 1]] <- data.frame(
      sample   = s,
      gene     = available,
      category = cat_v,
      n_cells  = length(cells),
      n_pos    = pos_count[available],
      prop     = pos_count[available] / length(cells),
      stringsAsFactors = FALSE
    )
  }
}
prop_df <- bind_rows(prop_list)
prop_df$gene <- factor(prop_df$gene, levels = genes[genes %in% prop_df$gene])
saveRDS(prop_df,  file.path(outdir, "expression_proportion.Rds"))
write.csv(prop_df, file.path(outdir, "expression_proportion.csv"), row.names = FALSE)

sig_score_df   <- bind_rows(sig_score_list)
sig_score_valid <- sig_score_df %>% filter(!is.na(category))
saveRDS(sig_score_df,  file.path(outdir, "signature_scores_per_cell.Rds"))
write.csv(sig_score_df, file.path(outdir, "signature_scores_per_cell.csv"), row.names = FALSE)

# ── Aggregated per-gene spatial dark_feature_plots (samples 1-8 side by side) ─
for (g in genes) {
  plist <- dark_plots[[g]]
  if (length(plist) == 0) next
  n_col <- min(4, length(plist))
  n_row <- ceiling(length(plist) / n_col)
  agg <- patchwork::wrap_plots(plist, ncol = n_col) +
    patchwork::plot_annotation(
      title = g,
      theme = theme(plot.background = element_rect(fill = "black", colour = "black"),
                    plot.title = element_text(colour = "white", hjust = 0.5, face = "bold"))
    ) &
    theme(plot.background = element_rect(fill = "black", colour = "black"))
  ggsave(file.path(dark_dir, paste0(g, "_spatial_dark.png")),
         agg, width = n_col * 3, height = n_row * 3, dpi = 200,
         bg = "black", limitsize = FALSE)
}
message("Saved aggregated dark_feature_plots to: ", dark_dir)

# ── SpaNorm expression per cell + spatial coordinates (all genes, all samples) ─
spanorm_df <- bind_rows(spanorm_list)
saveRDS(spanorm_df, file.path(outdir, "spanorm_expression_per_cell.Rds"))
write.csv(spanorm_df, file.path(outdir, "spanorm_expression_per_cell.csv"), row.names = FALSE)
cat("Saved SpaNorm per-cell expression + coordinates:", nrow(spanorm_df), "rows\n")

# ── Paired Wilcoxon test per gene (DT vs CB across samples) ──────────────────
wilcox_df <- prop_df %>%
  select(sample, gene, category, prop) %>%
  pivot_wider(names_from = category, values_from = prop) %>%
  group_by(gene) %>%
  summarise(
    n_pairs = sum(!is.na(DT) & !is.na(CB)),
    p = if (sum(!is.na(DT) & !is.na(CB)) >= 3) {
      tryCatch(wilcox.test(DT, CB, paired = TRUE)$p.value,
               error = function(e) NA_real_)
    } else NA_real_,
    .groups = "drop"
  ) %>%
  mutate(p_lab = ifelse(is.na(p), "p = NA", sprintf("p = %.3g", p)))
write.csv(wilcox_df, file.path(outdir, "wilcoxon_DT_vs_CB.csv"), row.names = FALSE)

# ── Plots: AR + FOLH1 and other DEGs plotted in separate figures ─────────────
# Bar plot (per-sample positive proportion) + box plot (DT vs CB, paired
# Wilcoxon p) for a subset of genes, saved with a group tag in the filename.
make_prop_plots <- function(df, wilcox_df, tag, plots = c("bar", "box")) {
  n_genes <- length(unique(df$gene))
  if (n_genes == 0) { message("No genes for ", tag, " - skipping plots"); return(invisible(NULL)) }
  n_col <- min(4, n_genes)
  n_row <- ceiling(n_genes / n_col)

  if ("bar" %in% plots) {
    p_bar <- ggplot(df, aes(sample, prop, fill = category)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.7) +
      facet_wrap(~ gene, scales = "free_y", ncol = n_col) +
      scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
      labs(title = paste0("Positive expression proportion - DT vs CB (", tag, ")"),
           x = NULL, y = "Positive proportion") +
      theme_classic() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
            strip.text  = element_text(size = 9, face = "bold"))
    ggsave(file.path(png_dir, paste0("1_barplot_positive_proportion_", tag, ".png")),
           p_bar, width = n_col * 3.5, height = n_row * 2.5, dpi = 200, limitsize = FALSE)
  }

  if ("box" %in% plots) {
    ann_y  <- df %>% group_by(gene) %>%
      summarise(y = max(prop, na.rm = TRUE) * 1.08, .groups = "drop")
    ann_df <- left_join(filter(wilcox_df, gene %in% unique(df$gene)), ann_y, by = "gene")
    bw <- max(n_col * 2, 6)   # keep the title readable for figures with only a few genes
    p_box <- ggplot(df, aes(category, prop, fill = category)) +
      geom_boxplot(alpha = 0.6, outlier.shape = NA) +
      geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +   # joins CB and DT of the same sample
      geom_point(size = 1.5) +
      geom_text(data = ann_df, aes(x = 1.5, y = y, label = p_lab),
                inherit.aes = FALSE, size = 2.8) +
      facet_wrap(~ gene, scales = "free_y", ncol = n_col) +
      scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
      scale_x_discrete(labels = c(CB = "CB\n(pre)", DT = "DT\n(post)")) +
      labs(title = wrap_to(paste0("Positive expression proportion, CB vs DT (", gsub("_", " ", tag), ")"), bw, 11),
           subtitle = wrap_to("Each point = one sample; lines join the CB and DT values of the same sample; p = paired Wilcoxon", bw, 15),
           x = NULL, y = "Proportion of cells with count > 0") +
      theme_classic() +
      theme(legend.position = "none", plot.title = element_text(size = 11),
            plot.subtitle = element_text(size = 8),
            strip.text = element_text(size = 9, face = "bold"))
    ggsave(file.path(png_dir, paste0("2_boxplot_DT_vs_CB_", tag, ".png")),
           p_box, width = bw, height = n_row * 2.8 + 0.6, dpi = 200, limitsize = FALSE)
  }
}

key_genes <- c("AR", "FOLH1")
make_prop_plots(filter(prop_df,  gene %in% key_genes), wilcox_df, "AR_FOLH1")
make_prop_plots(filter(prop_df, !gene %in% key_genes), wilcox_df, "DEGs")

# ── Boxplot: SpaNorm expression per sample, positive-count cells only ────────
make_expr_boxplot <- function(df, tag) {
  n_genes <- length(unique(df$gene))
  if (n_genes == 0) { message("No genes for ", tag, " - skipping expression boxplot"); return(invisible(NULL)) }
  n_col <- min(4, n_genes)
  n_row <- ceiling(n_genes / n_col)
  p <- ggplot(df, aes(sample, expression, fill = category)) +
    geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.7) +
    facet_wrap(~ gene, scales = "free_y", ncol = n_col) +
    scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
    labs(title = paste0("SpaNorm expression, positive-count cells only (", tag, ")"),
         x = NULL, y = "SpaNorm expression") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          strip.text  = element_text(size = 9, face = "bold"))
  ggsave(file.path(png_dir, paste0("3_boxplot_spanorm_expression_", tag, ".png")),
         p, width = n_col * 3.5, height = n_row * 2.8, dpi = 200, limitsize = FALSE)
}

spanorm_pos <- spanorm_df %>% filter(pos)
spanorm_pos$gene <- factor(spanorm_pos$gene, levels = genes[genes %in% spanorm_pos$gene])
make_expr_boxplot(filter(spanorm_pos,  gene %in% key_genes), "AR_FOLH1")
make_expr_boxplot(filter(spanorm_pos, !gene %in% key_genes), "DEGs")

# ── Boxplot: per-cell signature (module) scores, DT vs CB per sample ────────
make_signature_boxplot <- function(df, tag) {
  n_sig <- length(unique(df$signature))
  if (n_sig == 0) { message("No signatures for ", tag, " - skipping signature boxplot"); return(invisible(NULL)) }
  n_col <- min(4, n_sig)
  n_row <- ceiling(n_sig / n_col)
  p <- ggplot(df, aes(sample, score, fill = category)) +
    geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA, alpha = 0.7) +
    facet_wrap(~ signature, scales = "free_y", ncol = n_col) +
    scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
    labs(title = paste0("Signature (module) scores - DT vs CB (", tag, ")"),
         x = NULL, y = "Module score") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          strip.text  = element_text(size = 9, face = "bold"))
  ggsave(file.path(png_dir, paste0("3b_boxplot_signature_scores_", tag, ".png")),
         p, width = n_col * 3.5, height = n_row * 2.8, dpi = 200, limitsize = FALSE)
}
make_signature_boxplot(sig_score_valid, "panels")

# ── Individual per-gene comparison for the AR and NE marker panels ────────────
# Box-only (DT vs CB), one figure per panel, facets ordered as the panel is listed.
plot_panel <- function(panel, tag) {
  df <- prop_df %>% filter(gene %in% panel) %>%
    mutate(gene = factor(gene, levels = intersect(panel, unique(as.character(gene)))))
  make_prop_plots(df, wilcox_df, tag, plots = "box")
}
plot_panel(ar_genes, "AR_genes")
plot_panel(ne_genes, "NE_genes")
plot_panel(epi_genes, "Epithelial")
for (sp in names(senescence_genes)) plot_panel(senescence_genes[[sp]], sp)

# ── Genes with significant Wilcoxon (p < 0.05) ───────────────────────────────
sig_wilcox <- wilcox_df %>% filter(!is.na(p), p < 0.05) %>% arrange(p)
writeLines(as.character(sig_wilcox$gene),
           file.path(outdir, "significant_wilcoxon_genes.txt"))
write.csv(sig_wilcox, file.path(outdir, "significant_wilcoxon_genes.csv"),
          row.names = FALSE)
cat("\nSignificant Wilcoxon genes (p<0.05):", nrow(sig_wilcox), "\n")
print(sig_wilcox)

# ── Pseudobulk expression z-score heatmaps, gridded by sample_category ───────
# (e.g. "LUT-245-07_CB", "LUT-245-09_DT") — one heatmap per gene-signature set:
#   AR_FOLH1, AR_genes, NE_genes, DEGs (SpaNorm expression) and the new
#   Metabolism panel (scMetabolism KEGG AUCell scores from 4.3).
gene_pseudobulk <- spanorm_df %>%
  filter(!is.na(category)) %>%
  group_by(gene, sample, category) %>%
  summarise(value = mean(expression), .groups = "drop") %>%
  rename(item = gene) %>%
  mutate(sample_category = paste0(sample, "_", category))

met_pseudobulk <- if (length(met_pseudobulk_list) == 0) {
  tibble(item = character(), sample = character(), category = character(),
         value = numeric(), sample_category = character())
} else {
  bind_rows(met_pseudobulk_list) %>%
    rename(item = pathway, value = mean_score) %>%
    mutate(sample_category = paste0(sample, "_", category))
}

sig_pseudobulk <- sig_score_valid %>%
  group_by(item = signature, sample, category) %>%
  summarise(value = mean(score), .groups = "drop") %>%
  mutate(sample_category = paste0(sample, "_", category))

plot_signature_heatmap <- function(df, tag, item_order = NULL, row_split_vec = NULL) {
  if (nrow(df) == 0) { message("No data for ", tag, " - skipping heatmap"); return(invisible(NULL)) }
  require(ComplexHeatmap)
  require(circlize)

  mat_df <- df %>% select(item, sample_category, value) %>%
    pivot_wider(names_from = sample_category, values_from = value)
  mat <- as.matrix(mat_df[, -1, drop = FALSE])
  rownames(mat) <- mat_df$item
  if (!is.null(item_order)) mat <- mat[intersect(item_order, rownames(mat)), , drop = FALSE]
  mat <- mat[, sort(colnames(mat)), drop = FALSE]

  # row z-score across the sample_category columns; CB and DT columns are split below
  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0   # constant rows / missing sample_category

  cat_anno <- sub("^.*_", "", colnames(z))
  top_ann <- ComplexHeatmap::HeatmapAnnotation(
    Category = cat_anno,
    col      = list(Category = c(CB = "steelblue", DT = "firebrick"))
  )
  m <- min(3, max(abs(z))); if (m == 0) m <- 1
  col_fun <- circlize::colorRamp2(c(-m, 0, m), c("#2166ac", "white", "#b2182b"))

  # Optional row grouping (e.g. epithelial sub-programs) with a colour-coded
  # left annotation + row_split so sub-groups stay visually separated.
  row_split   <- NULL
  left_ann    <- NULL
  if (!is.null(row_split_vec)) {
    row_split <- factor(row_split_vec[rownames(z)], levels = unique(row_split_vec))
    grp_levels <- levels(row_split)
    grp_col <- setNames(
      colorRampPalette(RColorBrewer::brewer.pal(max(3, length(grp_levels)), "Set2"))(length(grp_levels)),
      grp_levels
    )
    left_ann <- ComplexHeatmap::rowAnnotation(
      Subtype = row_split,
      col     = list(Subtype = grp_col),
      show_annotation_name = FALSE
    )
  }

  ht <- ComplexHeatmap::Heatmap(
    z, name = "row z-score", col = col_fun,
    cluster_rows = TRUE, cluster_columns = TRUE,
    column_split = factor(cat_anno, levels = c("CB", "DT")),
    row_split = row_split,
    left_annotation = left_ann,
    top_annotation = top_ann,
    column_title = paste0("Pseudobulk expression, row z-score (", tag, "); columns split CB | DT"),
    row_names_gp = grid::gpar(fontsize = 8),
    column_names_gp = grid::gpar(fontsize = 8)
  )
  out_file <- file.path(png_dir, paste0("4_heatmap_pseudobulk_zscore_", tag, ".pdf"))
  pdf(out_file, width = max(8, ncol(z) * 0.5), height = max(6, nrow(z) * 0.18 + 2))
  ComplexHeatmap::draw(ht)
  dev.off()
  message("Saved heatmap: ", out_file)
}

plot_signature_heatmap(filter(gene_pseudobulk, item %in% key_genes), "AR_FOLH1", key_genes)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% ar_genes),  "AR_genes", ar_genes)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% ne_genes),  "NE_genes", ne_genes)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% top_degs),  "DEGs")
plot_signature_heatmap(filter(gene_pseudobulk, item %in% epi_genes), "Epithelial", epi_genes, row_split_vec = epi_subtype)
plot_signature_heatmap(filter(gene_pseudobulk, item %in% sen_genes), "Senescence", sen_genes, row_split_vec = sen_program)
plot_signature_heatmap(met_pseudobulk, "Metabolism")
plot_signature_heatmap(sig_pseudobulk, "Signature_scores", names(signature_panels))

# (average-expression boxplots of whole gene sets are now AUCell-based: see 5.4.2.geneset_AUCell.R)

# ── Panel: per-sample mean signature scores, CB vs DT (paired lines + paired Wilcoxon) ──
# Signature score = AddModuleScore (SpaNorm) per cell; mean over cells per sample x category.
plot_signature_paired_boxplot <- function(sig_df) {
  d <- sig_df %>% filter(!is.na(category)) %>%
    group_by(signature, sample, category) %>% summarise(mean_score = mean(score), .groups = "drop")
  if (nrow(d) == 0) { message("No signature scores - skipping paired signature boxplot"); return(invisible(NULL)) }
  stats <- bind_rows(lapply(unique(d$signature), function(s) {
    w  <- d %>% filter(signature == s) %>% select(sample, category, mean_score) %>%
      pivot_wider(names_from = category, values_from = mean_score)
    ok <- !is.na(w$DT) & !is.na(w$CB)
    p  <- if (sum(ok) >= 3) tryCatch(wilcox.test(w$DT[ok], w$CB[ok], paired = TRUE)$p.value,
                                     error = function(e) NA_real_) else NA_real_
    data.frame(signature = s, n_pairs = sum(ok), mean_CB = mean(w$CB[ok]), mean_DT = mean(w$DT[ok]),
               n_DT_higher = sum(w$DT[ok] > w$CB[ok]), p_paired_wilcoxon = p)
  }))
  write.csv(d,     file.path(outdir, "signature_score_sample_means.csv"), row.names = FALSE)
  write.csv(stats, file.path(outdir, "signature_score_wilcoxon_DT_vs_CB.csv"), row.names = FALSE)
  nice <- c(Epithelial_Luminal = "Luminal epithelial", AR_genes = "AR genes", NE_genes = "NE genes",
            Epithelial_Basal = "Basal epithelial", Epithelial_Club = "Club epithelial",
            Epithelial_Hillock = "Hillock epithelial")
  lv <- intersect(names(nice), unique(d$signature))
  lab <- function(x) factor(x, levels = lv, labels = nice[lv])
  d     <- d %>% filter(signature %in% lv) %>% mutate(signature = lab(signature))
  ann   <- d %>% group_by(signature) %>% summarise(y = max(mean_score), .groups = "drop") %>%
    left_join(stats %>% filter(signature %in% lv) %>% mutate(signature = lab(signature)) %>%
                mutate(p_lab = sprintf("p = %.3g\nDT higher in %d/%d", p_paired_wilcoxon, n_DT_higher, n_pairs)),
              by = "signature")
  pl <- ggplot(d, aes(category, mean_score, fill = category)) +
    geom_boxplot(alpha = 0.6, outlier.shape = NA) +
    geom_line(aes(group = sample), colour = "grey50", linewidth = 0.3) +
    geom_point(size = 1.8) +
    geom_text(data = ann, aes(x = 1.5, y = y, label = p_lab), inherit.aes = FALSE, size = 2.8, vjust = -0.2) +
    facet_wrap(~ signature, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = c(CB = "steelblue", DT = "firebrick")) +
    scale_x_discrete(labels = c(CB = "CB (pre)", DT = "DT (post)")) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(title = "Signature scores per sample, CB vs DT",
         subtitle = wrap_to("Each point = mean module score of one sample (SpaNorm AddModuleScore); lines join CB and DT of the same sample; p = paired Wilcoxon, unadjusted", 8, 15),
         x = NULL, y = "Mean module score per sample") +
    theme_classic() + theme(legend.position = "none", strip.text = element_text(size = 9, face = "bold"),
                            plot.title = element_text(size = 12), plot.subtitle = element_text(size = 8))
  ggsave(file.path(png_dir, "5_boxplot_signature_scores_DT_vs_CB_paired.png"), pl, width = 8, height = 6, dpi = 200)
  invisible(stats)
}
plot_signature_paired_boxplot(sig_score_df)

message("\nDone. Results in: ", outdir)

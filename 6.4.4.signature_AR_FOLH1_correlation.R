#!/usr/bin/env Rscript
# 6.4.4.signature_AR_FOLH1_correlation.R   (run-once)
# Signature UCell score vs AR / FOLH1 expression. UCell = stored <sig>_gd_UCell
# columns of the 7.4.tumour_integration_pearson integrated tumour object; AR/FOLH1 =
# per-cell SpaNorm expression (5.4.expression_proportion/spanorm_expression_per_cell.Rds,
# values log2(1 + adjusted count) so only a few discrete levels), joined by (slide, cell).
# Zero-included and zero-excluded versions are drawn separately. Writes to
# 6.4.merged_module_analysis/correlation/ (1 x n signatures, or slide x signature):
#   scatter_module_vs_{AR,FOLH1}_{incl,excl}_zero.png            pooled
#   scatter_module_vs_{AR,FOLH1}_by_slide_{incl,excl}_zero.png   rows = slide, colour = category
#   boxplot_module_by_{AR,FOLH1}_status.png                      UCell in expression = 0 (neg) vs > 0 (pos);
#                                                                one point per sample (slide x category)
#   correlation_summary.csv                                      Spearman rho per gene x zero-mode x module (x slide x category)

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(qs2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
})

base_dir <- "~/VisHD"
in_f     <- file.path(base_dir, "7.4.tumour_integration_pearson", "integrated_pearson_srt.qs2")
expr_f   <- file.path(base_dir, "5.4.expression_proportion", "spanorm_expression_per_cell.Rds")
corr_dir <- file.path(base_dir, "6.4.merged_module_analysis", "correlation")
dir.create(corr_dir, showWarnings = FALSE, recursive = TRUE)

pos_pal <- c(neg = "grey85", pos = "indianred")

srt <- qs_read(in_f)
ucell_cols <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
if (!length(ucell_cols)) stop("no *_gd_UCell columns found — run 7.4 first")

ar_folh1 <- readRDS(expr_f) %>%
  filter(gene %in% c("AR", "FOLH1")) %>%
  transmute(slide = as.character(sample), cell = as.character(cell), gene, expression) %>%
  pivot_wider(names_from = gene, values_from = expression, names_prefix = "expr_")

corr_long <- data.frame(slide = as.character(srt$slide), cell = as.character(srt$cell),
                        category = ifelse(grepl("^CB", srt$category), "CB", "DT"),
                        srt@meta.data[, ucell_cols, drop = FALSE], check.names = FALSE) %>%
  inner_join(ar_folh1, by = c("slide", "cell")) %>%
  pivot_longer(all_of(ucell_cols), names_to = "module", values_to = "score") %>%
  mutate(module = sub("_gd_UCell$", "", module))
n <- length(ucell_cols)
cat(ncol(srt), "cells in object,", dplyr::n_distinct(paste(corr_long$slide, corr_long$cell)),
    "matched to SpaNorm expression;", n, "signatures\n")

# ── Spearman summary: pooled and per slide x category, zero included / excluded ─
rho <- function(x, y) {
  if (length(x) < 10 || dplyr::n_distinct(x) < 2) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman"))
}
summ <- bind_rows(lapply(c("AR", "FOLH1"), function(g) {
  col <- paste0("expr_", g)
  bind_rows(lapply(c(incl = TRUE, excl = FALSE), function(inc) {
    d <- corr_long %>% filter(!is.na(score), inc | .data[[col]] > 0)
    bind_rows(
      d %>% group_by(module) %>%
        summarise(slide = "all", category = "all", n = n(), rho = rho(.data[[col]], score), .groups = "drop"),
      d %>% group_by(module, slide, category) %>%
        summarise(n = n(), rho = rho(.data[[col]], score), .groups = "drop")
    ) %>% mutate(gene = g, zero = ifelse(inc, "included", "excluded"))
  }))
}))
write.csv(summ, file.path(corr_dir, "correlation_summary.csv"), row.names = FALSE)

# ── Scatter: zero included / excluded; pooled or per slide ───────────────────
make_scatter <- function(gene_col, gene_name, include_zero, by_slide, file) {
  d <- corr_long %>% filter(!is.na(score))
  if (!include_zero) d <- d %>% filter(.data[[gene_col]] > 0)
  tag <- if (include_zero) "zero included" else "zero excluded"
  jit <- position_jitter(width = 0.15, height = 0)     # x has few discrete levels; jitter for display only
  if (by_slide) {
    p <- ggplot(d, aes(x = .data[[gene_col]], y = score, colour = category)) +
      geom_point(size = 0.3, alpha = 0.2, position = jit) +
      geom_smooth(method = "lm", se = FALSE, linewidth = 0.5) +
      stat_cor(method = "spearman", size = 2.3, show.legend = FALSE) +
      scale_colour_manual(values = c(CB = "steelblue", DT = "firebrick")) +
      guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
      facet_grid(slide ~ module, scales = "free")
    w <- n * 3 + 1.5; h <- 8 * 2.4
  } else {
    p <- ggplot(d, aes(x = .data[[gene_col]], y = score)) +
      geom_point(size = 0.3, alpha = 0.15, position = jit) +
      geom_smooth(method = "lm", se = FALSE, colour = "firebrick", linewidth = 0.5) +
      stat_cor(method = "spearman", size = 2.5, colour = "black") +
      facet_wrap(~ module, scales = "free", nrow = 1)
    w <- n * 3 + 1; h <- 4
  }
  p <- p + labs(x = sprintf("%s SpaNorm expression", gene_name), y = "UCell score",
                title = sprintf("Signature UCell vs %s expression (%s)", gene_name, tag)) +
    theme_bw(base_size = 9)
  ggsave(file, p, width = w, height = h, dpi = 200, limitsize = FALSE)
}

# ── Boxplot: UCell in gene-neg (expression == 0) vs -pos cells, one point per sample ─
make_negpos_box <- function(gene_col, gene_name, file) {
  d <- corr_long %>%
    filter(!is.na(score)) %>%
    mutate(grp = factor(ifelse(.data[[gene_col]] == 0, "neg", "pos"), levels = c("neg", "pos"))) %>%
    group_by(slide, category, module, grp) %>%
    summarise(score = mean(score), .groups = "drop")
  p <- ggplot(d, aes(grp, score)) +
    geom_boxplot(aes(fill = grp), outlier.shape = NA, lwd = 0.3, alpha = 0.5) +
    geom_jitter(aes(colour = slide, shape = category), width = 0.15, size = 2) +
    facet_wrap(~ module, scales = "free_y", nrow = 1) +
    stat_compare_means(method = "wilcox.test", label = "p.format", size = 2.6) +
    scale_fill_manual(values = pos_pal, guide = "none") +
    labs(x = sprintf("%s status (SpaNorm expression = 0 -> neg)", gene_name),
         y = "mean UCell score (per sample)", shape = "category",
         title = sprintf("Signature UCell per sample: %s-negative vs %s-positive cells", gene_name, gene_name)) +
    theme_bw(base_size = 9)
  ggsave(file, p, width = n * 2.5 + 1.5, height = 4.5, dpi = 200, limitsize = FALSE)
}

for (g in c("AR", "FOLH1")) {
  col <- paste0("expr_", g)
  for (inc in c(TRUE, FALSE)) {
    z <- ifelse(inc, "incl_zero", "excl_zero")
    make_scatter(col, g, inc, FALSE, file.path(corr_dir, sprintf("scatter_module_vs_%s_%s.png", g, z)))
    make_scatter(col, g, inc, TRUE,  file.path(corr_dir, sprintf("scatter_module_vs_%s_by_slide_%s.png", g, z)))
  }
  make_negpos_box(col, g, file.path(corr_dir, sprintf("boxplot_module_by_%s_status.png", g)))
}
message("Done: ", corr_dir)

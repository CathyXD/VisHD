# thesis_plots/scripts/ch3_supp_module_6.4.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 supplementary — post-treatment tumour module (groupdeg DT-1..DT-5)
#           figures from the 6.4 merged-module analysis:
#             (a) archetype enrichment per module (pseudobulk DESeq2 pos vs neg GSEA)
#             (b) top-3 positive / top-3 negative malignant meta-programs per module
#             (c) per-sample proportion of module-positive cells, Pre vs Post (paired Wilcoxon)
#             (d) per-sample mean module UCell in AR-/FOLH1-negative vs -positive cells
#             (e) module UCell vs AR / FOLH1 SpaNorm expression (zero excluded), pooled
#                 (points coloured by slide) and per slide (points coloured by Pre/Post)
#
# Reproduces (all under ~/VisHD/6.4.merged_module_analysis/):
#   DESeq2_signature_pos/archetype_enrichment_per_module.png          (6.4.4.DESeq2_signature_top_pathways.R)
#   DESeq2_signature_pos/top_metaprogram_top3pos_top3neg_per_module.png (6.4.4.DESeq2_signature_top_pathways.R)
#   boxplots/boxplot_positivity_by_category.png                        (6.4.2.merged_module_aggregate.R)
#   7.4.4.signature_AR_FOLH1_correlation/boxplot_module_by_{AR,FOLH1}_status.png                (7.4.4.signature_AR_FOLH1_correlation.R)
#   7.4.4.signature_AR_FOLH1_correlation/scatter_module_vs_{AR,FOLH1}_excl_zero.png             (7.4.4.signature_AR_FOLH1_correlation.R)
#   7.4.4.signature_AR_FOLH1_correlation/scatter_module_vs_{AR,FOLH1}_by_slide_excl_zero.png    (7.4.4.signature_AR_FOLH1_correlation.R)
#
# Input   : ~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos/archetype_enrichment_per_module.csv
#           ~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos/top_metaprogram_top3pos_top3neg_per_module.csv
#           ~/VisHD/6.4.merged_module_analysis/stats/positivity_proportions.csv   (grouping == "category")
#           ~/VisHD/7.4.tumour_integration_pearson/integrated_pearson_srt.qs2     (DT-k_gd_UCell, slide, cell, category)
#           ~/VisHD/5.4.expression_proportion/spanorm_expression_per_cell.Rds     (AR / FOLH1 SpaNorm per cell)
#
# Output  : ~/VisHD/thesis_plots/chapter 3/supplementary/
#             barplot_archetype_enrichment_per_module.pdf          (8 x 11 cm)
#             barplot_top3pos_top3neg_metaprograms_per_module.pdf  (9 x 12 cm)
#             boxplot_module_positivity_pre_post.pdf               (12 x 7 cm)
#             boxplot_module_ucell_by_AR_status.pdf                (16 x 6 cm)
#             boxplot_module_ucell_by_FOLH1_status.pdf             (16 x 6 cm)
#             scatter_module_ucell_vs_AR_nonzero.pdf               (16 x 4.5 cm)
#             scatter_module_ucell_vs_FOLH1_nonzero.pdf            (16 x 4.5 cm)
#             scatter_module_ucell_vs_AR_nonzero_by_slide.pdf      (16 x 22 cm)
#             scatter_module_ucell_vs_FOLH1_nonzero_by_slide.pdf   (16 x 22 cm)
#           ~/VisHD/thesis_plots/chapter 3/supplementary/source_data/<same name>.csv for each PDF
#             (+ <name>_stats.csv: Wilcoxon / Spearman results shown on the plots)
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=150G --time=1:00:00 thesis_plots/run_thesis.slurm scripts/ch3_supp_module_6.4.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({
  library(Seurat); library(qs2); library(dplyr); library(tidyr); library(stringr)
})

sec <- "supplementary"
out <- chapter_dir(sec)
V   <- path.expand("~/VisHD")
mods <- names(pal_module)                                    # DT-1..DT-5

# Gene-status fill (expression == 0 vs > 0), as 7.4.4 pos_pal
# Gene-status colours: pal_gene_status (00_palettes.R)

# ── (a)/(b) GSEA bar charts (modules stacked vertically) ─────────────────────
# Labels as 6.4.2.2 clean_label(): words capitalised, special terms kept.
special <- c(AR = "AR", MYC = "MYC", EMT = "EMT", RNA = "RNA", TRNA = "tRNA", DNA = "DNA",
             NE1 = "NE1", NE2 = "NE2", G2 = "G2", V1 = "V1", ATP = "ATP", MP = "MP")
cap_word <- function(w) {
  if (!nzchar(w)) return(w)
  parts <- vapply(strsplit(w, "-", fixed = TRUE)[[1]], function(x) {
    core <- sub("^\\(", "", x); open <- if (grepl("^\\(", x)) "(" else ""
    close <- if (grepl("\\)$", core)) ")" else ""; core <- sub("\\)$", "", core)
    up <- toupper(core)
    o <- if (!is.na(special[up])) special[[up]]
         else if (grepl("^MP[0-9]+$", up) || grepl("^[IVX]+$", up) || grepl("[0-9]", up)) up
         else paste0(toupper(substr(core, 1, 1)), tolower(substring(core, 2)))
    paste0(open, o, close)
  }, "")
  paste(parts, collapse = "-")
}
clean_label <- function(id) {
  x <- gsub(" - ", " – ", gsub("_", " ", id), fixed = TRUE)
  w <- vapply(strsplit(x, " ", fixed = TRUE)[[1]], cap_word, "")
  small <- tolower(w) %in% c("via", "of", "and", "in", "to", "the", "for", "by") & seq_along(w) > 1
  w[small] <- tolower(w[small])
  paste(w, collapse = " ")
}
gsea_bars <- function(d, name, w, h, star = FALSE) {
  d <- d %>% group_by(signature) %>% arrange(desc(NES), .by_group = TRUE) %>% ungroup() %>%
    mutate(module = factor(signature, levels = mods),
           label = str_wrap(vapply(ID, clean_label, ""), 40),
           direction = factor(ifelse(NES > 0, "Up", "Down"), levels = c("Up", "Down")),
           sig = p.adjust < 0.05,
           plot_id = paste(module, label, sep = "||"))
  d$plot_id <- factor(d$plot_id, levels = rev(d$plot_id))
  rng <- max(abs(d$NES)) * 1.2
  p <- ggplot(d, aes(plot_id, NES, fill = direction)) + geom_col(width = 0.8) +
    geom_hline(yintercept = 0, linewidth = 0.25) + coord_flip() +
    facet_grid(module ~ ., scales = "free_y", space = "free_y") +
    scale_x_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
    scale_y_continuous(limits = c(-rng, rng)) +
    scale_fill_manual(values = pal_direction[c("Up", "Down")], name = "NES") +
    labs(x = NULL, y = "NES")
  if (star)
    p <- p + geom_text(data = filter(d, sig), label = "*", size = 7 / .pt, vjust = 0.75,
                       aes(y = ifelse(NES > 0, NES + rng * 0.06, NES - rng * 0.06)))
  p <- thesis_style(p) + theme(axis.text.y = element_text(size = 5, lineheight = 0.85),
                               strip.text.y = element_text(angle = -90))
  save_thesis(p, file.path(out, paste0(name, ".pdf")), w, h)
  save_source(select(d, signature, geneset, ID, label, NES, p.adjust, setSize), sec, name)
}
sig_dir <- file.path(V, "6.4.merged_module_analysis/DESeq2_signature_pos")
gsea_bars(read.csv(file.path(sig_dir, "archetype_enrichment_per_module.csv")),
          "barplot_archetype_enrichment_per_module", 8, 11, star = TRUE)
gsea_bars(read.csv(file.path(sig_dir, "top_metaprogram_top3pos_top3neg_per_module.csv")),
          "barplot_top3pos_top3neg_metaprograms_per_module", 9, 12)

# ── (c) module positivity Pre vs Post (paired Wilcoxon, as 6.4.2) ────────────
pos <- read.csv(file.path(V, "6.4.merged_module_analysis/stats/positivity_proportions.csv")) %>%
  filter(grouping == "category") %>%
  transmute(sample = slide, module = sub("^module_", "", module),
            category = factor(prepost(grp), levels = c("Pre", "Post")), value = prop_pos, n_cells = n) %>%
  group_by(module, sample) %>% filter(n_distinct(category) == 2) %>% ungroup() %>%
  arrange(module, category, sample) %>% mutate(module = factor(module, levels = mods))
st <- pos %>% group_by(module) %>%
  summarise(n_pairs = n() / 2,
            p = wilcox.test(value[category == "Pre"], value[category == "Post"], paired = TRUE)$p.value,
            y = max(value) * 1.1, .groups = "drop") %>%
  mutate(label = sprintf("p = %.3f", p), test = "Wilcoxon signed-rank (paired by sample, two-sided)")
p <- ggplot(pos, aes(category, value)) +
  geom_boxplot(aes(fill = category), outlier.shape = NA, alpha = 0.6, linewidth = 0.25) +
  geom_line(aes(group = sample), colour = "grey40", alpha = 0.6, linewidth = 0.25) +
  geom_point(size = 0.5) +
  geom_segment(data = st, aes(x = 1, xend = 2, y = y, yend = y), linewidth = 0.25, inherit.aes = FALSE) +
  geom_text(data = st, aes(x = 1.5, y = y * 1.04, label = label), vjust = 0, size = 5 / .pt, inherit.aes = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  scale_fill_manual(values = pal_category) +
  facet_wrap(~ module, scales = "free_y", ncol = 3) +
  labs(x = "Category", y = "Proportion of module-positive cells")
p <- rasterise_points(thesis_style(p) + theme(legend.position = "none"))
save_thesis(p, file.path(out, "boxplot_module_positivity_pre_post.pdf"), 12, 7)
save_source(pos, sec, "boxplot_module_positivity_pre_post")
save_source(st, sec, "boxplot_module_positivity_pre_post_stats")

# ── per-cell UCell + AR/FOLH1 (as 7.4.4) ─────────────────────────────────────
srt <- qs_read(file.path(V, "7.4.tumour_integration_pearson/integrated_pearson_srt.qs2"))
ucell_cols <- grep("_gd_UCell$", colnames(srt@meta.data), value = TRUE)
cells <- data.frame(slide = as.character(srt$slide), cell = as.character(srt$cell),
                    category = ifelse(grepl("^CB", srt$category), "Pre", "Post"),
                    srt@meta.data[, ucell_cols, drop = FALSE], check.names = FALSE)
rm(srt); invisible(gc())
expr <- readRDS(file.path(V, "5.4.expression_proportion/spanorm_expression_per_cell.Rds")) %>%
  filter(gene %in% c("AR", "FOLH1")) %>%
  transmute(slide = as.character(sample), cell = as.character(cell), gene, expression) %>%
  pivot_wider(names_from = gene, values_from = expression, names_prefix = "expr_")
invisible(gc())
corr_long <- cells %>% inner_join(expr, by = c("slide", "cell")) %>%
  pivot_longer(all_of(ucell_cols), names_to = "module", values_to = "score") %>%
  mutate(module = factor(sub("_gd_UCell$", "", module), levels = mods),
         category = factor(category, levels = c("Pre", "Post"))) %>%
  filter(!is.na(score))
rm(cells, expr); invisible(gc())

spearman <- function(x, y) {
  if (length(x) < 10 || n_distinct(x) < 2) return(c(rho = NA_real_, p = NA_real_))
  t <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  c(rho = unname(t$estimate), p = t$p.value)
}
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.1e", p), sprintf("%.3f", p))

for (g in c("AR", "FOLH1")) {
  col <- paste0("expr_", g)

  # (d) per-sample mean UCell in gene-negative vs -positive cells; unpaired Wilcoxon (as 7.4.4)
  b <- corr_long %>%
    mutate(status = factor(ifelse(.data[[col]] == 0, "Negative", "Positive"), levels = c("Negative", "Positive"))) %>%
    group_by(slide, category, module, status) %>% summarise(score = mean(score), n_cells = n(), .groups = "drop")
  bst <- b %>% group_by(module) %>%
    summarise(p = wilcox.test(score[status == "Negative"], score[status == "Positive"])$p.value,
              y = max(score) * 1.08, .groups = "drop") %>%
    mutate(label = sprintf("p = %s", fmt_p(p)),
           test = "Wilcoxon rank-sum (two-sided, unpaired; points = slide x category)")
  set.seed(1)
  p <- ggplot(b, aes(status, score)) +
    geom_boxplot(aes(fill = status), outlier.shape = NA, alpha = 0.5, linewidth = 0.25) +
    geom_jitter(aes(colour = slide, shape = category), width = 0.15, height = 0, size = 0.8) +
    geom_text(data = bst, aes(x = 1.5, y = y, label = label), size = 5 / .pt, inherit.aes = FALSE) +
    facet_wrap(~ module, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = pal_gene_status, guide = "none") +
    scale_colour_manual(values = pal_slide, name = "Slide") +
    scale_shape_manual(values = c(Pre = 16, Post = 17), name = "Category") +
    labs(x = sprintf("%s status (SpaNorm expression = 0: negative)", g),
         y = "Mean UCell score (per sample)")
  p <- rasterise_points(thesis_style(p))
  nm <- sprintf("boxplot_module_ucell_by_%s_status", g)
  save_thesis(p, file.path(out, paste0(nm, ".pdf")), 16, 6)
  save_source(b, sec, nm); save_source(bst, sec, paste0(nm, "_stats"))

  # (e) scatter, zero excluded; x jittered for display only (few discrete levels), as 7.4.4
  d <- corr_long %>% filter(.data[[col]] > 0) %>% select(slide, cell, category, module, all_of(col), score)
  jit <- position_jitter(width = 0.15, height = 0, seed = 1)

  sp <- d %>% group_by(module) %>%
    summarise(n = n(), rho = spearman(.data[[col]], score)["rho"], p = spearman(.data[[col]], score)["p"],
              .groups = "drop") %>%
    mutate(label = sprintf("rho = %.2f, p = %s", rho, fmt_p(p)))
  p <- ggplot(d, aes(.data[[col]], score)) +
    geom_point(aes(colour = slide), size = 0.15, stroke = 0, alpha = 0.4, position = jit) +
    geom_smooth(method = "lm", se = FALSE, colour = "black", linewidth = 0.4, formula = y ~ x) +
    geom_text(data = sp, aes(x = -Inf, y = Inf, label = label), hjust = -0.05, vjust = 1.3,
              size = 5 / .pt, inherit.aes = FALSE) +
    facet_wrap(~ module, scales = "free", nrow = 1) +
    scale_colour_manual(values = pal_slide, name = "Slide") +
    guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = sprintf("%s SpaNorm expression", g), y = "UCell score")
  p <- rasterise_points(thesis_style(p))
  nm <- sprintf("scatter_module_ucell_vs_%s_nonzero", g)
  save_thesis(p, file.path(out, paste0(nm, ".pdf")), 16, 4.5)
  save_source(d, sec, nm); save_source(sp, sec, paste0(nm, "_stats"))

  spc <- d %>% group_by(slide, module, category) %>%
    summarise(n = n(), rho = spearman(.data[[col]], score)["rho"], p = spearman(.data[[col]], score)["p"],
              .groups = "drop") %>%
    filter(!is.na(rho)) %>%
    mutate(label = sprintf("rho = %.2f, p = %s", rho, fmt_p(p)),
           line = as.integer(category))                     # Pre on line 1, Post on line 2
  p <- ggplot(d, aes(.data[[col]], score, colour = category)) +
    geom_point(size = 0.15, stroke = 0, alpha = 0.3, position = jit) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.4, formula = y ~ x) +
    geom_text(data = spc, aes(x = -Inf, y = Inf, label = label, vjust = 1.3 + 1.2 * (line - 1)),
              hjust = -0.05, size = 5 / .pt, show.legend = FALSE) +
    facet_grid(slide ~ module, scales = "free") +
    scale_colour_manual(values = pal_category, name = "Category") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    guides(colour = guide_legend(override.aes = list(size = 1.5, alpha = 1))) +
    labs(x = sprintf("%s SpaNorm expression", g), y = "UCell score")
  p <- rasterise_points(thesis_style(p)) + theme(legend.position = "bottom")
  nm <- sprintf("scatter_module_ucell_vs_%s_nonzero_by_slide", g)
  save_thesis(p, file.path(out, paste0(nm, ".pdf")), 16, 22)
  save_source(d, sec, nm); save_source(spc, sec, paste0(nm, "_stats"))
}
cat("Done.\n")

# thesis_plots/scripts/ch3_2_composition_signatures.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 2 — table-driven figures (no Seurat objects):
#   (1) paired Pre vs Post boxplots of pseudobulk mean z-score for the six
#       tumour archetype modules (one point per sample, lines join pairs,
#       paired Wilcoxon p, unadjusted);
#   (2) stacked proportion bar plot of subclone annotation (1 / 2 / Normal)
#       per Pre/Post category, faceted by slide;
#   (3) per-slide Pearson UMAP coloured by subclone (Normal / 1 / 2).
#
# Reproduces:
#   (1) 5.4.expression_proportion/png/5_boxplot_pseudobulk_zscore_archetype_modules_DT_vs_CB.png
#       (5.4.5.pseudobulk_signature_zscore.R, plot_group(names(mods), ...))
#   (2) 9.3.aggregate_cell_composition/barplots/barplot_category_by_subclone_anno.png
#       (9.3.aggreate_cell_composition_analysis.R, section 3)
#   (3) 9.2.tumour_normal_visual/umap/pearson_subclone_by_slide.png
#       (9.2.per_sample_visual.R, save_agg_scatter("pumap1","pumap2","subclone",...))
#
# Inputs  :
#   ~/VisHD/5.4.expression_proportion/pseudobulk_zscore_signature_scores.csv
#   ~/VisHD/5.4.expression_proportion/pseudobulk_zscore_signature_wilcoxon_DT_vs_CB.csv
#       (only used to cross-check the recomputed paired Wilcoxon)
#   ~/VisHD/9.3.aggregate_cell_composition/combined_tables/category_by_subclone_anno.csv
#   ~/VisHD/9.2.tumour_normal_visual/combined_tables/per_cell_long.csv
#
# Outputs : ~/VisHD/thesis_plots/chapter 3/2/
#   boxplot_pseudobulk_zscore_archetype_modules_pre_vs_post.pdf   (8 x 5 cm, width x height)
#   barplot_subclone_proportion_by_category_by_slide.pdf          (8 x 5 cm)
#   umap_pearson_subclone_by_slide.pdf                            (8 x 5 cm)
# source_data/:
#   boxplot_pseudobulk_zscore_archetype_modules_pre_vs_post.csv        (plotted scores)
#   boxplot_pseudobulk_zscore_archetype_modules_pre_vs_post_stats.csv  (paired Wilcoxon)
#   barplot_subclone_proportion_by_category_by_slide.csv
#   umap_pearson_subclone_by_slide.csv   (per cell: cell, slide, pumap1, pumap2, subclone)
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=30G --time=0:30:00 thesis_plots/run_thesis.slurm scripts/ch3_2_composition_signatures.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

sec <- "2"
out <- chapter_dir(sec)
base <- path.expand("~/VisHD")

# ── (1) Archetype module pseudobulk z-score, Pre vs Post ────────────────────
arch <- names(pal_archetype)   # AR, Inflammation, NE1, NE2, Cycling, Glycolysis
sc <- read.csv(file.path(base, "5.4.expression_proportion/pseudobulk_zscore_signature_scores.csv")) %>%
  filter(signature %in% paste0("Archetype_", arch)) %>%
  mutate(archetype = factor(sub("^Archetype_", "", signature), levels = arch),
         category  = factor(prepost(category), levels = c("Pre", "Post")))

st <- sc %>% group_by(archetype) %>% group_modify(~ {
  w <- .x %>% select(sample, category, mean_z) %>% pivot_wider(names_from = category, values_from = mean_z)
  data.frame(n_pairs = nrow(w), mean_Pre = mean(w$Pre), mean_Post = mean(w$Post),
             n_Post_higher = sum(w$Post > w$Pre),
             p_paired_wilcoxon = wilcox.test(w$Post, w$Pre, paired = TRUE)$p.value)
}) %>% ungroup()
old <- read.csv(file.path(base, "5.4.expression_proportion/pseudobulk_zscore_signature_wilcoxon_DT_vs_CB.csv"))
chk <- old$p_paired_wilcoxon[match(paste0("Archetype_", st$archetype), old$signature)]
stopifnot(isTRUE(all.equal(chk, st$p_paired_wilcoxon)))
print(st)

ann <- sc %>% group_by(archetype) %>% summarise(y = max(mean_z), .groups = "drop") %>%
  left_join(st, by = "archetype") %>%
  mutate(lab = sprintf("p = %.3g\nPost higher in %d/%d", p_paired_wilcoxon, n_Post_higher, n_pairs))

p1 <- ggplot(sc, aes(category, mean_z)) +
  geom_boxplot(aes(fill = category), alpha = 0.6, outlier.shape = NA, linewidth = 0.25,
               width = 0.6) +
  geom_line(aes(group = sample), colour = "grey50", linewidth = 0.2) +
  geom_point(size = 0.6, stroke = 0) +
  geom_text(data = ann, aes(x = 1.5, y = y, label = lab), inherit.aes = FALSE,
            size = 5 / .pt, vjust = -0.2, lineheight = 0.9) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.35))) +
  scale_fill_manual(values = pal_category, guide = "none") +
  facet_wrap(~ archetype, scales = "free_y", ncol = 3) +
  labs(x = NULL, y = "Mean z-score of log2 CPM")
p1 <- thesis_style(p1)
nm1 <- "boxplot_pseudobulk_zscore_archetype_modules_pre_vs_post"
save_thesis(p1, file.path(out, paste0(nm1, ".pdf")), 8, 5)
save_source(sc %>% select(sample, category, archetype, n_genes, n_cells, mean_z), sec, nm1)
save_source(st, sec, paste0(nm1, "_stats"))

# ── (2) Subclone composition per category, by slide ─────────────────────────
cs <- read.csv(file.path(base, "9.3.aggregate_cell_composition/combined_tables/category_by_subclone_anno.csv"),
               colClasses = c(fill_level = "character")) %>%
  transmute(slide = factor(slide, levels = SLIDES),
            category = factor(prepost(group_level), levels = c("Pre", "Post")),
            subclone = factor(fill_level, levels = c("Normal", "2", "1")),
            n_cells = Freq, n_category = sg_total, proportion = prop, n_slide = slide_total)
strip_lab <- cs %>% distinct(slide, n_slide) %>%
  mutate(lab = sprintf("%s\n(n = %s)", slide, format(n_slide, big.mark = ",")))
strip_lab <- setNames(short_slide(strip_lab$lab), short_slide(strip_lab$slide))   # data slide -> "P07" in save_thesis()

p2 <- ggplot(cs, aes(category, proportion, fill = subclone)) +
  geom_col(width = 0.85) +
  # % label per segment (segments < 3% left unlabelled to avoid overlap);
  # white on the dark subclone reds, black on Normal grey
  geom_text(aes(label = ifelse(proportion >= 0.03, sprintf("%.0f%%", 100 * proportion), ""),
                colour = subclone == "Normal", group = subclone),
            position = position_stack(vjust = 0.5), size = 5 / .pt, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "white"), guide = "none") +
  scale_fill_manual(values = pal_subclone[c("1", "2", "Normal")], breaks = c("1", "2", "Normal"),
                    name = "Subclone") +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  facet_wrap(~ slide, nrow = 2, labeller = as_labeller(strip_lab)) +
  labs(x = NULL, y = "Proportion of cells")
p2 <- thesis_style(p2)
nm2 <- "barplot_subclone_proportion_by_category_by_slide"
save_thesis(p2, file.path(out, paste0(nm2, ".pdf")), 8, 5)
save_source(cs, sec, nm2)

# ── (3) Per-slide Pearson UMAP coloured by subclone ─────────────────────────
pc <- read.csv(file.path(base, "9.2.tumour_normal_visual/combined_tables/per_cell_long.csv"),
               colClasses = c(subclone = "character"))[, c("slide", "subclone", "pumap1", "pumap2")]
pc <- pc[!is.na(pc$pumap1), ]
pc$cell <- ave(seq_len(nrow(pc)), pc$slide, FUN = seq_along)   # per-slide row index (no barcode in table)
pc <- pc[, c("cell", "slide", "pumap1", "pumap2", "subclone")]
print(table(pc$slide, pc$subclone, useNA = "ifany"))
nm3 <- "umap_pearson_subclone_by_slide"
save_source(pc, sec, nm3)

set.seed(1)
pc <- pc[sample(nrow(pc)), ]
pc$slide    <- factor(pc$slide, levels = SLIDES)
pc$subclone <- factor(pc$subclone, levels = c("1", "2", "Normal"))
p3 <- ggplot(pc, aes(pumap1, pumap2, colour = subclone)) +
  geom_point(size = 0.05, stroke = 0, shape = 16) +
  scale_colour_manual(values = pal_subclone[c("1", "2", "Normal")], name = "Subclone") +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) +
  facet_wrap(~ slide, nrow = 2, scales = "free") +
  labs(x = "UMAP 1", y = "UMAP 2")
p3 <- rasterise_points(thesis_style(p3))
save_thesis(p3, file.path(out, paste0(nm3, ".pdf")), 8, 5)

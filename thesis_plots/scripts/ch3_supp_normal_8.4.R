# thesis_plots/scripts/ch3_supp_normal_8.4.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 supplementary — normal-cell final-annotation composition
#           (a) stacked proportion bar per slide x Pre/Post,
#           (b) paired Pre vs Post proportion per cell type (paired Wilcoxon,
#               slide = pairing unit).
#
# Reproduces (8.5.1.additional_analysis.R, sections 2 and 3b):
#   8.4.final_clear_normal_integration/final_annotation_analysis/2_composition_bar.png
#   8.4.final_clear_normal_integration/final_annotation_analysis/3b_DT_vs_CB_boxplot.png
#
# Input   : ~/VisHD/thesis_plots/chapter 3/6/source_data/boxplot_normal_cell_count_by_cell_type.csv
#             (slide, category [Pre/Post], cell_type [canonical, via relabel_celltype()], n, prop;
#              built by thesis_plots/scripts/ch3_6_normal_annotation.R from
#              8.4.final_clear_normal_integration/normal_srt_final_anno.qs2 + final_annotation.csv;
#              same numbers as final_annotation_analysis/composition.csv, CB* -> Pre, DT -> Post,
#              zero-filled for absent slide x category x cell type)
#
# Output  : ~/VisHD/thesis_plots/chapter 3/6/   (guide 5 x 11, height x width)
#             barplot_normal_cell_type_composition_by_slide_pre_post.pdf  (11 x 5 cm, width x height)
#             source_data/barplot_normal_cell_type_composition_by_slide_pre_post.csv
#           ~/VisHD/thesis_plots/chapter 3/supplementary/
#             boxplot_normal_cell_type_proportion_paired_pre_post.pdf     (12 x 9 cm)
#           ~/VisHD/thesis_plots/chapter 3/supplementary/source_data/
#             boxplot_normal_cell_type_proportion_paired_pre_post.csv
#             boxplot_normal_cell_type_proportion_paired_pre_post_stats.csv (paired Wilcoxon p per cell type)
#
# Run     : light (CSV only):
#           cd $MYSCRATCH && module load singularity/4.3.5-slurm &&
#           singularity exec -c -B $MYSCRATCH:$HOME spatial_4.5v6.sif \
#             Rscript ~/VisHD/thesis_plots/scripts/ch3_supp_normal_8.4.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(dplyr) })

sec <- "supplementary"
out <- chapter_dir(sec)
nm_bar  <- "barplot_normal_cell_type_composition_by_slide_pre_post"
nm_pair <- "boxplot_normal_cell_type_proportion_paired_pre_post"

celltype_levels <- c("CAF", "Smooth muscle", "Endo/Pericyte", "Macrophages",
                     "B/T cells", "Plasma", "Epithelial", "SVEC", "Glial cells")

comp <- read.csv(path.expand("~/VisHD/thesis_plots/chapter 3/6/source_data/boxplot_normal_cell_count_by_cell_type.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
comp$cell_type <- relabel_celltype(comp$cell_type)          # no-op if already canonical
stopifnot(all(comp$cell_type %in% names(pal_celltype)), all(comp$category %in% c("Pre", "Post")))
comp$cell_type <- factor(comp$cell_type, levels = celltype_levels)
comp$category  <- factor(comp$category, levels = c("Pre", "Post"))

# ── (a) stacked composition bar, faceted by slide ────────────────────────────
# guide: 2_composition_bar 5 x 11 (h x w) -> main section 6
save_source(comp %>% arrange(slide, category, cell_type), "6", nm_bar)
p_bar <- ggplot(comp, aes(category, prop, fill = cell_type)) +
  geom_col(width = 0.85) +
  facet_grid(~ slide) +
  scale_fill_manual(values = pal_celltype, name = "Cell type") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Proportion")
p_bar <- thesis_style(p_bar) +
  theme(panel.spacing = unit(1, "mm"),
        strip.text = element_text(size = 5, margin = margin(1, 1, 1, 1)))
save_thesis(p_bar, file.path(chapter_dir("6"), paste0(nm_bar, ".pdf")), 11, 5)

# ── (b) paired Pre vs Post per cell type ─────────────────────────────────────
pair <- comp %>% group_by(cell_type, slide) %>% filter(n() == 2) %>% ungroup() %>%
  arrange(cell_type, slide, category)
save_source(pair, sec, nm_pair)

stats <- pair %>% group_by(cell_type) %>% group_modify(function(d, k) {
  pre  <- d$prop[d$category == "Pre"][order(d$slide[d$category == "Pre"])]
  post <- d$prop[d$category == "Post"][order(d$slide[d$category == "Post"])]
  wt <- suppressWarnings(wilcox.test(post, pre, paired = TRUE))
  data.frame(n_pairs = length(pre), median_pre = median(pre), median_post = median(post),
             statistic = unname(wt$statistic), p_value = wt$p.value,
             test = "paired Wilcoxon signed-rank (Post vs Pre)")
}) %>% ungroup()
save_source(stats, sec, paste0(nm_pair, "_stats"))
ymax <- max(pair$prop)
stats$label <- sprintf("p = %.2g", stats$p_value)

set.seed(1)
p_pair <- ggplot(pair, aes(category, prop)) +
  geom_boxplot(aes(fill = category), outlier.shape = NA, linewidth = 0.3, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey60", linewidth = 0.25) +
  geom_point(aes(colour = slide), size = 0.8) +
  geom_text(data = stats, aes(x = 1.5, y = ymax * 1.08, label = label),
            inherit.aes = FALSE, size = 5 / .pt) +
  facet_wrap(~ cell_type, ncol = 3) +
  scale_fill_manual(values = pal_category, name = "Category") +
  scale_colour_manual(values = pal_slide, name = "Slide") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.12))) +
  labs(x = NULL, y = "Proportion (per slide x category)")
p_pair <- rasterise_points(thesis_style(p_pair)) +
  theme(panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3))
save_thesis(p_pair, file.path(out, paste0(nm_pair, ".pdf")), 12, 9)

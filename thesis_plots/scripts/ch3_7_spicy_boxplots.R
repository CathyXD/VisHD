# thesis_plots/scripts/ch3_7_spicy_boxplots.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 7 — spicyR per-slide pairwise association
#           (L-function excess) Pre vs Post for normal cell type -> signature-
#           positive tumour cells ("Tumour DT-k+"), redrawn with ggplot2 so the
#           thesis theme/palettes apply:
#             (a) 8 single boxplots (one PDF each)
#             (b) the merged faceted figure, two-line strips (normal type -> Tumour DT-k+,
#                 raw p < 0.05, lowest-p radius per panel)
#           Box = Pre/Post (pal_category), points/lines = slide (pal_slide);
#           annotation = r, FDR, raw p, Δ (Post - Pre model effect).
#
# Reproduces :
#   (a) 10.7.spicyR_test/DT-<k>/plots/passing_pairs/spicyBoxPlot_r<r>_<from>__Tumour_DT-<k>_.png
#       (10.7.2.spicyR_test.R, spicyR::spicyBoxPlot, modes DT-1..DT-5):
#       r10 CAF->DT-4+, r20 CAF->DT-3+, r20 CAF->DT-5+, r20 Macrophages->DT-1+/DT-3+/DT-4+/DT-5+,
#       r20 Plasma->DT-4+
#   (b) 10.7.spicyR_test/merged_spicyBoxPlot/spicyBoxPlot_DTpos_merged.png (10.7.4.merge_spicyBoxPlot.R)
#   The spicy fits were not saved; per-slide values come from the spaghetti
#   tables written by 10.7.2.spicyR_test.R from the same qualifying-slide fit that
#   spicyBoxPlot drew (values checked against the original PNGs). spicyBoxPlot's
#   point-size "relative weight" is not saved, so points are unweighted here.
#
# Input   : ~/VisHD/10.7.spicyR_test/DT-<k>/tables/spaghetti_top_r<r>.csv   (per-slide values)
#           ~/VisHD/10.7.spicyR_test/DT-<k>/tables/spicy_filtered_r<r>.csv  (p, FDR, Δ)
#           ~/VisHD/10.7.spicyR_test/merged_spicyBoxPlot/selected_pairs.csv (merged panel selection)
#
# Output  : ~/VisHD/thesis_plots/chapter 3/supplementary/ (no guide size)
#             spicy_r10_caf_vs_tumour_dt4_boxplot.pdf            (5.5 x 5 cm, each single plot)
#             spicy_r20_caf_vs_tumour_dt3_boxplot.pdf
#             spicy_r20_caf_vs_tumour_dt5_boxplot.pdf
#             spicy_r20_macrophages_vs_tumour_dt1_boxplot.pdf
#             spicy_r20_macrophages_vs_tumour_dt3_boxplot.pdf
#             spicy_r20_macrophages_vs_tumour_dt4_boxplot.pdf
#             spicy_r20_macrophages_vs_tumour_dt5_boxplot.pdf
#             spicy_r20_plasma_vs_tumour_dt4_boxplot.pdf
#           ~/VisHD/thesis_plots/chapter 3/7/
#             spicy_normal_vs_tumour_dt_pos_merged_boxplot.pdf    (7 x 6 cm, width x height)
#           <section>/source_data/<same name>.csv
#             (slide, condition, value + r, p, FDR, Δ)
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=8G --time=0:20:00 thesis_plots/run_thesis.slurm scripts/ch3_7_spicy_boxplots.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages(library(dplyr))   # ggh4x install in ~/R_Library/4.5 is broken (purge) -> two-line strips instead of nested facets

sec  <- "7"
out  <- chapter_dir(sec)
base <- path.expand("~/VisHD/10.7.spicyR_test")

# Per-slide values + stats for one (signature k, from, radius)
get_pair <- function(k, from, r) {
  to   <- sprintf("Tumour DT-%d+", k)
  pp   <- paste0(from, "__", to)
  st   <- read.csv(file.path(base, sprintf("DT-%d", k), "tables", sprintf("spicy_filtered_r%d.csv", r)),
                   stringsAsFactors = FALSE, check.names = FALSE) %>% filter(pair == pp)
  stopifnot(nrow(st) == 1)
  read.csv(file.path(base, sprintf("DT-%d", k), "tables", sprintf("spaghetti_top_r%d.csv", r)),
           stringsAsFactors = FALSE) %>%
    filter(pair == pp, !is.na(value)) %>%
    transmute(signature = prepost(to), from = relabel_celltype(from), r_um = r, slide = subject,
              condition = factor(prepost(condition), levels = c("Pre", "Post")), value,
              p_value = st$p_value, p_adj = st$p_adj, delta_post_minus_pre = st$excess_difference)
}
stat_label <- function(d) sprintf("r = %d µm\nFDR = %.2g, p = %.2g\nΔ = %+.3f",
                                  d$r_um[1], d$p_adj[1], d$p_value[1], d$delta_post_minus_pre[1])

box_layers <- function() list(
  geom_boxplot(aes(fill = condition), outlier.shape = NA, width = 0.6, linewidth = 0.3, alpha = 0.5),
  geom_line(aes(group = slide, colour = slide), linewidth = 0.3, alpha = 0.7),
  ggrastr::rasterise(geom_point(aes(colour = slide), size = 0.8), dpi = 600),
  scale_fill_manual(values = pal_category, guide = "none"),
  scale_colour_manual(values = pal_slide, name = "Slide"),
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))),
  labs(x = NULL),
  theme_thesis()
)

# ── (a) 8 single boxplots ────────────────────────────────────────────────────
items <- data.frame(k    = c(4, 3, 5, 1, 3, 4, 5, 4),
                    from = c("CAF", "CAF", "CAF", rep("Macrophages", 4), "Plasma"),
                    r    = c(10, 20, 20, 20, 20, 20, 20, 20))
for (i in seq_len(nrow(items))) {
  d <- get_pair(items$k[i], items$from[i], items$r[i])
  p <- ggplot(d, aes(condition, value)) + box_layers() +
    annotate("text", x = 1.5, y = Inf, label = stat_label(d), vjust = 1.1, size = 5 / .pt, lineheight = 0.9) +
    labs(y = sprintf("Association of %s\nwith %s", d$from[1], d$signature[1]))
  name <- sprintf("spicy_r%d_%s_vs_tumour_dt%d_boxplot", items$r[i], tolower(items$from[i]), items$k[i])
  # no size in the guide -> supplementary
  save_thesis(p, file.path(chapter_dir("supplementary"), paste0(name, ".pdf")), width = 5.5, height = 5)
  save_source(d, "supplementary", name)
}

# ── (b) merged faceted figure ───── ───────────────────────────────────────────
panels <- read.csv(file.path(base, "merged_spicyBoxPlot", "selected_pairs.csv"), stringsAsFactors = FALSE) %>%
  filter(shown)
vals <- bind_rows(lapply(seq_len(nrow(panels)), function(i)
  get_pair(as.integer(sub("DT-(\\d)\\+", "\\1", panels$signature[i])), panels$from[i], panels$r[i])))
lvl_from <- names(sort(table(relabel_celltype(panels$from)), decreasing = TRUE))   # most hits first (as original)
vals <- vals %>% mutate(signature = factor(signature, levels = sort(unique(signature))),
                        from = factor(from, levels = lvl_from))
annot <- vals %>% group_by(signature, from) %>% slice(1) %>% ungroup() %>%
  mutate(label = sprintf("r = %d µm\nFDR = %.2g", r_um, p_adj))   # p and Δ kept in the source CSV

pm <- ggplot(vals, aes(condition, value)) + box_layers() +
  geom_text(data = annot, aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE,
            vjust = 1.1, size = 5 / .pt, lineheight = 0.9) +
  facet_wrap(~ signature + from, scales = "free_y", ncol = 3,
             labeller = label_wrap_gen(multi_line = TRUE)) +
  labs(y = "spicyR pairwise association (per slide)") +
  guides(colour = guide_legend(nrow = 1)) +
  theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        strip.text = element_text(size = 5, margin = margin(0.5, 0.5, 0.5, 0.5)),
        panel.spacing = unit(1, "mm"),
        strip.background = element_rect(fill = "white", colour = NA),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3))
name <- "spicy_normal_vs_tumour_dt_pos_merged_boxplot"
save_thesis(pm, file.path(out, paste0(name, ".pdf")), width = 7, height = 6)   # guide 6 x 7 (h x w)
save_source(vals, sec, name)

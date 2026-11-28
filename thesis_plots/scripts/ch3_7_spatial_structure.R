# thesis_plots/scripts/ch3_7_spatial_structure.R
# -----------------------------------------------------------------------------
# Purpose: Thesis Chapter 3, section 7 — per-slide spatial maps (cell centroids)
#          (a) coloured by tumour-border Structure (SPIAT, merged categories)
#          (b) coloured by final annotation (normal cell types + simplified tumour
#              module identity; DT-k module names kept)
#          One fixed-aspect panel per slide (white strip = slide), points rasterised.
#
# Reproduces:
#   10.4.tumour_border_aggregate/spatial_plots/all_samples_structure_spatial.png
#     (10.4.1.aggregate_tumour_border.R, Plot 3)
#   9.6.module_viz/aggregate/spatial/spatial_final_annotation_simple_by_slide.png
#     (9.6.module_viz.R, save_agg_scatter_sp("final_annotation_simple", ...))
#
# Inputs:
#   ~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv
#     (x, y, slide, Structure; already excludes LUT-245-10 CB, LUT-245-11 CB, LUT-245-17 DT)
#   ~/VisHD/9.6.module_viz/aggregate/combined_tables/per_cell_long.csv
#     (slide, final_annotation_simple, x_centroid, y_centroid; all cells)
#
# Outputs (~/VisHD/thesis_plots/chapter 3/7/):
#   spatial_structure_by_slide.pdf  (9 x 6 cm, width x height) + source_data/spatial_structure_by_slide.csv
#   spatial_final_annotation_by_slide.pdf  (9 x 6 cm) + source_data/spatial_final_annotation_by_slide.csv
#
# Run:
#   cd /scratch/pawsey1172/sweng/VisHD && sbatch --mem=40G --time=1:00:00 \
#     thesis_plots/run_thesis.slurm scripts/ch3_7_spatial_structure.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(patchwork) })

SEC <- "7"
out <- chapter_dir(SEC)

spatial_theme <- theme_thesis() + theme(
  axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
  axis.title = element_blank(), panel.border = element_blank())

# one fixed-aspect panel per slide, strip = slide name, combined with patchwork
slide_panels <- function(d, colour_var, pal, legend_title, pt = 0.15) {
  plots <- lapply(intersect(SLIDES, unique(d$slide)), function(s) {
    ds <- d[d$slide == s, ]
    p <- ggplot(ds, aes(x, y, colour = .data[[colour_var]])) +
      geom_point(size = pt, stroke = 0, shape = 16) +
      coord_fixed() + scale_y_reverse() +
      facet_wrap(~ slide) +
      scale_colour_manual(values = pal, drop = FALSE, name = legend_title) +
      guides(colour = guide_legend(override.aes = list(size = 1.5))) +
      spatial_theme
    rasterise_points(p, dpi = 600)
  })
  wrap_plots(plots, ncol = 4) + plot_layout(guides = "collect")
}

# ── (a) Structure ────────────────────────────────────────────────────────────
struct_lv <- c("Inside", "Infiltrated.CoI", "Peripheral", "Peripheral.CoI", "Stromal.CoI", "Outside")
pos <- read.csv("~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv",
                stringsAsFactors = FALSE) %>%
  filter(!is.na(Structure)) %>%
  mutate(Structure = factor(Structure, struct_lv))
nm <- "spatial_structure_by_slide"
p  <- slide_panels(pos, "Structure", pal_structure[struct_lv], "Structure")
save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 9, height = 6)
save_source(transmute(pos, slide, category = prepost(category_bin), cell, x, y, Structure), SEC, nm)

# ── (b) Final annotation (simplified) ────────────────────────────────────────
pcl <- read.csv("~/VisHD/9.6.module_viz/aggregate/combined_tables/per_cell_long.csv",
                stringsAsFactors = FALSE)[, c("slide", "category", "final_annotation_simple",
                                              "x_centroid", "y_centroid")] %>%
  filter(!is.na(x_centroid), !is.na(final_annotation_simple)) %>%
  mutate(label = relabel_celltype(prepost(final_annotation_simple)))

normal_lv <- intersect(names(pal_celltype), unique(pcl$label))
tumour_lv <- grep("^Tumour ", unique(pcl$label), value = TRUE)
single    <- tumour_lv[grepl("DT-[0-9]+$", tumour_lv) & !grepl("/", tumour_lv)]
tumour_lv <- c(sort(single), sort(setdiff(tumour_lv, c(single, "Tumour Transition", "Tumour Neg"))),
               intersect(c("Tumour Transition", "Tumour Neg"), tumour_lv))
stopifnot(setequal(c(normal_lv, tumour_lv), unique(pcl$label)))
pal_fa <- c(pal_celltype[normal_lv], pal_module_all(tumour_lv))

# draw Neg / Transition first so informative cells sit on top (as in 9.6)
pcl <- pcl %>%
  mutate(label = factor(label, c(normal_lv, tumour_lv)),
         bottom = label %in% c("Tumour Neg", "Tumour Transition")) %>%
  arrange(desc(bottom)) %>%
  rename(x = x_centroid, y = y_centroid)
nm <- "spatial_final_annotation_by_slide"
p  <- slide_panels(pcl, "label", pal_fa, "Final annotation")
save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 9, height = 6)
save_source(transmute(pcl, slide, category = prepost(category), x, y,
                      final_annotation = label, final_annotation_original = final_annotation_simple),
            SEC, nm)

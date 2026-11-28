# thesis_plots/scripts/ch3_supp_structure_10.4.R
# -----------------------------------------------------------------------------
# Purpose: Thesis Chapter 3, supplementary — cell composition of each tumour-border
#          structure, Pre vs Post, paired by slide (lines join a slide's Pre and Post
#          values; points coloured by slide). Paired Wilcoxon p-values are read from
#          the saved 10.4 table, not recomputed.
#            (1) CoI (non-tumour) structures: normal cell-type proportions
#                (rows = cell type, cols = Infiltrated.CoI / Peripheral.CoI / Stromal.CoI)
#            (2) Other (tumour) structures: detailed tumour module identity proportions
#                (one PDF per structure: Inside / Peripheral / Outside; one panel per
#                identity, single modules first, then combinations, then Neg)
#
# Reproduces (10.4.1.aggregate_tumour_border.R, Plot 5):
#   10.4.tumour_border_aggregate/structure_boxplots/celltype_boxplot_CoI_structures.png
#   10.4.tumour_border_aggregate/structure_boxplots/celltype_boxplot_Other_structures.png
#     (the Other figure is split by structure for page size)
#
# Inputs (~/VisHD/10.4.tumour_border_aggregate/structure_boxplots/):
#   celltype_by_structure_per_slide.csv     (slide, category_bin, Structure, group, cell_type, n, prop)
#   celltype_by_structure_paired_wilcox.csv (cell_type, Structure, n_pairs, median_CB, median_DT, p)
#
# Outputs (~/VisHD/thesis_plots/chapter 3/supplementary/):
#   celltype_proportion_pre_post_coi_structures_boxplot.pdf            (12 x 20 cm)
#   tumour_identity_proportion_pre_post_inside_boxplot.pdf             (16 x 22 cm)
#   tumour_identity_proportion_pre_post_peripheral_boxplot.pdf         (16 x 22 cm)
#   tumour_identity_proportion_pre_post_outside_boxplot.pdf            (16 x 22 cm)
#   source_data/<same name>.csv and source_data/<same name>_stats.csv for each PDF
#
# Run (light, CSV only):
#   cd $MYSCRATCH && module load singularity/4.3.5-slurm && \
#   singularity exec -c -B $MYSCRATCH:$HOME spatial_4.5v6.sif \
#     Rscript ~/VisHD/thesis_plots/scripts/ch3_supp_structure_10.4.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(scales) })

SEC     <- "supplementary"
out     <- chapter_dir(SEC)
box_dir <- path.expand("~/VisHD/10.4.tumour_border_aggregate/structure_boxplots")

prop <- read.csv(file.path(box_dir, "celltype_by_structure_per_slide.csv"), stringsAsFactors = FALSE) %>%
  mutate(category = factor(prepost(category_bin), c("Pre", "Post")),
         cell_type = relabel_celltype(cell_type),
         slide = factor(slide, SLIDES))
pw <- read.csv(file.path(box_dir, "celltype_by_structure_paired_wilcox.csv"), stringsAsFactors = FALSE) %>%
  mutate(cell_type = relabel_celltype(cell_type),
         label = ifelse(is.na(p), "NA", paste0("p = ", signif(p, 2))))

pct_brks <- function(l) { b <- pretty(l); b[b >= 0 & b <= 1 + 1e-9] }
lab_pt   <- 5 / .pt

paired_box <- function(d, lab) {
  ggplot(d, aes(category, prop)) +
    geom_boxplot(aes(fill = category), outlier.shape = NA, width = 0.6, linewidth = 0.25, alpha = 0.8) +
    geom_line(aes(group = slide), colour = "grey50", linewidth = 0.2) +
    geom_point(aes(colour = slide), size = 0.9, stroke = 0) +
    geom_text(data = lab, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE, size = lab_pt) +
    scale_fill_manual(values = pal_category, guide = "none") +
    scale_colour_manual(values = pal_slide, name = "Slide", drop = TRUE) +
    scale_y_continuous(labels = percent, breaks = pct_brks, expand = expansion(mult = c(0.02, 0.2))) +
    guides(colour = guide_legend(override.aes = list(size = 1.5)))
}
save_all <- function(p, d, lab, nm, w, h) {
  save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = w, height = h)
  save_source(transmute(d, slide, category, Structure, cell_type, n, prop), SEC, nm)
  save_source(transmute(lab, cell_type, Structure, test = "paired Wilcoxon signed-rank across slides (Pre vs Post)",
                        n_pairs, median_Pre = median_CB, median_Post = median_DT, p, label),
              SEC, paste0(nm, "_stats"))
}

# ── (1) CoI structures: normal cell types ────────────────────────────────────
coi_lv <- c("Infiltrated.CoI", "Peripheral.CoI", "Stromal.CoI")
d   <- filter(prop, group == "CoI structures") %>%
  mutate(Structure = factor(Structure, coi_lv),
         cell_type = factor(cell_type, intersect(names(pal_celltype), unique(cell_type))))
stopifnot(!anyNA(d$cell_type))
lab <- filter(pw, group == "CoI structures") %>%
  mutate(Structure = factor(Structure, coi_lv), cell_type = factor(cell_type, levels(d$cell_type))) %>%
  left_join(d %>% group_by(cell_type) %>% summarise(y = max(prop), .groups = "drop"), by = "cell_type")
p <- paired_box(d, lab) + facet_grid(cell_type ~ Structure, scales = "free_y") +
  labs(x = NULL, y = "Proportion of cells in structure")
p <- rasterise_points(thesis_style(p) + theme(strip.text.y = element_text(angle = 0, size = 6)))
save_all(p, d, lab, "celltype_proportion_pre_post_coi_structures_boxplot", 12, 20)

# ── (2) Tumour structures: detailed module identity, one PDF per structure ───
t_all <- filter(prop, group == "Other structures")
ids   <- unique(t_all$cell_type)
core  <- sub("^Tumour ", "", ids)
n_mod <- ifelse(core == "Neg", Inf, lengths(strsplit(core, "/", fixed = TRUE)))
id_lv <- ids[order(n_mod, core)]                       # singles, then 2-, 3-, ... combos, Neg last
strip_lab <- setNames(sub("^Tumour ", "", id_lv), id_lv)   # all panels are tumour cells

for (st in c("Inside", "Peripheral", "Outside")) {
  d <- filter(t_all, Structure == st) %>% mutate(cell_type = factor(cell_type, id_lv))
  lab <- filter(pw, Structure == st) %>% mutate(cell_type = factor(cell_type, id_lv)) %>%
    left_join(d %>% group_by(cell_type) %>% summarise(y = max(prop), .groups = "drop"), by = "cell_type")
  p <- paired_box(d, lab) +
    facet_wrap(~ cell_type, ncol = 5, scales = "free_y", labeller = as_labeller(strip_lab)) +
    labs(x = NULL, y = paste0("Proportion of tumour cells in ", tolower(st), " structure"))
  p <- rasterise_points(thesis_style(p) + theme(strip.text = element_text(size = 5)))
  save_all(p, d, lab, paste0("tumour_identity_proportion_pre_post_", tolower(st), "_boxplot"), 16, 22)
}

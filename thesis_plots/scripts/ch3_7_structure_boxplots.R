# thesis_plots/scripts/ch3_7_structure_boxplots.R
# -----------------------------------------------------------------------------
# Purpose: Thesis Chapter 3, section 7 — tumour-border structure boxplots
#          (structure proportion, tumour signature positivity, normal cell-type
#          proportion between CoI structures). Re-plotted from the saved per-slide
#          and test tables of 10.4.1.aggregate_tumour_border.R; statistics are NOT
#          recomputed — the p / BH-adjusted p labels come from the saved CSVs.
#
# Reproduces (10.4.tumour_border_aggregate/structure_boxplots/*.png):
#   structure_proportion_boxplot_CoI_structures.png / _Other_structures.png      (Plot 4)
#   signature_positivity_boxplot.png                                             (Plot 6)
#   signature_positivity_between_structures_boxplot.png                          (Plot 7)
#   signature_positivity_between_structures_by_CBDT_boxplot.png                  (Plot 7b)
#   celltype_proportion_between_CoI_structures_CBDT_pooled_boxplot.png           (older
#     variant of Plot 8 with CB+DT pooled; producing code no longer in the script)
#
# Inputs (~/VisHD/10.4.tumour_border_aggregate/structure_boxplots/):
#   structure_proportion_per_slide.csv, structure_proportion_paired_wilcox.csv
#   signature_positivity_per_slide.csv, signature_positivity_paired_wilcox.csv
#   signature_positivity_between_structures_per_slide.csv,
#   signature_positivity_between_structures_pairwise_wilcox.csv
#   signature_positivity_between_structures_by_CBDT_per_slide.csv,
#   signature_positivity_between_structures_by_CBDT_pairwise_wilcox.csv
#   celltype_proportion_between_CoI_structures_CBDT_pooled_per_slide.csv,
#   celltype_proportion_between_CoI_structures_CBDT_pooled_pairwise_wilcox.csv
#
# Outputs (~/VisHD/thesis_plots/chapter 3/supplementary/ — no guide size for any of these):
#   structure_proportion_pre_post_coi_structures_boxplot.pdf     (+ source_data csv, + _stats csv)
#   structure_proportion_pre_post_other_structures_boxplot.pdf   (+ source_data csv, + _stats csv)
#   signature_positivity_pre_post_by_structure_boxplot.pdf       (+ source_data csv, + _stats csv)
#   signature_positivity_between_structures_boxplot.pdf          (+ source_data csv, + _stats csv)
#   signature_positivity_between_structures_by_pre_post_boxplot.pdf (+ source_data csv, + _stats csv)
#   celltype_proportion_between_coi_structures_boxplot.pdf       (+ source_data csv, + _stats csv)
#
# Run (light, CSV only):
#   cd $MYSCRATCH && module load singularity/4.3.5-slurm && \
#   singularity exec -c -B $MYSCRATCH:$HOME spatial_4.5v6.sif \
#     Rscript ~/VisHD/thesis_plots/scripts/ch3_7_structure_boxplots.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(scales) })

SEC     <- "supplementary"   # none of these plots has a size in the guide
out     <- chapter_dir(SEC)
box_dir <- path.expand("~/VisHD/10.4.tumour_border_aggregate/structure_boxplots")
rd      <- function(f) read.csv(file.path(box_dir, f), stringsAsFactors = FALSE, check.names = FALSE)

struct_all <- c("Inside", "Infiltrated.CoI", "Peripheral", "Peripheral.CoI", "Stromal.CoI", "Outside")
lab_pt     <- 5 / .pt          # 5 pt annotation text
fmt_p      <- function(p, prefix = "p") ifelse(is.na(p), "NA", paste0(prefix, " = ", signif(p, 2)))

# common layers -------------------------------------------------------------
paired_layers <- function(line_col = "grey40") list(
  geom_line(aes(group = slide), colour = line_col, linewidth = 0.25),
  geom_point(size = 0.6, stroke = 0)
)
pct_brks <- function(l) { b <- pretty(l); b[b >= 0 & b <= 1 + 1e-9] }   # no ticks above 100%
pct_y <- scale_y_continuous(labels = percent, breaks = pct_brks, expand = expansion(mult = c(0.02, 0.2)))

# ── 1. Structure proportion, Pre vs Post, paired by slide (Plot 4) ───────────
sp  <- rd("structure_proportion_per_slide.csv") %>%
  mutate(category = factor(prepost(category_bin), c("Pre", "Post")),
         Structure = factor(Structure, struct_all))
spp <- rd("structure_proportion_paired_wilcox.csv") %>%
  mutate(Structure = factor(Structure, struct_all), label = fmt_p(p))

for (grp in c("CoI structures", "Other structures")) {
  d  <- filter(sp, group == grp) %>% droplevels()
  pv <- filter(spp, group == grp) %>% droplevels()
  p <- ggplot(d, aes(category, prop)) +
    geom_boxplot(aes(fill = category), outlier.shape = NA, width = 0.6, linewidth = 0.25, alpha = 0.8) +
    paired_layers() +
    geom_text(data = pv, aes(x = 1.5, y = y * 1.1, label = label), inherit.aes = FALSE, size = lab_pt) +
    facet_wrap(~ Structure, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = pal_category, guide = "none") +
    scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.15))) +
    labs(x = NULL, y = "Proportion of cells in sample")
  p <- rasterise_points(thesis_style(p))
  nm <- paste0("structure_proportion_pre_post_", tolower(sub(" structures", "", grp)), "_structures_boxplot")
  save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 8, height = 4.5)
  save_source(transmute(d, slide, category, Structure, n, prop), SEC, nm)
  save_source(transmute(pv, Structure, test = "paired Wilcoxon signed-rank (Pre vs Post)", n_pairs, p, label),
              SEC, paste0(nm, "_stats"))
}

# ── 2. Signature positivity, Pre vs Post per structure (Plot 6) ─────────────
st3 <- c("Inside", "Peripheral", "Outside")
pos  <- rd("signature_positivity_per_slide.csv") %>%
  mutate(category = factor(prepost(category_bin), c("Pre", "Post")),
         Structure = factor(Structure, st3), signature = prepost(signature))
posp <- rd("signature_positivity_paired_wilcox.csv") %>%
  mutate(Structure = factor(Structure, st3), signature = prepost(signature), label = fmt_p(p)) %>%
  left_join(pos %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")
nm <- "signature_positivity_pre_post_by_structure_boxplot"
p <- ggplot(pos, aes(category, prop)) +
  geom_boxplot(aes(fill = category), outlier.shape = NA, width = 0.6, linewidth = 0.25, alpha = 0.8) +
  paired_layers() +
  geom_text(data = posp, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE, size = lab_pt) +
  facet_grid(signature ~ Structure, scales = "free_y") +
  scale_fill_manual(values = pal_category, guide = "none") + pct_y +
  labs(x = NULL, y = "Tumour cells positive for signature (%)") +
  theme(strip.text.y = element_text(angle = 0))
p <- rasterise_points(thesis_style(p) + theme(strip.text.y = element_text(angle = 0, size = 6)))
save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 9, height = 11)
save_source(transmute(pos, slide, category, Structure, signature, n_tumour, prop), SEC, nm)
save_source(transmute(posp, signature, Structure, test = "paired Wilcoxon signed-rank (Pre vs Post)",
                      n_pairs, median_Pre = median_CB, median_Post = median_DT, p, label),
            SEC, paste0(nm, "_stats"))

# ── helper: between-structure boxplot with neighbour p.adj labels ────────────
between_plot <- function(d, pairs, lvls, row_var, col_var = NULL) {
  lab <- pairs %>%
    filter(match(structure_2, lvls) - match(structure_1, lvls) == 1) %>%
    mutate(x = (match(structure_1, lvls) + match(structure_2, lvls)) / 2,
           label = fmt_p(p_adj_BH, "p.adj")) %>%
    left_join(d %>% group_by(.data[[row_var]]) %>% summarise(y = max(prop), .groups = "drop"), by = row_var)
  fml <- if (is.null(col_var)) as.formula(paste(row_var, "~ .")) else as.formula(paste(row_var, "~", col_var))
  p <- ggplot(d, aes(Structure, prop)) +
    geom_boxplot(aes(fill = Structure), outlier.shape = NA, width = 0.6, linewidth = 0.25, alpha = 0.8) +
    paired_layers("grey50") +
    geom_text(data = lab, aes(x = x, y = y * 1.12, label = label), inherit.aes = FALSE, size = lab_pt) +
    facet_grid(fml, scales = "free_y") +
    scale_fill_manual(values = pal_structure, guide = "none") + pct_y
  list(p = p, lab = lab)
}

# ── 3. Signature positivity between structures, Pre+Post pooled (Plot 7) ─────
sb  <- rd("signature_positivity_between_structures_per_slide.csv") %>%
  mutate(Structure = factor(Structure, st3), signature = prepost(signature))
sbp <- rd("signature_positivity_between_structures_pairwise_wilcox.csv") %>% mutate(signature = prepost(signature))
nm <- "signature_positivity_between_structures_boxplot"
r  <- between_plot(sb, sbp, st3, "signature")
p  <- r$p + labs(x = NULL, y = "Tumour cells positive for signature (%)")
p  <- rasterise_points(thesis_style(p) + theme(strip.text.y = element_text(angle = 0, size = 6)))
save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 7, height = 11)
save_source(transmute(sb, slide, Structure, signature, n_tumour, prop), SEC, nm)
save_source(transmute(sbp, signature, structure_1, structure_2,
                      test = "paired Wilcoxon signed-rank across slides; BH within signature",
                      n_pairs, p, p_adj_BH, shown_on_plot = paste(structure_1, structure_2) %in%
                        paste(r$lab$structure_1, r$lab$structure_2)),
            SEC, paste0(nm, "_stats"))

# ── 4. Same, computed separately within Pre and Post (Plot 7b) ───────────────
sc  <- rd("signature_positivity_between_structures_by_CBDT_per_slide.csv") %>%
  mutate(Structure = factor(Structure, st3), signature = prepost(signature),
         category = factor(prepost(category_bin), c("Pre", "Post")))
scp <- rd("signature_positivity_between_structures_by_CBDT_pairwise_wilcox.csv") %>%
  mutate(signature = prepost(signature), category = factor(prepost(category_bin), c("Pre", "Post")))
nm <- "signature_positivity_between_structures_by_pre_post_boxplot"
r  <- between_plot(sc, scp, st3, "signature", "category")
p  <- r$p + labs(x = NULL, y = "Tumour cells positive for signature (%)")
p  <- rasterise_points(thesis_style(p) + theme(strip.text.y = element_text(angle = 0, size = 6)))
save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 11, height = 11)
save_source(transmute(sc, slide, category, Structure, signature, n_tumour, prop), SEC, nm)
save_source(transmute(scp, signature, category, structure_1, structure_2,
                      test = "paired Wilcoxon signed-rank across slides; BH within signature x category",
                      n_pairs, p, p_adj_BH), SEC, paste0(nm, "_stats"))

# ── 5. Normal cell-type proportion between CoI structures, Pre+Post pooled ───
coi_lv <- c("Infiltrated.CoI", "Peripheral.CoI", "Stromal.CoI")
cp  <- rd("celltype_proportion_between_CoI_structures_CBDT_pooled_per_slide.csv") %>%
  mutate(Structure = factor(Structure, coi_lv), cell_type = relabel_celltype(cell_type))
cpp <- rd("celltype_proportion_between_CoI_structures_CBDT_pooled_pairwise_wilcox.csv") %>%
  mutate(cell_type = relabel_celltype(cell_type))
nm <- "celltype_proportion_between_coi_structures_boxplot"
r  <- between_plot(cp, cpp, coi_lv, "cell_type")
p  <- r$p + labs(x = NULL, y = "Cells in the structure (%)")
p  <- rasterise_points(thesis_style(p) + theme(strip.text.y = element_text(angle = 0, size = 6)))
save_thesis(p, file.path(out, paste0(nm, ".pdf")), width = 8, height = 16)
save_source(transmute(cp, slide, Structure, cell_type, n, prop), SEC, nm)
save_source(transmute(cpp, cell_type, structure_1, structure_2,
                      test = "paired Wilcoxon signed-rank across slides (Pre+Post pooled); BH within cell type",
                      n_pairs, p, p_adj_BH), SEC, paste0(nm, "_stats"))

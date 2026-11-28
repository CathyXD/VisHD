#!/usr/bin/env Rscript
# 10.4.1.aggregate_tumour_border.R   (run-once)
# Aggregates the per-sample cell-position tables from 10.3.SPIAT_tumour_border.R
# into cross-sample final_annotation composition per tumour-border Structure
# category (Inside [Inside+Internal.margin] / Peripheral [Border+External.margin] / Outside;
# Infiltrated.CoI [+Internal.margin.CoI] / Peripheral.CoI [External.margin.CoI] / Stromal.CoI), split by
# category_bin (CB vs DT).
#
# Reads:  ~/VisHD/10.3.tumour_border/per_sample_tables/<slide>_cell_position.csv
# Writes: ~/VisHD/10.4.tumour_border_aggregate/
#           combined_tables/all_samples_cell_position.csv
#           aggregate_barplots/persample_barplot.png (+.csv)
#           aggregate_barplots/average_barplot.png   (+.csv)
#           spatial_plots/all_samples_structure_spatial.png
#           structure_boxplots/structure_proportion_boxplot_{CoI_structures,Other_structures}.png (+paired Wilcoxon csv)
#           structure_boxplots/celltype_boxplot_{CoI_structures,Other_structures}.png (+csvs; cell_type rows x Structure cols)
#           structure_boxplots/normal_celltype_proportion_within_region_boxplot.png (+csvs)
#
#   Rscript 10.4.1.aggregate_tumour_border.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(pals)
})

out_dir    <- "~/VisHD/10.4.tumour_border_aggregate"
tbl_dir    <- file.path(out_dir, "combined_tables")
barplt_dir <- file.path(out_dir, "aggregate_barplots")
spatial_dir <- file.path(out_dir, "spatial_plots")
for (d in c(tbl_dir, barplt_dir, spatial_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

src_dir <- "~/VisHD/10.3.tumour_border/per_sample_tables"
paths   <- system("realpath ~/VisHD/LUT-245-*/", intern = TRUE)
samples <- basename(paths)

read_one <- function(s) {
  f <- file.path(src_dir, paste0(s, "_cell_position.csv"))
  if (!file.exists(f)) {
    message(s, ": no cell-position table found, skipping")
    return(NULL)
  }
  read.csv(f, stringsAsFactors = FALSE)
}

all_pos <- do.call(rbind, lapply(samples, read_one))

# Excluded from every comparison: LUT-245-10 CB, LUT-245-11 CB, LUT-245-17 DT
all_pos <- all_pos %>%
  filter(!(slide == "LUT-245-10" & category_bin == "CB"),
         !(slide == "LUT-245-11" & category_bin == "CB"),
         !(slide == "LUT-245-17" & category_bin == "DT"))

# Merge Inside / Internal.margin -> Inside and Border / External.margin -> Peripheral (tumour cells);
# Infiltrated.CoI / Internal.margin.CoI -> Infiltrated.CoI and External.margin.CoI -> Peripheral.CoI
# (normal cells of interest)
all_pos$Structure <- recode(all_pos$Structure,
  Internal.margin = "Inside", Border = "Peripheral", External.margin = "Peripheral",
  Internal.margin.CoI = "Infiltrated.CoI", External.margin.CoI = "Peripheral.CoI")

# module_anno colours derived generically from groupdeg names (mirrors
# 9.1/9.2/9.3/10.2): every pure single-module group keeps its own colour;
# a multi-module ("transitioning") combo only keeps its own colour if it
# makes up >10% of cells, otherwise it's collapsed into one "Transition" bucket.
# Tumour cells' final_annotation is "Tumour <module_anno>" (9.1.per_sample_
# tumour_normal.R: `fa[is.na(fa)] <- paste("Tumour", srt$module_anno[...])`),
# so combos/labels here must carry that "Tumour " prefix to match the data.
groupdeg_labs <- names(readRDS(paste0("~/VisHD/6.3.archetype_module_Jaccard/",
                           "clean_groupgene/groupgene_clean.Rds")))
multi_combos <- if (length(groupdeg_labs) > 1) {
  unlist(lapply(2:length(groupdeg_labs), function(k)
    combn(groupdeg_labs, k, FUN = function(x) paste(x, collapse = "/"))))
} else character(0)
multi_combos_full <- paste("Tumour", multi_combos)

total_n    <- sum(!is.na(all_pos$final_annotation))
combo_freq <- vapply(multi_combos_full, function(g)
  sum(all_pos$final_annotation == g, na.rm = TRUE) / total_n, numeric(1))
visible_multi_full  <- multi_combos_full[combo_freq > 0.10]
collapse_combo_full <- setdiff(multi_combos_full, visible_multi_full)
all_pos$final_annotation_detailed <- all_pos$final_annotation   # uncollapsed, used in Plot 5
all_pos$final_annotation[all_pos$final_annotation %in% collapse_combo_full] <- "Transition"

group_pal <- c(setNames("lightgrey", "Tumour Neg"),
               setNames(grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set2"))(length(groupdeg_labs)),
                        paste("Tumour", groupdeg_labs)),
               if (length(visible_multi_full) > 0)
                 setNames(grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Dark2"))(length(visible_multi_full)),
                          visible_multi_full)
               else character(0),
               Transition = "grey40")

write.csv(all_pos, file.path(tbl_dir, "all_samples_cell_position.csv"), row.names = FALSE)
cat("Combined table:", nrow(all_pos), "cells across", length(unique(all_pos$slide)), "samples\n")

cols = c("#8DD3C7","#FFFFB3","#BEBADA", "#FB8072", "#80B1D3", "#FDB462", "#B3DE69",
         "#FCCDE5", "#fd64b3", "#888787")
anno_pal <- setNames(cols[seq_along(unique(all_pos$cell_type))], unique(all_pos$cell_type))
anno_pal <- c(anno_pal, group_pal)

struct_lvls <- c("Inside",  "Infiltrated.CoI", "Peripheral", "Peripheral.CoI", "Stromal.CoI" ,  "Outside")
all_pos$Structure <- factor(all_pos$Structure,
                            levels = intersect(struct_lvls, unique(all_pos$Structure)))

# SPIAT's plot_cell_categories() default Structure palette
# (https://trigosteam.github.io/SPIAT/articles/tissue-structure.html)
struct_pal <- c("Inside" = "pink", "Infiltrated.CoI" = "purple",
                "Outside" = "yellow", "Stromal.CoI" = "orange",
                "Peripheral" = "lightgreen", "Peripheral.CoI" = "darkgreen")

comp <- all_pos %>%
  filter(!is.na(Structure), !is.na(final_annotation), !is.na(category_bin)) %>%
  count(slide, category_bin, Structure, final_annotation) %>%
  group_by(slide, category_bin, Structure) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()


fa_pal  <- c(group_pal, anno_pal)

# ── Plot 1: per-sample barplot, aggregated in one plot, faceted by category_bin ──
p1 <- ggplot(comp, aes(category_bin, prop, fill = final_annotation)) +
  geom_col(position = "fill") +
  facet_grid(Structure ~ slide) +
  scale_fill_manual(values = fa_pal, name = "final_annotation") +
  scale_y_continuous(labels = percent) +
  labs(y = "proportion", title = "Cell-type composition by tumour-border structure") +
  theme_bw(base_size = 15) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(barplt_dir, "persample_barplot.png"), p1,
       width = max(10, length(samples) * 1.5), height = 12, dpi = 200, limitsize = FALSE)
write.csv(comp, file.path(barplt_dir, "persample_barplot.csv"), row.names = FALSE)

# ── Plot 2: across-sample average barplot, faceted by category_bin ───────────────
avg <- comp %>%
  group_by(category_bin, Structure, final_annotation) %>%
  summarise(mean_prop = mean(prop), .groups = "drop")

p2 <- ggplot(avg, aes(category_bin, mean_prop, fill = final_annotation)) +
  geom_col(position = "stack") +
  facet_wrap(~ Structure) +
  scale_fill_manual(values = fa_pal, name = "final_annotation") +
  scale_y_continuous(labels = percent) +
  labs(y = "mean proportion across samples",
       title = "Mean cell-type composition by tumour-border structure") +
  theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(barplt_dir, "average_barplot.png"), p2,
       width = 10, height = 6, dpi = 150, limitsize = FALSE)
write.csv(avg, file.path(barplt_dir, "average_barplot.csv"), row.names = FALSE)

# ── Plot 3: aggregated spatial plot, all samples faceted, coloured by Structure ──
p3 <- ggplot(all_pos[!is.na(all_pos$Structure), ], aes(x, y, colour = Structure)) +
  geom_point(size = 0.15) +
  scale_y_reverse() +
  scale_colour_manual(values = struct_pal, drop = FALSE, name = "Structure") +
  facet_wrap(~ slide, scales = "free", ncol = 4) +
  theme_classic(base_size = 18) + theme(aspect.ratio = 1) +
  guides(colour = guide_legend(override.aes = list(size = 2)))
ggsave(file.path(spatial_dir, "all_samples_structure_spatial.png"), p3,
       width = 20, height = 10, dpi = 300, limitsize = FALSE)

# ── Plot 4: CB vs DT proportion of cells per Structure, paired by slide ──────────
# Two panels: *.CoI structures vs the rest. Paired Wilcoxon (signed-rank) per
# Structure across slides; lines connect each slide's CB and DT points.
box_dir <- file.path(out_dir, "structure_boxplots")
dir.create(box_dir, showWarnings = FALSE)

struct_prop <- all_pos %>%
  filter(!is.na(Structure), !is.na(category_bin)) %>%
  count(slide, category_bin, Structure, .drop = FALSE) %>%
  group_by(slide, category_bin) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  mutate(group = ifelse(grepl("\\.CoI$", Structure), "CoI structures", "Other structures"))

paired_p <- struct_prop %>%
  group_by(Structure, group) %>%
  group_modify(~ {
    w <- tidyr::pivot_wider(.x, id_cols = slide, names_from = category_bin, values_from = prop)
    w <- w[complete.cases(w[, c("CB", "DT")]), ]
    data.frame(n_pairs = nrow(w),
               p = if (nrow(w) >= 2) suppressWarnings(wilcox.test(w$CB, w$DT, paired = TRUE)$p.value) else NA_real_,
               y = max(.x$prop, na.rm = TRUE))
  }) %>%
  ungroup() %>%
  mutate(label = ifelse(is.na(p), "NA", paste0("p = ", signif(p, 2))))
write.csv(paired_p, file.path(box_dir, "structure_proportion_paired_wilcox.csv"), row.names = FALSE)
write.csv(struct_prop, file.path(box_dir, "structure_proportion_per_slide.csv"), row.names = FALSE)

box_plot <- function(grp) {
  d  <- filter(struct_prop, group == grp)
  pv <- filter(paired_p, group == grp)
  ggplot(d, aes(category_bin, prop)) +
    geom_boxplot(aes(fill = category_bin), outlier.shape = NA, alpha = 0.5, width = 0.6) +
    geom_line(aes(group = slide), colour = "grey40", linewidth = 0.4) +
    geom_point(size = 1.8) +
    geom_text(data = pv, aes(x = 1.5, y = y * 1.08, label = label), inherit.aes = FALSE, size = 3.5) +
    facet_wrap(~ Structure, scales = "free_y", nrow = 1) +
    scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.15))) +
    labs(x = NULL, y = "proportion of cells in sample", fill = NULL, title = grp,
         subtitle = "Paired Wilcoxon signed-rank test across slides (CB vs DT)") +
    theme_bw(base_size = 13) + theme(legend.position = "none")
}
for (grp in c("CoI structures", "Other structures")) {
  nf <- length(unique(filter(struct_prop, group == grp)$Structure))
  ggsave(file.path(box_dir, paste0("structure_proportion_boxplot_", gsub(" ", "_", grp), ".png")),
         box_plot(grp), width = max(4, 2.6 * nf), height = 4.5, dpi = 200, limitsize = FALSE)
}

# ── Plot 5: per cell_type (rows) x Structure (cols): proportion of the cells in
# that Structure (per slide, per CB/DT) that are each cell_type; paired Wilcoxon
# across slides. Slides with no cells in a Structure for a condition are dropped.
# Rows: cell_type in the *.CoI structures (non-tumour cells); in the other structures
# (tumour only) the detailed tumour identity, final_annotation (e.g. "Tumour AR").
ct_prop <- all_pos %>%
  filter(!is.na(Structure), !is.na(category_bin)) %>%
  mutate(group = ifelse(grepl("\\.CoI$", Structure), "CoI structures", "Other structures"),
         cell_type = ifelse(group == "CoI structures", cell_type, final_annotation_detailed)) %>%
  filter(!is.na(cell_type)) %>%
  mutate(cell_type = factor(cell_type)) %>%
  count(slide, category_bin, Structure, group, cell_type, .drop = FALSE) %>%
  group_by(slide, category_bin, Structure) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  filter(!is.nan(prop)) %>%
  # .drop = FALSE crosses both label sets; keep only labels observed in each group
  semi_join(distinct(filter(all_pos, !is.na(Structure)) %>%
                       mutate(group = ifelse(grepl("\\.CoI$", Structure), "CoI structures", "Other structures"),
                              cell_type = factor(ifelse(group == "CoI structures", cell_type, final_annotation_detailed))) %>%
                       filter(!is.na(cell_type)), group, cell_type),
            by = c("group", "cell_type"))

ct_p <-ct_prop %>%
  group_by(cell_type, Structure, group) %>%
  group_modify(~ {
    w <- tidyr::pivot_wider(.x, id_cols = slide, names_from = category_bin, values_from = prop)
    w <- w[complete.cases(w[, c("CB", "DT")]), ]
    data.frame(n_pairs = nrow(w),
               median_CB = median(w$CB), median_DT = median(w$DT),
               p = if (nrow(w) >= 2) suppressWarnings(wilcox.test(w$CB, w$DT, paired = TRUE)$p.value) else NA_real_)
  }) %>%
  ungroup() %>%
  mutate(label = ifelse(is.na(p), "NA", paste0("p = ", signif(p, 2))))
write.csv(ct_p, file.path(box_dir, "celltype_by_structure_paired_wilcox.csv"), row.names = FALSE)
write.csv(ct_prop, file.path(box_dir, "celltype_by_structure_per_slide.csv"), row.names = FALSE)

for (grp in c("CoI structures", "Other structures")) {
  d  <- filter(ct_prop, group == grp)
  pv <- filter(ct_p, group == grp) %>%
    left_join(d %>% group_by(cell_type) %>% summarise(y = max(prop), .groups = "drop"), by = "cell_type")
  nf <- length(unique(d$Structure)); nr <- length(unique(d$cell_type))
  pc <- ggplot(d, aes(category_bin, prop)) +
    geom_boxplot(aes(fill = category_bin), outlier.shape = NA, alpha = 0.5, width = 0.6) +
    geom_line(aes(group = slide), colour = "grey40", linewidth = 0.3) +
    geom_point(size = 1) +
    geom_text(data = pv, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE, size = 2.8) +
    facet_grid(cell_type ~ Structure, scales = "free_y") +
    scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.2))) +
    labs(x = NULL, y = "proportion of cells in structure", title = grp,
         subtitle = "Paired Wilcoxon signed-rank test across slides (CB vs DT)") +
    theme_bw(base_size = 11) + theme(legend.position = "none", strip.text.y = element_text(angle = 0))
  ggsave(file.path(box_dir, paste0("celltype_boxplot_", gsub(" ", "_", grp), ".png")),
         pc, width = max(4, 2.4 * nf), height = (if (nr > 15) 1.2 else 1.7) * nr, dpi = 200, limitsize = FALSE)
}

# ── Plot 6: signature positivity (DT-1+ ... DT-5+) per Structure, CB vs DT ──────
# A tumour cell's final_annotation_detailed lists the DT signatures it is positive
# for ("Tumour DT-1/DT-3/DT-5"; "Tumour Neg" = none). For each slide x CB/DT x
# Structure: % of tumour cells positive for each signature; paired Wilcoxon.
tum <- all_pos %>%
  filter(!is.na(Structure), !is.na(category_bin),
         grepl("^Tumour", final_annotation_detailed))
sigs <- sort(unique(unlist(regmatches(tum$final_annotation_detailed,
                                      gregexpr("DT-[0-9]+", tum$final_annotation_detailed)))))
pos_prop <- do.call(rbind, lapply(sigs, function(s) {
  tum %>%
    mutate(pos = grepl(paste0("\\b", s, "\\b"), final_annotation_detailed)) %>%
    group_by(slide, category_bin, Structure, .drop = FALSE) %>%
    summarise(n_tumour = n(), prop = mean(pos), .groups = "drop") %>%
    filter(n_tumour > 0) %>%
    mutate(signature = paste0(s, "+"))
}))
pos_p <- pos_prop %>%
  group_by(signature, Structure) %>%
  group_modify(~ {
    w <- tidyr::pivot_wider(.x, id_cols = slide, names_from = category_bin, values_from = prop)
    w <- w[complete.cases(w[, c("CB", "DT")]), ]
    data.frame(n_pairs = nrow(w), median_CB = median(w$CB), median_DT = median(w$DT),
               p = if (nrow(w) >= 2) suppressWarnings(wilcox.test(w$CB, w$DT, paired = TRUE)$p.value) else NA_real_)
  }) %>%
  ungroup() %>%
  mutate(label = ifelse(is.na(p), "NA", paste0("p = ", signif(p, 2))))
write.csv(pos_p, file.path(box_dir, "signature_positivity_paired_wilcox.csv"), row.names = FALSE)
write.csv(pos_prop, file.path(box_dir, "signature_positivity_per_slide.csv"), row.names = FALSE)

pos_lab <- pos_p %>%
  left_join(pos_prop %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")
pp <- ggplot(pos_prop, aes(category_bin, prop)) +
  geom_boxplot(aes(fill = category_bin), outlier.shape = NA, alpha = 0.5, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey40", linewidth = 0.3) +
  geom_point(size = 1) +
  geom_text(data = pos_lab, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE, size = 2.8) +
  facet_grid(signature ~ Structure, scales = "free_y") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = NULL, y = "% of tumour cells positive for signature",
       title = "Tumour signature positivity by structure",
       subtitle = "Paired Wilcoxon signed-rank test across slides (CB vs DT)") +
  theme_bw(base_size = 11) + theme(legend.position = "none", strip.text.y = element_text(angle = 0))
ggsave(file.path(box_dir, "signature_positivity_boxplot.png"), pp,
       width = max(4, 2.4 * length(unique(pos_prop$Structure))),
       height = 1.7 * length(sigs), dpi = 200, limitsize = FALSE)

# ── Plot 7: signature positivity compared BETWEEN structures (CB and DT collapsed) ──
# Per slide, % of tumour cells positive for each signature in each Structure,
# pooling CB and DT cells. Lines join each slide across structures; paired Wilcoxon
# for every Structure pair (BH-adjusted within signature, all pairs in the CSV);
# the plot labels only neighbouring structures.
tum$Structure <- droplevels(tum$Structure)
st_lvls <- levels(tum$Structure)
struct_pos <- do.call(rbind, lapply(sigs, function(s) {
  tum %>%
    mutate(pos = grepl(paste0("\\b", s, "\\b"), final_annotation_detailed)) %>%
    group_by(slide, Structure) %>%
    summarise(n_tumour = n(), prop = mean(pos), .groups = "drop") %>%
    mutate(signature = paste0(s, "+"))
}))

pair_tab <- do.call(rbind, lapply(unique(struct_pos$signature), function(sg) {
  w <- tidyr::pivot_wider(filter(struct_pos, signature == sg),
                          id_cols = slide, names_from = Structure, values_from = prop)
  do.call(rbind, lapply(combn(st_lvls, 2, simplify = FALSE), function(pr) {
    ok <- complete.cases(w[, pr])
    data.frame(signature = sg, structure_1 = pr[1], structure_2 = pr[2], n_pairs = sum(ok),
               p = if (sum(ok) >= 2) suppressWarnings(wilcox.test(w[[pr[1]]][ok], w[[pr[2]]][ok], paired = TRUE)$p.value) else NA_real_)
  }))
})) %>%
  group_by(signature) %>% mutate(p_adj_BH = p.adjust(p, method = "BH")) %>% ungroup()
write.csv(pair_tab, file.path(box_dir, "signature_positivity_between_structures_pairwise_wilcox.csv"), row.names = FALSE)
write.csv(struct_pos, file.path(box_dir, "signature_positivity_between_structures_per_slide.csv"), row.names = FALSE)

adj_lab <- pair_tab %>%
  filter(match(structure_2, st_lvls) - match(structure_1, st_lvls) == 1) %>%
  mutate(x = (match(structure_1, st_lvls) + match(structure_2, st_lvls)) / 2,
         label = ifelse(is.na(p_adj_BH), "NA", paste0("p.adj=", signif(p_adj_BH, 2)))) %>%
  left_join(struct_pos %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")

p7 <- ggplot(struct_pos, aes(Structure, prop)) +
  geom_boxplot(aes(fill = Structure), outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey50", linewidth = 0.3) +
  geom_point(size = 1.2) +
  geom_text(data = adj_lab, aes(x = x, y = y * 1.12, label = label), inherit.aes = FALSE, size = 2.6) +
  facet_grid(signature ~ ., scales = "free_y") +
  scale_fill_manual(values = struct_pal, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = NULL, y = "% of tumour cells positive for signature",
       title = "Tumour signature positivity across structures (CB + DT pooled)",
       subtitle = "Paired Wilcoxon between neighbouring structures across slides, BH-adjusted over all structure pairs") +
  theme_bw(base_size = 11) + theme(strip.text.y = element_text(angle = 0))
ggsave(file.path(box_dir, "signature_positivity_between_structures_boxplot.png"), p7,
       width = 2.2 * length(st_lvls) + 2, height = 2.2 * length(sigs), dpi = 200, limitsize = FALSE)

# ── Plot 7b: as Plot 7, but computed and tested separately within CB and DT ──────
struct_pos_cb <- do.call(rbind, lapply(sigs, function(s) {
  tum %>%
    mutate(pos = grepl(paste0("\\b", s, "\\b"), final_annotation_detailed)) %>%
    group_by(slide, category_bin, Structure) %>%
    summarise(n_tumour = n(), prop = mean(pos), .groups = "drop") %>%
    mutate(signature = paste0(s, "+"))
}))

pair_tab_cb <- do.call(rbind, lapply(unique(struct_pos_cb$signature), function(sg) {
  do.call(rbind, lapply(c("CB", "DT"), function(cb) {
    w <- tidyr::pivot_wider(filter(struct_pos_cb, signature == sg, category_bin == cb),
                            id_cols = slide, names_from = Structure, values_from = prop)
    do.call(rbind, lapply(combn(st_lvls, 2, simplify = FALSE), function(pr) {
      ok <- if (all(pr %in% names(w))) complete.cases(w[, pr]) else FALSE
      data.frame(signature = sg, category_bin = cb, structure_1 = pr[1], structure_2 = pr[2], n_pairs = sum(ok),
                 p = if (sum(ok) >= 2) suppressWarnings(wilcox.test(w[[pr[1]]][ok], w[[pr[2]]][ok], paired = TRUE)$p.value) else NA_real_)
    }))
  }))
})) %>%
  group_by(signature, category_bin) %>% mutate(p_adj_BH = p.adjust(p, method = "BH")) %>% ungroup()
write.csv(pair_tab_cb, file.path(box_dir, "signature_positivity_between_structures_by_CBDT_pairwise_wilcox.csv"), row.names = FALSE)
write.csv(struct_pos_cb, file.path(box_dir, "signature_positivity_between_structures_by_CBDT_per_slide.csv"), row.names = FALSE)

adj_lab_cb <- pair_tab_cb %>%
  filter(match(structure_2, st_lvls) - match(structure_1, st_lvls) == 1) %>%
  mutate(x = (match(structure_1, st_lvls) + match(structure_2, st_lvls)) / 2,
         label = ifelse(is.na(p_adj_BH), "NA", paste0("p.adj=", signif(p_adj_BH, 2)))) %>%
  left_join(struct_pos_cb %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")

p7b <- ggplot(struct_pos_cb, aes(Structure, prop)) +
  geom_boxplot(aes(fill = Structure), outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey50", linewidth = 0.3) +
  geom_point(size = 1.2) +
  geom_text(data = adj_lab_cb, aes(x = x, y = y * 1.12, label = label), inherit.aes = FALSE, size = 2.6) +
  facet_grid(signature ~ category_bin, scales = "free_y") +
  scale_fill_manual(values = struct_pal, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = NULL, y = "% of tumour cells positive for signature",
       title = "Tumour signature positivity across structures (CB vs DT)",
       subtitle = "Paired Wilcoxon between neighbouring structures across slides, BH-adjusted over all structure pairs") +
  theme_bw(base_size = 11) + theme(strip.text.y = element_text(angle = 0))
ggsave(file.path(box_dir, "signature_positivity_between_structures_by_CBDT_boxplot.png"), p7b,
       width = 4.4 * length(st_lvls) + 2, height = 2.2 * length(sigs), dpi = 200, limitsize = FALSE)

# ── Plot 8: normal cell-type composition compared BETWEEN the non-tumour (*.CoI)
# structures, computed and tested separately within CB and DT. Per slide, % of the cells in each CoI structure
# that are each cell_type; lines join each slide; paired Wilcoxon for every pair of
# CoI structures (BH-adjusted within cell type), neighbours labelled on the plot.
coi <- all_pos %>%
  filter(grepl("\\.CoI$", Structure), !is.na(cell_type)) %>%
  mutate(Structure = droplevels(Structure), cell_type = factor(cell_type))
coi_lvls <- levels(coi$Structure)
coi_prop <- coi %>%
  filter(!is.na(category_bin)) %>%
  count(slide, category_bin, Structure, cell_type, .drop = FALSE) %>%
  group_by(slide, category_bin, Structure) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  filter(!is.nan(prop), cell_type != "Tumour")

coi_pairs <- do.call(rbind, lapply(levels(droplevels(coi_prop$cell_type)), function(ct) {
  do.call(rbind, lapply(c("CB", "DT"), function(cb) {
    w <- tidyr::pivot_wider(filter(coi_prop, cell_type == ct, category_bin == cb),
                            id_cols = slide, names_from = Structure, values_from = prop)
    do.call(rbind, lapply(combn(coi_lvls, 2, simplify = FALSE), function(pr) {
      ok <- complete.cases(w[, pr])
      data.frame(cell_type = ct, category_bin = cb, structure_1 = pr[1], structure_2 = pr[2], n_pairs = sum(ok),
                 p = if (sum(ok) >= 2) suppressWarnings(wilcox.test(w[[pr[1]]][ok], w[[pr[2]]][ok], paired = TRUE)$p.value) else NA_real_)
    }))
  }))
})) %>%
  group_by(cell_type, category_bin) %>% mutate(p_adj_BH = p.adjust(p, method = "BH")) %>% ungroup()
write.csv(coi_pairs, file.path(box_dir, "celltype_proportion_between_CoI_structures_by_CBDT_pairwise_wilcox.csv"), row.names = FALSE)
write.csv(coi_prop, file.path(box_dir, "celltype_proportion_between_CoI_structures_by_CBDT_per_slide.csv"), row.names = FALSE)

coi_lab <- coi_pairs %>%
  filter(match(structure_2, coi_lvls) - match(structure_1, coi_lvls) == 1) %>%
  mutate(x = (match(structure_1, coi_lvls) + match(structure_2, coi_lvls)) / 2,
         label = ifelse(is.na(p_adj_BH), "NA", paste0("p.adj=", signif(p_adj_BH, 2)))) %>%
  left_join(coi_prop %>% group_by(cell_type) %>% summarise(y = max(prop), .groups = "drop"), by = "cell_type")

p8 <- ggplot(coi_prop, aes(Structure, prop)) +
  geom_boxplot(aes(fill = Structure), outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey50", linewidth = 0.3) +
  geom_point(size = 1.2) +
  geom_text(data = coi_lab, aes(x = x, y = y * 1.12, label = label), inherit.aes = FALSE, size = 2.6) +
  facet_grid(cell_type ~ category_bin, scales = "free_y") +
  scale_fill_manual(values = struct_pal, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.2))) +
  labs(x = NULL, y = "% of cells in the structure",
       title = "Normal cell-type proportion across non-tumour (*.CoI) structures (CB vs DT)",
       subtitle = "Paired Wilcoxon between neighbouring CoI structures across slides, BH-adjusted over all structure pairs") +
  theme_bw(base_size = 11) + theme(strip.text.y = element_text(angle = 0))
ggsave(file.path(box_dir, "celltype_proportion_between_CoI_structures_by_CBDT_boxplot.png"), p8,
       width = 4.8 * length(coi_lvls) + 2, height = 2.0 * nlevels(droplevels(coi_prop$cell_type)),
       dpi = 200, limitsize = FALSE)

# ── Plot 9: normal cell types compared WITHIN each region (CB and DT pooled) ─────
# Each tumour structure is paired with its normal (*.CoI) counterpart into one region:
# Inside = Inside + Infiltrated.CoI, Peripheral = Peripheral + Peripheral.CoI,
# Outside = Outside + Stromal.CoI. Per slide, % of ALL cells in the region (tumour +
# normal) that are each normal cell_type. Friedman test across cell types (blocked by slide).
region_map <- c(Inside = "Inside", Infiltrated.CoI = "Inside",
                Peripheral = "Peripheral", Peripheral.CoI = "Peripheral",
                Outside = "Outside", Stromal.CoI = "Outside")
reg <- all_pos %>%
  filter(!is.na(Structure), !is.na(cell_type)) %>%
  mutate(region = factor(region_map[as.character(Structure)], levels = c("Inside", "Peripheral", "Outside")),
         cell_type = factor(cell_type))
reg_prop <- reg %>%
  count(slide, region, cell_type, .drop = FALSE) %>%
  group_by(slide, region) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup() %>%
  filter(!is.nan(prop), cell_type != "Tumour") %>%
  mutate(cell_type = droplevels(cell_type))

reg_p <- reg_prop %>%
  group_by(region) %>%
  summarise(n_slides = n_distinct(slide),
            p = tryCatch(friedman.test(prop ~ cell_type | slide)$p.value, error = function(e) NA_real_),
            y = max(prop), .groups = "drop") %>%
  mutate(label = ifelse(is.na(p), "Friedman p = NA", paste0("Friedman p = ", signif(p, 2))))
write.csv(reg_prop, file.path(box_dir, "normal_celltype_proportion_within_region_per_slide.csv"), row.names = FALSE)
write.csv(reg_p, file.path(box_dir, "normal_celltype_proportion_within_region_friedman.csv"), row.names = FALSE)

p9 <- ggplot(reg_prop, aes(cell_type, prop)) +
  geom_boxplot(aes(fill = cell_type), outlier.shape = NA, alpha = 0.7, width = 0.6) +
  geom_point(size = 1.2, position = position_jitter(width = 0.15, height = 0, seed = 1)) +
  geom_text(data = reg_p, aes(x = (nlevels(reg_prop$cell_type) + 1) / 2, y = y * 1.1, label = label),
            inherit.aes = FALSE, size = 3.2) +
  facet_wrap(~ region, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = anno_pal, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = NULL, y = "% of all cells in region (tumour + normal)",
       title = "Normal cell-type proportion within each region (CB + DT pooled)",
       subtitle = "Inside = Inside + Infiltrated.CoI; Peripheral = Peripheral + Peripheral.CoI; Outside = Outside + Stromal.CoI") +
  theme_bw(base_size = 11) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(box_dir, "normal_celltype_proportion_within_region_boxplot.png"), p9,
       width = 0.6 * 3 * nlevels(reg_prop$cell_type) + 2, height = 5, dpi = 200, limitsize = FALSE)

cat("\n==================== 10.4.aggregate_tumour_border done ====================\n")

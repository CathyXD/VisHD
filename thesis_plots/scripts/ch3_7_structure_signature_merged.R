# thesis_plots/scripts/ch3_7_structure_signature_merged.R
# -----------------------------------------------------------------------------
# Purpose: Thesis Chapter 3, section 7 — merged tumour-signature / tumour-border figure:
#   (A) per DT-k+ signature: slide-averaged density of the signed distance of
#       signature-positive tumour cells to the tumour periphery (Pre vs Post curves,
#       symlog x; boxplots of the pooled distances below the baseline) with the
#       JSD / shift permutation statistics;
#   (B) % of tumour cells positive per structure (Inside / Peripheral / Outside),
#       within Pre and within Post, neighbour-structure BH q;
#   (C) Pre vs Post per structure, paired Wilcoxon p.
#
# Reproduces: 10.4.tumour_border_aggregate/distance_density_plot/tumour_signature_merged_figure.png
#             (10.4.2.distance_density_average.R; distances as in 10.4.1.distance_density_plot.R)
#
# The intermediate signed_distance_per_cell.csv written by 10.4.1 was lost in the
# scratch purge, and so were the per-sample 10.3 tables 10.4.1 reads the raw (pre-merge)
# Structure from. It is recomputed here exactly as in 10.4.1 (nearest Peripheral tumour
# cell within slide x Pre/Post, FNN k=1; sign from the raw Structure), taking the raw
# Structure from the 10.3 combined table. Density curves / boxplots are recomputed as in
# 10.4.2; the statistics (JSD, shift, permutation p) and all boxplot tests are read from
# the saved CSVs (not recomputed).
#
# Inputs:
#   ~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv
#   ~/VisHD/10.3.tumour_border/per_sample_tables/all_samples_cell_position.csv   (raw Structure)
#   ~/VisHD/10.4.tumour_border_aggregate/distance_density_plot/tumour_signature_distance_density_average_stats.csv
#   ~/VisHD/10.4.tumour_border_aggregate/structure_boxplots/
#       signature_positivity_between_structures_by_CBDT_per_slide.csv
#       signature_positivity_between_structures_by_CBDT_pairwise_wilcox.csv
#       signature_positivity_per_slide.csv, signature_positivity_paired_wilcox.csv
#
# Outputs (~/VisHD/thesis_plots/chapter 3/7/):
#   tumour_signature_distance_structure_merged.pdf   (18 x 9 cm, width x height)
#   source_data/tumour_signature_distance_structure_merged_density.csv   (A curves)
#   source_data/tumour_signature_distance_structure_merged_distance.csv  (A per-cell signed distances)
#   source_data/tumour_signature_distance_structure_merged_by_structure.csv (B data)
#   source_data/tumour_signature_distance_structure_merged_pre_post.csv     (C data)
#   source_data/tumour_signature_distance_structure_merged_stats.csv        (A+B+C tests)
#
# Run:
#   cd /scratch/pawsey1172/sweng/VisHD && sbatch --mem=40G --time=1:00:00 \
#     thesis_plots/run_thesis.slurm scripts/ch3_7_structure_signature_merged.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(dplyr); library(patchwork); library(FNN); library(scales) })

SEC <- "7"
out <- chapter_dir(SEC)
nm  <- "tumour_signature_distance_structure_merged"
agg <- path.expand("~/VisHD/10.4.tumour_border_aggregate")
box_dir <- file.path(agg, "structure_boxplots")

# ── signed distance (as 10.4.1) ──────────────────────────────────────────────
all_pos <- read.csv(file.path(agg, "combined_tables/all_samples_cell_position.csv"), stringsAsFactors = FALSE)
raw <- read.csv("~/VisHD/10.3.tumour_border/per_sample_tables/all_samples_cell_position.csv",
                stringsAsFactors = FALSE)[, c("slide", "cell", "Structure")]
names(raw)[3] <- "Structure_raw"
stopifnot(!anyDuplicated(raw[, c("slide", "cell")]))
all_pos <- left_join(all_pos, raw, by = c("slide", "cell")) %>%
  filter(!is.na(Structure), !is.na(category_bin))
message("cells without raw Structure: ", sum(is.na(all_pos$Structure_raw)))

inward  <- c("Inside", "Internal.margin", "Internal.margin.CoI", "Infiltrated.CoI")
outward <- c("Outside", "External.margin", "External.margin.CoI", "Stromal.CoI")
all_pos$sign <- ifelse(all_pos$Structure_raw %in% inward, 1, ifelse(all_pos$Structure_raw %in% outward, -1, 0))
all_pos$dist <- NA_real_
for (g in split(seq_len(nrow(all_pos)), list(all_pos$slide, all_pos$category_bin), drop = TRUE)) {
  d   <- all_pos[g, ]
  ref <- d$Structure == "Peripheral"
  if (sum(ref) == 0) next
  all_pos$dist[g] <- drop(get.knnx(as.matrix(d[ref, c("x", "y")]), as.matrix(d[, c("x", "y")]), k = 1)$nn.dist)
}
all_pos$signed_dist <- all_pos$dist * all_pos$sign
d <- filter(all_pos, !is.na(signed_dist))

# ── slide-averaged density curves (as 10.4.2 analyse()) ──────────────────────
min_cells <- 20; n_grid <- 512
tr <- scales::pseudo_log_trans(sigma = 100)
tum  <- filter(d, grepl("^Tumour", final_annotation_detailed))
sigs <- sort(unique(unlist(regmatches(tum$final_annotation_detailed,
                                      gregexpr("DT-[0-9]+", tum$final_annotation_detailed)))))
df <- do.call(rbind, lapply(sigs, function(s)
  tum[grepl(paste0("\\b", s, "\\b"), tum$final_annotation_detailed), ] %>% mutate(grp = paste0(s, "+"))))
df$tx <- tr$transform(df$signed_dist)
grid  <- seq(min(df$tx), max(df$tx), length.out = n_grid)
dx    <- diff(grid[1:2])
units <- df %>% group_by(grp, slide, category_bin) %>% filter(n() >= min_cells) %>%
  summarise(mass = list({ p <- density(tx, from = min(grid), to = max(grid), n = n_grid)$y; p / sum(p) }),
            n = n(), .groups = "drop") %>%
  group_by(grp) %>% filter(all(c("CB", "DT") %in% category_bin)) %>% ungroup()
df <- filter(df, grp %in% unique(units$grp))
curves <- units %>% group_by(grp, category_bin) %>%
  summarise(dens = list(Reduce(`+`, mass) / n() / dx), .groups = "drop") %>%
  rowwise() %>% reframe(grp, category_bin, x = tr$inverse(grid), dens = unlist(dens))

stats <- read.csv(file.path(agg, "distance_density_plot/tumour_signature_distance_density_average_stats.csv"),
                  stringsAsFactors = FALSE)

relab <- function(x) prepost(x)
cat_lv <- c("Pre", "Post")
curves <- mutate(curves, category = factor(relab(category_bin), cat_lv), grp = relab(grp))
df     <- mutate(df, category = factor(relab(category_bin), cat_lv), grp = relab(grp))
stats  <- mutate(stats, grp = relab(grp))

# ── (A) density + boxplots ───────────────────────────────────────────────────
fs <- 5 / .pt
ymax  <- max(curves$dens)
box_y <- c(Pre = -0.2, Post = -0.45) * ymax
lab_a <- stats %>% mutate(label = sprintf("JSD %.2f, p = %.2g\nshift %+.0f px, p = %.2g", JSD, p_JSD, shift, p_shift))
pA <- ggplot(curves, aes(x, dens, colour = category, fill = category)) +
  geom_area(alpha = 0.3, linewidth = 0.3, position = "identity") +
  geom_boxplot(data = mutate(df, ypos = box_y[as.character(category)]),
               aes(signed_dist, ypos, group = category, fill = category), inherit.aes = FALSE,
               orientation = "y", width = 0.18 * ymax, outlier.shape = NA, alpha = 0.7, linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30", linewidth = 0.25) +
  geom_text(data = lab_a, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.03, vjust = 1.1, size = fs, lineheight = 0.9) +
  facet_grid(grp ~ .) +
  scale_x_continuous(transform = tr, breaks = c(-1e4, -1e3, 0, 1e3), labels = label_comma(),
                     limits = range(df$signed_dist)) +
  scale_y_continuous(breaks = function(l) { b <- pretty(c(0, l[2])); b[b >= 0] },
                     limits = c(-0.6, 1.9) * ymax, expand = c(0, 0)) +
  scale_colour_manual(values = pal_category, name = NULL) +
  scale_fill_manual(values = pal_category, name = NULL) +
  labs(x = "Signed distance to periphery\n(px, symlog; + inside tumour)", y = "Mean density across slides")
pA <- thesis_style(pA) + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                               strip.text.y = element_blank(), strip.background.y = element_blank(),
                               panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3))

# ── (B) across structures, within Pre / Post ─────────────────────────────────
st3 <- c("Inside", "Peripheral", "Outside")
rd_csv <- function(f) read.csv(file.path(box_dir, f), stringsAsFactors = FALSE)
pct_brks <- function(l) { b <- pretty(l); b[b >= 0 & b <= 1 + 1e-9] }
pos_cb <- rd_csv("signature_positivity_between_structures_by_CBDT_per_slide.csv") %>%
  filter(Structure %in% st3) %>%
  mutate(Structure = factor(Structure, st3), signature = relab(signature),
         category = factor(relab(category_bin), cat_lv))
pair_cb_all <- rd_csv("signature_positivity_between_structures_by_CBDT_pairwise_wilcox.csv") %>%
  mutate(signature = relab(signature), category = factor(relab(category_bin), cat_lv))
pair_cb <- pair_cb_all %>%
  filter(match(structure_2, st3) - match(structure_1, st3) == 1) %>%
  mutate(x = (match(structure_1, st3) + match(structure_2, st3)) / 2,
         label = ifelse(is.na(p_adj_BH), "NA", paste0("q=", signif(p_adj_BH, 2)))) %>%
  left_join(pos_cb %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")
pB <- ggplot(pos_cb, aes(Structure, prop)) +
  geom_boxplot(aes(fill = Structure), outlier.shape = NA, alpha = 0.8, width = 0.6, linewidth = 0.25) +
  geom_line(aes(group = slide), colour = "grey50", linewidth = 0.2) +
  geom_point(size = 0.5, stroke = 0) +
  geom_text(data = pair_cb, aes(x = x, y = y * 1.12, label = label), inherit.aes = FALSE, size = 4.5 / .pt) +
  facet_grid(signature ~ category, scales = "free_y") +
  scale_fill_manual(values = pal_structure, guide = "none") +
  scale_y_continuous(labels = percent, breaks = pct_brks, expand = expansion(mult = c(0.02, 0.22))) +
  labs(x = NULL, y = "Tumour cells positive for signature (%)")
pB <- rasterise_points(thesis_style(pB) + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                                                strip.text.y = element_blank(), strip.background.y = element_blank()))

# ── (C) Pre vs Post within each structure ────────────────────────────────────
pos_prop <- rd_csv("signature_positivity_per_slide.csv") %>% filter(Structure %in% st3) %>%
  mutate(Structure = factor(Structure, st3), signature = relab(signature),
         category = factor(relab(category_bin), cat_lv))
pos_p <- rd_csv("signature_positivity_paired_wilcox.csv") %>% filter(Structure %in% st3) %>%
  mutate(Structure = factor(Structure, st3), signature = relab(signature)) %>%
  left_join(pos_prop %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")
pC <- ggplot(pos_prop, aes(category, prop)) +
  geom_boxplot(aes(fill = category), outlier.shape = NA, alpha = 0.8, width = 0.6, linewidth = 0.25) +
  geom_line(aes(group = slide), colour = "grey40", linewidth = 0.2) +
  geom_point(size = 0.5, stroke = 0) +
  geom_text(data = pos_p, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE, size = fs) +
  facet_grid(signature ~ Structure, scales = "free_y") +
  scale_fill_manual(values = pal_category, guide = "none") +
  scale_y_continuous(labels = percent, breaks = pct_brks, expand = expansion(mult = c(0.02, 0.22))) +
  labs(x = NULL, y = NULL)
pC <- rasterise_points(thesis_style(pC) + theme(strip.text.y = element_text(angle = 0, size = 6)))

fig <- (pA | pB | pC) + plot_layout(widths = c(1.1, 2.4, 2.7), guides = "collect") &
  theme(legend.position = "bottom")
save_thesis(fig, file.path(out, paste0(nm, ".pdf")), width = 18, height = 9)

# ── source data ──────────────────────────────────────────────────────────────
save_source(transmute(curves, signature = grp, category, signed_distance_px = x, mean_density = dens),
            SEC, paste0(nm, "_density"))
save_source(transmute(df, slide, category, cell, signature = grp, Structure, Structure_raw, signed_dist),
            SEC, paste0(nm, "_distance"))
save_source(transmute(pos_cb, slide, category, Structure, signature, n_tumour, prop), SEC, paste0(nm, "_by_structure"))
save_source(transmute(pos_prop, slide, category, Structure, signature, n_tumour, prop), SEC, paste0(nm, "_pre_post"))
st_out <- bind_rows(
  transmute(stats, panel = "A", signature = grp, comparison = "Pre vs Post distance distribution",
            test = "slide-label permutation (JSD; shift = W+ - W-)", n_Pre = n_CB_slides, n_Post = n_DT_slides,
            JSD, shift_px = shift, p = p_JSD, p_shift, p_adj_BH = p_JSD_adj, p_shift_adj),
  transmute(pair_cb_all, panel = "B", signature, category = as.character(category),
            comparison = paste(structure_1, "vs", structure_2),
            test = "paired Wilcoxon across slides; BH within signature x category", n_pairs, p, p_adj_BH),
  transmute(pos_p, panel = "C", signature, comparison = paste("Pre vs Post in", Structure),
            test = "paired Wilcoxon signed-rank", n_pairs, p))
save_source(st_out, SEC, paste0(nm, "_stats"))

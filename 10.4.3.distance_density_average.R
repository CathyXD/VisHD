#!/usr/bin/env Rscript
# 10.4.3.distance_density_average.R   (run-once, after 10.4.2.distance_density_plot.R)
# Improved version of {tumour_signature,normal_celltype}_distance_density_split.png:
# instead of one panel per slide, the per-slide densities are averaged across slides
# into a single CB and a single DT curve per DT-k+ module / normal cell type
# (each slide x category weighted equally).
#   top:    mean density per category (symlog axis, as in 10.4.1)
#   bottom: boxplot of signed distance per category (all cells pooled)
# Stats per module / cell type, CB vs DT (computed on the slide-averaged distributions):
#   JSD  = Jensen-Shannon divergence (log2, 0-1) of the mean densities on the symlog grid
#   W1   = Wasserstein-1 distance (pixels) between the mean distributions
#   W+ / W- = parts of W1 where DT quantiles lie right / left of CB quantiles;
#   shift = W+ - W- (pixels): > 0 DT shifted right (towards tumour interior),
#                             < 0 DT shifted left (towards / beyond periphery)
#   p-values: permutation of CB/DT labels across slide x category units
#             (exact enumeration when <= n_perm combinations)
#
# Reads:  ~/VisHD/10.4.tumour_border_aggregate/distance_density_plot/signed_distance_per_cell.csv
# Writes: ~/VisHD/10.4.tumour_border_aggregate/distance_density_plot/
#           {tumour_signature,normal_celltype}_distance_density_average.png
#           {tumour_signature,normal_celltype}_distance_density_average_stats.csv
#           tumour_signature_merged_figure.png  (5x1 density | positivity by structure x CB/DT | CB vs DT; 18x15)
#
#   Rscript 10.4.3.distance_density_average.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(1)
out_dir  <- "~/VisHD/10.4.tumour_border_aggregate/distance_density_plot"
min_cells <- 20     # minimum cells for a slide x category density
n_grid    <- 512
n_perm    <- 5000
cat_cols  <- c(CB = "#F8766D", DT = "#00BFC4")
brks      <- c(-1e4, -3e3, -1e3, -300, -100, 0, 100, 300, 1e3, 3e3, 1e4)
tr        <- scales::pseudo_log_trans(sigma = 100)

d <- read.csv(file.path(out_dir, "signed_distance_per_cell.csv"), stringsAsFactors = FALSE)

jsd <- function(p, q) {
  m <- (p + q) / 2
  kl <- function(a, b) sum(ifelse(a > 0, a * log2(a / b), 0))
  (kl(p, m) + kl(q, m)) / 2
}
u <- (1:999) / 1000

# df: one row per cell (x group), group column "grp"; writes png + stats csv under prefix
analyse <- function(df, title, prefix, vertical = FALSE) {
  df$tx <- tr$transform(df$signed_dist)
  grid  <- seq(min(df$tx), max(df$tx), length.out = n_grid)
  dx    <- diff(grid[1:2])
  qfun  <- function(p) tr$inverse(approx(cumsum(p), grid, xout = u, ties = "ordered", rule = 2)$y)
  group_stats <- function(M, is_dt) {
    p_cb  <- rowMeans(M[, !is_dt, drop = FALSE]); p_dt <- rowMeans(M[, is_dt, drop = FALSE])
    delta <- qfun(p_dt) - qfun(p_cb)
    c(JSD = jsd(p_cb, p_dt), W1 = mean(abs(delta)), W_pos = mean(pmax(delta, 0)),
      W_neg = mean(pmax(-delta, 0)), shift = mean(delta))
  }

  # per slide x category x group probability mass on the common symlog grid
  units <- df %>% group_by(grp, slide, category_bin) %>% filter(n() >= min_cells) %>%
    summarise(mass = list({ p <- density(tx, from = min(grid), to = max(grid), n = n_grid)$y; p / sum(p) }),
              n = n(), .groups = "drop") %>%
    group_by(grp) %>% filter(all(c("CB", "DT") %in% category_bin)) %>% ungroup()
  grps <- sort(unique(units$grp))
  df   <- filter(df, grp %in% grps)

  stats <- do.call(rbind, lapply(grps, function(g) {
    us    <- filter(units, grp == g)
    M     <- do.call(cbind, us$mass)
    is_dt <- us$category_bin == "DT"
    obs   <- group_stats(M, is_dt)
    n_dt  <- sum(is_dt); n_u <- length(is_dt)
    perms <- if (choose(n_u, n_dt) <= n_perm) combn(n_u, n_dt, simplify = FALSE)
             else replicate(n_perm, sample(n_u, n_dt), simplify = FALSE)
    null  <- t(sapply(perms, function(idx) group_stats(M, seq_len(n_u) %in% idx)[c("JSD", "shift")]))
    data.frame(grp = g, n_CB_slides = sum(!is_dt), n_DT_slides = n_dt,
               n_CB_cells = sum(us$n[!is_dt]), n_DT_cells = sum(us$n[is_dt]),
               t(obs),
               p_JSD   = mean(null[, "JSD"] >= obs["JSD"] - 1e-12),
               p_shift = mean(abs(null[, "shift"]) >= abs(obs["shift"]) - 1e-12),
               n_perm  = length(perms),
               direction = ifelse(obs["shift"] > 0, "DT right (inward)", "DT left (outward)"),
               row.names = NULL)
  }))
  stats$p_JSD_adj   <- p.adjust(stats$p_JSD, "BH")
  stats$p_shift_adj <- p.adjust(stats$p_shift, "BH")
  write.csv(stats, file.path(out_dir, paste0(prefix, "_distance_density_average_stats.csv")), row.names = FALSE)
  print(stats)

  # mean density curves (per unit of symlog x)
  curves <- units %>% group_by(grp, category_bin) %>%
    summarise(dens = list(Reduce(`+`, mass) / n() / dx), .groups = "drop") %>%
    rowwise() %>% reframe(grp, category_bin, x = tr$inverse(grid), dens = unlist(dens))

  res <- list(curves = curves, df = df, stats = stats)
  if (vertical) {
    ggsave(file.path(out_dir, paste0(prefix, "_distance_density_average.png")), plot_vertical(res, title),
           width = 6, height = 2.4 * length(grps) + 1.5, dpi = 200, limitsize = FALSE)
    return(invisible(res))
  }

  lab <- stats %>% mutate(label = sprintf("JSD = %.3f (p = %.3g)\nW1 = %.0f px\nshift = %+.0f px (p = %.3g)\n%s",
                                          JSD, p_JSD, W1, shift, p_shift, direction))

  x_scale <- scale_x_continuous(transform = tr, breaks = brks, limits = range(df$signed_dist))
  base_th <- theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank())

  p_dens <- ggplot(curves, aes(x, dens, colour = category_bin, fill = category_bin)) +
    geom_area(alpha = 0.3, linewidth = 0.5, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_text(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.05, vjust = 1.1, size = 2.8, lineheight = 0.9) +
    facet_grid(. ~ grp) + x_scale +
    scale_y_continuous(expand = expansion(mult = c(0, 0.45))) +
    scale_colour_manual(values = cat_cols) + scale_fill_manual(values = cat_cols) +
    labs(x = NULL, y = "mean density across slides", colour = NULL, fill = NULL, title = title) +
    base_th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  p_box <- ggplot(df, aes(signed_dist, category_bin, fill = category_bin)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.7) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    facet_grid(. ~ grp) + x_scale +
    scale_y_discrete(limits = rev(names(cat_cols))) +
    scale_fill_manual(values = cat_cols, guide = "none") +
    labs(x = "signed distance to nearest Peripheral tumour cell (pixels, symlog; + inside tumour, - outside)",
         y = NULL) +
    base_th + theme(strip.text = element_blank())

  ggsave(file.path(out_dir, paste0(prefix, "_distance_density_average.png")),
         p_dens / p_box + plot_layout(heights = c(3, 1), guides = "collect"),
         width = 3.2 * length(grps) + 1.5, height = 6, dpi = 200, limitsize = FALSE)
  invisible(res)
}

# groups as rows (n x 1); CB/DT boxplots drawn below each density's baseline
plot_vertical <- function(res, title, base = 11) {
  ymax  <- max(res$curves$dens)
  box_y <- c(CB = -0.2, DT = -0.45) * ymax
  lab   <- res$stats %>% mutate(label = sprintf("JSD %.2f, p=%.2g\nshift %+.0f px, p=%.2g",
                                                JSD, p_JSD, shift, p_shift))
  ggplot(res$curves, aes(x, dens, colour = category_bin, fill = category_bin)) +
    geom_area(alpha = 0.3, linewidth = 0.5, position = "identity") +
    geom_boxplot(data = mutate(res$df, ypos = box_y[category_bin]),
                 aes(signed_dist, ypos, group = category_bin, fill = category_bin), inherit.aes = FALSE,
                 orientation = "y", width = 0.18 * ymax, outlier.shape = NA, alpha = 0.7) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_label(data = lab, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
               hjust = 0, vjust = 1, size = 0.2 * base, lineheight = 0.9,
               label.size = 0, fill = alpha("white", 0.8)) +
    facet_grid(grp ~ .) +
    scale_x_continuous(transform = tr, breaks = c(-1e4, -1e3, 0, 1e3),
                       limits = range(res$df$signed_dist)) +
    scale_y_continuous(breaks = function(l) pretty(c(0, l[2]))[pretty(c(0, l[2])) >= 0],
                       limits = c(-0.6, 1.45) * ymax, expand = c(0, 0)) +
    scale_colour_manual(values = cat_cols) + scale_fill_manual(values = cat_cols) +
    labs(x = "signed distance to periphery\n(px, symlog; + inside tumour)", y = "mean density across slides",
         colour = NULL, fill = NULL, title = title) +
    theme_bw(base_size = base) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.minor = element_blank(),
          strip.text.y = element_text(angle = 0))
}

# ── Tumour: one row per (cell, DT-k+ signature), as in 10.4.1 ──
tum  <- filter(d, grepl("^Tumour", final_annotation_detailed))
sigs <- sort(unique(unlist(regmatches(tum$final_annotation_detailed,
                                      gregexpr("DT-[0-9]+", tum$final_annotation_detailed)))))
tum_long <- do.call(rbind, lapply(sigs, function(s)
  tum[grepl(paste0("\\b", s, "\\b"), tum$final_annotation_detailed), ] %>%
    mutate(grp = paste0(s, "+"))))
tum_res <- analyse(tum_long, "Tumour signature-positive cells:\ndistance to tumour periphery (slide-averaged)",
                   "tumour_signature", vertical = TRUE)

# ── Merged figure: distance density (5x1) | positivity across structures by CB/DT
#    (5x2) | positivity CB vs DT by structure (5x3); widths = number of facet columns.
#    Panels b and c are redrawn from the 10.4.1.aggregate_tumour_border.R csvs. ──
box_dir    <- "~/VisHD/10.4.tumour_border_aggregate/structure_boxplots"
struct_pal <- c(Inside = "pink", Peripheral = "lightgreen", Outside = "yellow")
st_lvls    <- names(struct_pal)
fs         <- 18
lab_size   <- 0.2 * fs
rd_csv <- function(f) read.csv(file.path(box_dir, f), stringsAsFactors = FALSE) %>%
  filter(Structure %in% st_lvls) %>% mutate(Structure = factor(Structure, st_lvls))

pos_cb   <- rd_csv("signature_positivity_between_structures_by_CBDT_per_slide.csv")
pair_cb  <- read.csv(file.path(box_dir, "signature_positivity_between_structures_by_CBDT_pairwise_wilcox.csv"),
                     stringsAsFactors = FALSE) %>%
  filter(match(structure_2, st_lvls) - match(structure_1, st_lvls) == 1) %>%
  mutate(x = (match(structure_1, st_lvls) + match(structure_2, st_lvls)) / 2,
         label = ifelse(is.na(p_adj_BH), "NA", paste0("q=", signif(p_adj_BH, 2)))) %>%
  left_join(pos_cb %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")
pos_prop <- rd_csv("signature_positivity_per_slide.csv")
pos_p    <- rd_csv("signature_positivity_paired_wilcox.csv") %>%
  left_join(pos_prop %>% group_by(signature) %>% summarise(y = max(prop), .groups = "drop"), by = "signature")

box_th <- theme_bw(base_size = fs) + theme(strip.text.y = element_text(angle = 0))
pA <- plot_vertical(tum_res, "Distance to periphery", base = fs) +
  theme(strip.text.y = element_blank(), strip.background.y = element_blank())
pB <- ggplot(pos_cb, aes(Structure, prop)) +
  geom_boxplot(aes(fill = Structure), outlier.shape = NA, alpha = 0.6, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey50", linewidth = 0.3) +
  geom_point(size = 1.5) +
  geom_text(data = pair_cb, aes(x = x, y = y * 1.12, label = label), inherit.aes = FALSE, size = lab_size) +
  facet_grid(signature ~ category_bin, scales = "free_y") +
  scale_fill_manual(values = struct_pal, guide = "none") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0.02, 0.22))) +
  labs(x = NULL, y = "% of tumour cells positive for signature",
       title = "Across structures (BH q)") +
  box_th + theme(axis.text.x = element_text(angle = 45, hjust = 1),
                 strip.text.y = element_blank(), strip.background.y = element_blank())
pC <- ggplot(pos_prop, aes(category_bin, prop)) +
  geom_boxplot(aes(fill = category_bin), outlier.shape = NA, alpha = 0.5, width = 0.6) +
  geom_line(aes(group = slide), colour = "grey40", linewidth = 0.3) +
  geom_point(size = 1.5) +
  geom_text(data = pos_p, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE, size = lab_size) +
  facet_grid(signature ~ Structure, scales = "free_y") +
  scale_fill_manual(values = cat_cols, guide = "none") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0.02, 0.22))) +
  labs(x = NULL, y = NULL, title = "CB vs DT (paired Wilcoxon)") +
  box_th

ggsave(file.path(out_dir, "tumour_signature_merged_figure.png"),
       (pA | pB | pC) + plot_layout(widths = c(1, 2, 3), guides = "collect") & theme(legend.position = "bottom"),
       width = 18, height = 15, dpi = 300)

# ── Normal: one group per cell type ──
nor <- filter(d, cell_type != "Tumour", !is.na(cell_type)) %>% mutate(grp = cell_type)
analyse(nor, "Normal cell types: distance to tumour periphery (slide-averaged CB vs DT)",
        "normal_celltype")

cat("\n==================== 10.4.2.distance_density_average done ====================\n")

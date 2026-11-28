#!/usr/bin/env Rscript
# 10.8.minimum_distance_test.R   (run-once, after 10.4.1.aggregate_tumour_border.R)
# Directional nearest-neighbour distance between cell types, per slide x CB/DT:
# for every "from" normal cell type A and "to" cell type B (normal types + Tumour,
# all tumour cells labelled "Tumour"), the mean over A cells of the distance to the
# nearest B cell (A = B: nearest other cell of the same type). A pair is computed in
# a slide x CB/DT unit only if both A and B have >= min_cells cells there.
# CB vs DT per pair: Wilcoxon rank-sum across slide x CB/DT units (CB-only / DT-only
# slides included), BH-adjusted over all pairs; paired signed-rank on slides with
# both CB and DT is reported alongside as a sensitivity check.
# Slide exclusions (LUT-245-10 CB, -11 CB, -17 DT) are inherited from the 10.4 table.
#
# Reads:  ~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv
# Writes: ~/VisHD/10.8.minimum_distance_test/
#           min_distance_per_slide.csv     (slide, category_bin, from, to, n_from, n_to, mean_min_dist_um)
#           min_distance_wilcox.csv        (per pair: n, medians, p, p_adj_BH, paired p)
#           min_distance_significant_boxplot.png
#
#   Rscript 10.8.minimum_distance_test.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(FNN)
})

UM_PER_PX <- 0.29     # approximate; same as 10.1.Statial.R / 10.7.1.export_cells_spicyR.R
min_cells <- 20
out_dir   <- "~/VisHD/10.8.minimum_distance_test"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat_cols  <- c(CB = "#F8766D", DT = "#00BFC4")

cells <- read.csv("~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv",
                  stringsAsFactors = FALSE) %>%
  filter(!is.na(cell_type), !is.na(category_bin)) %>%
  mutate(cell_type = ifelse(grepl("^Tumour", cell_type), "Tumour", cell_type),
         x = x * UM_PER_PX, y = y * UM_PER_PX)

normal_types <- sort(setdiff(unique(cells$cell_type), "Tumour"))
to_types     <- c(normal_types, "Tumour")

# ── per slide x CB/DT mean minimum distance for every from -> to pair ──
dist_tab <- do.call(rbind, lapply(split(cells, list(cells$slide, cells$category_bin), drop = TRUE), function(d) {
  xy <- split(as.data.frame(d[, c("x", "y")]), d$cell_type)
  n  <- vapply(xy, nrow, integer(1))
  do.call(rbind, lapply(intersect(normal_types, names(n)[n >= min_cells]), function(a) {
    do.call(rbind, lapply(intersect(to_types, names(n)[n >= min_cells]), function(b) {
      nn <- if (a == b) get.knn(as.matrix(xy[[a]]), k = 1)$nn.dist[, 1]
            else get.knnx(as.matrix(xy[[b]]), as.matrix(xy[[a]]), k = 1)$nn.dist[, 1]
      data.frame(slide = d$slide[1], category_bin = d$category_bin[1], from = a, to = b,
                 n_from = n[[a]], n_to = n[[b]], mean_min_dist_um = mean(nn))
    }))
  }))
}))
dist_tab$pair <- paste(dist_tab$from, "→", dist_tab$to)
write.csv(dist_tab, file.path(out_dir, "min_distance_per_slide.csv"), row.names = FALSE)

# ── CB vs DT per pair ──
res <- dist_tab %>% group_by(pair, from, to) %>%
  group_modify(~ {
    cb <- .x$mean_min_dist_um[.x$category_bin == "CB"]
    dt <- .x$mean_min_dist_um[.x$category_bin == "DT"]
    w  <- tidyr::pivot_wider(.x, id_cols = slide, names_from = category_bin, values_from = mean_min_dist_um)
    w  <- if (all(c("CB", "DT") %in% names(w))) w[complete.cases(w[, c("CB", "DT")]), ] else w[0, ]
    data.frame(n_CB = length(cb), n_DT = length(dt), median_CB = median(cb), median_DT = median(dt),
               log2FC_DT_vs_CB = log2(median(dt) / median(cb)),
               p = if (length(cb) >= 2 && length(dt) >= 2) wilcox.test(dt, cb, exact = TRUE)$p.value else NA_real_,
               n_pairs = nrow(w),
               p_paired = if (nrow(w) >= 2) wilcox.test(w$DT, w$CB, paired = TRUE, exact = TRUE)$p.value else NA_real_)
  }) %>% ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, "BH"), p_paired_adj_BH = p.adjust(p_paired, "BH")) %>%
  arrange(p)
write.csv(res, file.path(out_dir, "min_distance_wilcox.csv"), row.names = FALSE)
print(as.data.frame(res), digits = 3)

# ── boxplots of BH-significant pairs (fallback: nominal p < 0.05, flagged in title) ──
sig <- filter(res, p_adj_BH < 0.05)
ttl <- "CB vs DT mean minimum distance, BH-adjusted Wilcoxon q < 0.05"
if (nrow(sig) == 0) {
  sig <- filter(res, p < 0.05)
  ttl <- "No pair reaches BH q < 0.05; showing nominal p < 0.05"
}
if (nrow(sig) > 0) {
  pd  <- filter(dist_tab, pair %in% sig$pair) %>% mutate(pair = factor(pair, sig$pair))
  lab <- sig %>% mutate(pair = factor(pair, sig$pair),
                        label = sprintf("p = %.2g\nq = %.2g", p, p_adj_BH)) %>%
    left_join(pd %>% group_by(pair) %>% summarise(y = max(mean_min_dist_um), .groups = "drop"), by = "pair")
  nc <- min(5, nrow(sig))
  pb <- ggplot(pd, aes(category_bin, mean_min_dist_um)) +
    geom_boxplot(aes(fill = category_bin), outlier.shape = NA, alpha = 0.6, width = 0.6) +
    geom_line(aes(group = slide), colour = "grey50", linewidth = 0.3) +
    geom_point(size = 1.8) +
    geom_text(data = lab, aes(x = 1.5, y = y * 1.12, label = label), inherit.aes = FALSE,
              size = 3.5, lineheight = 0.9) +
    facet_wrap(~ pair, scales = "free_y", ncol = nc) +
    scale_fill_manual(values = cat_cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
    labs(x = NULL, y = "mean minimum distance (µm)", title = ttl,
         subtitle = sprintf("per slide x CB/DT; >= %d cells per cell type; Wilcoxon rank-sum, lines join slides", min_cells)) +
    theme_bw(base_size = 13)
  ggsave(file.path(out_dir, "min_distance_significant_boxplot.png"), pb,
         width = 2.8 * nc + 0.5, height = 3.2 * ceiling(nrow(sig) / nc) + 1, dpi = 200, limitsize = FALSE)
}
cat("\n", nrow(filter(res, p_adj_BH < 0.05)), "pairs with BH q < 0.05 of", nrow(res), "\n")

cat("\n==================== 10.8.minimum_distance_test done ====================\n")

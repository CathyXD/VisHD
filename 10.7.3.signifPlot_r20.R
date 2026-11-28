#!/usr/bin/env Rscript
# 10.7.3.signifPlot_r20.R   (run after 10.7.2.spicyR_test.R in modes detailed, DT-1..5, DT-1neg..5neg)
# Two clipped spicyR::signifPlot at r = 20 µm, drawn from the filtered tables (fdr = FALSE, raw p):
#   1. normal -> normal cell types only (9x9), from detailed/
#   2. all signatures aggregated: normal cell types -> tumour populations
#      Tumour DT-1+..DT-5+ and DT-1-..DT-5- (9x10), from DT-k/ and DT-kneg/
# Outputs: ~/VisHD/10.7.spicyR_test/signifPlot_r20/{normal_to_normal_r20.png,normal_to_tumour_signatures_r20.png}
#
#   Rscript 10.7.3.signifPlot_r20.R      (R >= 4.6 image, same as 10.7.2.spicyR_test.R)

.libPaths(c("~/R_Library/4.6", .libPaths()))
suppressPackageStartupMessages(library(ggplot2))

base_dir <- "~/VisHD/10.7.spicyR_test"
out_dir  <- file.path(base_dir, "signifPlot_r20")
dir.create(out_dir, showWarnings = FALSE)
rr <- 20
brk <- c(-0.5, 0.5, 0.1)
exclude_slides <- c("LUT-245-10", "LUT-245-11", "LUT-245-17")

read_tab <- function(mode) {
  f <- file.path(base_dir, mode, "tables", paste0("spicy_filtered_r", rr, ".csv"))
  tab <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(tab) <- tab$pair
  tab
}

# Cell types with >= 50 cells in the retained slides (same filter as before)
cells <- readRDS(file.path(base_dir, "cells_table.rds"))
cells <- cells[!is.na(cells$cellType) & !is.na(cells$condition) & cells$cellType != "Removed" &
                 !cells$subject %in% exclude_slides, ]
ct <- table(cells$cellType)
normal_types <- sort(setdiff(names(ct), grep("^Tumour", names(ct), value = TRUE)))
normal_types <- normal_types[ct[normal_types] >= 50]
rm(cells)
cat("Normal types (", length(normal_types), "):", paste(normal_types, collapse = ", "), "\n")

# signifPlot-style half-disc bubble plot drawn directly from the filtered tables:
# left half = CB excess (excess_ref), right half = DT excess (excess_comp), colour = localisation
# (red attraction / blue avoidance) clipped to brk; radius ~ sqrt(-log10 raw p); ring = raw p < 0.05.
half_disc <- function(x, y, r, side, id, n = 30) {
  ang <- if (side == "CB") seq(pi / 2, 3 * pi / 2, length.out = n) else seq(-pi / 2, pi / 2, length.out = n)
  data.frame(px = x + r * cos(ang), py = y + r * sin(ang), id = id)
}
draw <- function(tab, rows, cols, file, w, h) {
  tab <- tab[tab$from %in% rows & tab$to %in% cols, ]
  tab$x <- match(tab$to, cols)
  tab$y <- match(tab$from, rev(rows))
  tab$r <- 0.12 + 0.33 * sqrt(pmin(-log10(tab$p_value), 3) / 3)
  clip <- function(v) pmax(pmin(v, brk[2]), brk[1])
  polys <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    t <- tab[i, ]
    rbind(cbind(half_disc(t$x, t$y, t$r, "CB", paste0(i, "CB")), val = clip(t$excess_ref)),
          cbind(half_disc(t$x, t$y, t$r, "DT", paste0(i, "DT")), val = clip(t$excess_comp)))
  }))
  sig <- tab[tab$p_value < 0.05, ]
  rings <- if (nrow(sig)) do.call(rbind, lapply(seq_len(nrow(sig)), function(i)
    rbind(half_disc(sig$x[i], sig$y[i], sig$r[i], "CB", paste0("ring", i), 60),
          half_disc(sig$x[i], sig$y[i], sig$r[i], "DT", paste0("ring", i), 60)))) else NULL
  g <- ggplot() +
    geom_polygon(data = polys, aes(px, py, group = id, fill = val), colour = NA) +
    scale_fill_gradient2(low = "#4575B4", mid = "white", high = "#D73027", midpoint = 0,
                         limits = brk[1:2], name = "Localisation\n(left = CB,\nright = DT)") +
    scale_x_continuous(breaks = seq_along(cols), labels = cols, expand = c(0.03, 0.03)) +
    scale_y_continuous(breaks = seq_along(rows), labels = rev(rows), expand = c(0.03, 0.03)) +
    coord_fixed() + labs(x = "to (centre)", y = "from (neighbour)",
                         caption = "Size ~ -log10(p); black ring: raw p < 0.05") +
    theme_classic() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  if (!is.null(rings))
    g <- g + geom_polygon(data = rings, aes(px, py, group = id), fill = NA, colour = "black", linewidth = 0.5)
  ggsave(file, g, width = w, height = h, dpi = 150)
}

# 1. normal -> normal
det <- read_tab("detailed")
nn  <- det[det$from %in% normal_types & det$to %in% normal_types, ]
cat("normal->normal pairs:", nrow(nn), "\n")
draw(nn, normal_types, normal_types, file.path(out_dir, "normal_to_normal_r20.png"), 7, 6.5)

# 2. normal -> tumour signature populations, aggregated over the 10 runs
tum_levels <- as.vector(rbind(paste0("Tumour DT-", 1:5, "+"), paste0("Tumour DT-", 1:5, "-")))
agg <- do.call(rbind, lapply(c(paste0("DT-", 1:5), paste0("DT-", 1:5, "neg")), function(m) {
  t <- read_tab(m); t <- t[t$from %in% normal_types & t$to %in% tum_levels, ]
  common <- c("from", "to", "excess_ref", "excess_comp", "excess_difference", "p_value", "p_adj", "pair")
  t[, intersect(common, colnames(t))]
}))
rownames(agg) <- agg$pair
write.csv(agg, file.path(out_dir, "normal_to_tumour_signatures_r20.csv"), row.names = FALSE)
cat("normal->tumour pairs:", nrow(agg), "\n")
draw(agg, normal_types, tum_levels, file.path(out_dir, "normal_to_tumour_signatures_r20.png"), 9, 7)
cat("done ->", out_dir, "\n")

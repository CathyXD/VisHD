# thesis_plots/scripts/ch3_7_spicy_signifplot.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 7 — spicyR co-localisation overview (signifPlot
#           style) at r = 20 and 30 µm, "collapsed" mode (all tumour labels
#           pooled into "Tumour"; 5 slides, 10/11/17 excluded). Each disc = one
#           from (neighbour) -> to (centre) pair: left half = Pre excess
#           (excess_ref), right half = Post excess (excess_comp), colour clipped
#           to [-0.5, 0.5] (red attraction / blue avoidance), radius ~ -log10
#           raw p, black ring = raw p < 0.05.
#
# Reproduces : 10.7.spicyR_test/collapsed/plots/passing_pairs/signifPlot_passing_r20.png
#              10.7.spicyR_test/collapsed/plots/passing_pairs/signifPlot_passing_r30.png
#              (10.7.2.spicyR_test.R, spicyR::signifPlot(fdr = FALSE, breaks = c(-0.5, 0.5, 0.1))).
#              NOTE: despite the "passing" name, the original plot shows the
#              UNFILTERED all-slide fit (all 100 pairs; its rings match
#              spicy_unfiltered_r<r>.csv, not the 8-row filtered table), so the
#              unfiltered tables are used here. Disc radius formula follows
#              10.7.3.signifPlot_r20.R.
#
# Input   : ~/VisHD/10.7.spicyR_test/collapsed/tables/spicy_unfiltered_r20.csv
#           ~/VisHD/10.7.spicyR_test/collapsed/tables/spicy_unfiltered_r30.csv
#
# Output  : ~/VisHD/thesis_plots/chapter 3/7/
#             spicy_signifplot_r20_celltype_colocalisation.pdf   (10 x 6 cm, width x height)
#           ~/VisHD/thesis_plots/chapter 3/supplementary/ (no guide size)
#             spicy_signifplot_r30_celltype_colocalisation.pdf   (10 x 9.5 cm)
#           <section>/source_data/
#             spicy_signifplot_r20_celltype_colocalisation.csv
#             spicy_signifplot_r30_celltype_colocalisation.csv
#             (from, to, excess Pre/Post, difference, p, FDR per pair)
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=8G --time=0:20:00 thesis_plots/run_thesis.slurm scripts/ch3_7_spicy_signifplot.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")

sec <- "7"
out <- chapter_dir(sec)
brk <- c(-0.5, 0.5)

half_disc <- function(x, y, r, side, id, n = 40) {
  ang <- if (side == "Pre") seq(pi / 2, 3 * pi / 2, length.out = n) else seq(-pi / 2, pi / 2, length.out = n)
  data.frame(px = x + r * cos(ang), py = y + r * sin(ang), id = id)
}
rad  <- function(p) 0.12 + 0.33 * sqrt(pmin(-log10(p), 3) / 3)
clip <- function(v) pmax(pmin(v, brk[2]), brk[1])

for (rr in c(20, 30)) {
  tab <- read.csv(path.expand(sprintf("~/VisHD/10.7.spicyR_test/collapsed/tables/spicy_unfiltered_r%d.csv", rr)),
                  stringsAsFactors = FALSE, check.names = FALSE)
  tab$from <- relabel_celltype(tab$from); tab$to <- relabel_celltype(tab$to)
  types <- sort(unique(c(tab$from, tab$to)))
  types <- c(setdiff(types, "Tumour"), "Tumour")
  n <- length(types)
  tab$x <- match(tab$to, types)
  tab$y <- match(tab$from, types)
  tab$r <- rad(tab$p_value)

  polys <- do.call(rbind, lapply(seq_len(nrow(tab)), function(i) {
    t <- tab[i, ]
    rbind(cbind(half_disc(t$x, t$y, t$r, "Pre",  paste0(i, "a")), val = clip(t$excess_ref)),
          cbind(half_disc(t$x, t$y, t$r, "Post", paste0(i, "b")), val = clip(t$excess_comp)))
  }))
  sig <- tab[!is.na(tab$p_value) & tab$p_value < 0.05, ]
  rings <- do.call(rbind, lapply(seq_len(nrow(sig)), function(i) {
    a <- seq(0, 2 * pi, length.out = 80)
    data.frame(px = sig$x[i] + sig$r[i] * cos(a), py = sig$y[i] + sig$r[i] * sin(a), id = i)
  }))

  # In-plot key (exact disc sizes), right of the grid: Pre/Post halves + p-value sizes
  kx <- n + 1.6
  kp <- c(0.5, 0.05, 0.005)
  ky <- n - c(2.9, 3.8, 4.8)
  key_sz <- do.call(rbind, lapply(seq_along(kp), function(i) {
    a <- seq(0, 2 * pi, length.out = 60)
    data.frame(px = kx + rad(kp[i]) * cos(a), py = ky[i] + rad(kp[i]) * sin(a), id = i)
  }))
  key_cond <- rbind(half_disc(kx, n - 0.9, 0.35, "Pre",  "kpre"),
                    half_disc(kx, n - 0.9, 0.35, "Post", "kpost"))
  key_txt <- data.frame(
    x = c(kx - 0.8, kx - 0.45, kx + 0.45, kx - 0.8, rep(kx + 0.55, 3), kx - 0.8),
    y = c(n - 0.1, n - 0.9, n - 0.9, n - 1.9, ky, n - 5.8),
    hjust = c(0, 1, 0, 0, 0, 0, 0, 0),
    label = c("Condition", "Pre", "Post", "Raw p-value", paste0("p = ", kp), "Ring: p < 0.05"))

  g <- ggplot() +
    geom_polygon(data = polys, aes(px, py, group = id, fill = val), colour = NA) +
    geom_polygon(data = rings, aes(px, py, group = id), fill = NA, colour = "black", linewidth = 0.3) +
    geom_polygon(data = key_sz, aes(px, py, group = id), fill = "grey40", colour = NA) +
    geom_polygon(data = key_cond, aes(px, py, group = id), fill = "grey40", colour = "white", linewidth = 0.3) +
    geom_text(data = key_txt, aes(x, y, label = label, hjust = hjust), size = 5 / .pt) +
    scale_fill_gradient2(low = pal_diverging[["low"]], mid = pal_diverging[["mid"]],
                         high = pal_diverging[["high"]], midpoint = 0, limits = brk,
                         breaks = c(-0.4, 0, 0.4), labels = c("-0.4\navoidance", "0", "0.4\nattraction"),
                         name = "Localisation") +
    scale_x_continuous(breaks = seq_len(n), labels = types, expand = expansion(add = 0.5)) +
    scale_y_continuous(breaks = seq_len(n), labels = types, expand = expansion(add = 0.5)) +
    coord_fixed(xlim = c(0.5, n + 0.5), ylim = c(0.5, n + 0.5), clip = "off") +
    labs(x = "To (centre)", y = "From (neighbour)") +
    theme_thesis() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.margin = margin(4, 60, 4, 4),
          legend.position = "bottom", legend.title = element_text(size = 6, vjust = 0.8),
          legend.key.height = unit(0.2, "cm"), legend.key.width = unit(0.8, "cm"))

  name <- sprintf("spicy_signifplot_r%d_celltype_colocalisation", rr)
  # guide: signifPlot_passing_r20 6 x 10 (h x w); r30 has no size -> supplementary
  sec_out <- if (rr == 20) sec else "supplementary"
  if (rr == 20) save_thesis(g, file.path(out, paste0(name, ".pdf")), width = 10, height = 6)
  else          save_thesis(g, file.path(chapter_dir(sec_out), paste0(name, ".pdf")), width = 10, height = 9.5)
  save_source(data.frame(r_um = rr, from = tab$from, to = tab$to,
                         excess_pre = tab$excess_ref, excess_post = tab$excess_comp,
                         excess_difference_post_minus_pre = tab$excess_difference,
                         p_value = tab$p_value, p_adj = tab$p_adj), sec_out, name)
}

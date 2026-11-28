#!/usr/bin/env Rscript
# 10.7.4.merge_spicyBoxPlot.R   (run-once, after 10.7.2.spicyR_test.R DT-1 .. DT-5)
# Redraws the spicyBoxPlots for normal cell type -> "Tumour DT-k+" pairs with raw
# p < p_cut as one ggplot, faceted with ggh4x::facet_nested_wrap (outer strip = DT-k+
# signature, inner strip = normal cell type). Per cell type x signature only the radius
# with the lowest raw p is shown; every passing radius is listed in the selection csv.
# The spicy fits are not saved, so per-slide pairwise-association values are taken from
# <DT-k>/tables/spaghetti_top_r<r>.csv (same qualifying-slide fit as the spicyBoxPlot);
# each panel is annotated with r, FDR, raw p and delta.
#
# Reads:  ~/VisHD/10.7.spicyR_test/DT-<k>/tables/spicy_filtered_all_radii.csv
#         ~/VisHD/10.7.spicyR_test/DT-<k>/tables/spaghetti_top_r<r>.csv
# Writes: ~/VisHD/10.7.spicyR_test/merged_spicyBoxPlot/
#           spicyBoxPlot_DTpos_merged.png
#           selected_pairs.csv        (all raw-p-passing radii; shown = panel in the figure)
#
#   Rscript 10.7.4.merge_spicyBoxPlot.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggh4x, lib.loc = "~/R_Library/4.5")
})

p_cut    <- 0.05
base_dir <- "~/VisHD/10.7.spicyR_test"
out_dir  <- file.path(base_dir, "merged_spicyBoxPlot")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sel <- do.call(rbind, lapply(paste0("DT-", 1:5), function(m) {
  read.csv(file.path(base_dir, m, "tables", "spicy_filtered_all_radii.csv"), stringsAsFactors = FALSE) %>%
    filter(to == paste0("Tumour ", m, "+"), !grepl("^Tumour", from), !is.na(p_value), p_value < p_cut) %>%
    transmute(signature = paste0(m, "+"), from, to, r, p_value, p_adj, excess_difference, n_valid_slides,
              csv = file.path(base_dir, m, "tables", paste0("spaghetti_top_r", r, ".csv")))
})) %>%
  group_by(signature, from) %>% mutate(shown = p_value == min(p_value)) %>% ungroup() %>%
  arrange(signature, from, p_value)
stopifnot(all(file.exists(sel$csv[sel$shown])))
write.csv(sel, file.path(out_dir, "selected_pairs.csv"), row.names = FALSE)

panels <- filter(sel, shown)
print(as.data.frame(panels[, c("signature", "from", "r", "p_value", "p_adj", "excess_difference")]), digits = 3)
# Per-slide values for each shown panel; pair key matches 10.7.2.spicyR_test.R (from__to)
vals <- do.call(rbind, lapply(seq_len(nrow(panels)), function(i) {
  pp <- panels[i, ]
  read.csv(pp$csv, stringsAsFactors = FALSE) %>%
    filter(pair == paste0(pp$from, "__", pp$to), !is.na(value)) %>%
    transmute(signature = pp$signature, from = pp$from, slide = subject,
              condition = factor(condition, levels = c("CB", "DT")), value)
}))
stopifnot(nrow(distinct(vals, signature, from)) == nrow(panels))

lvl_from <- names(sort(table(panels$from), decreasing = TRUE))   # most hits first
lvl_sig  <- sort(unique(panels$signature))
fix <- function(d) mutate(d, signature = factor(paste("Tumour", signature), levels = paste("Tumour", lvl_sig)),
                             from = factor(from, levels = lvl_from))
vals   <- fix(vals)
annot  <- fix(panels) %>%
  mutate(label = sprintf("r = %d \u00b5m\nFDR = %.3g | p = %.3g\n\u0394 = %+.3f", r, p_adj, p_value, excess_difference))

p <- ggplot(vals, aes(condition, value)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, fill = "grey92") +
  geom_line(aes(group = slide, colour = slide), alpha = 0.6) +   # connect CB -> DT of the same slide
  geom_point(aes(colour = slide), size = 2) +
  geom_text(data = annot, aes(x = 1.5, y = Inf, label = label), inherit.aes = FALSE,
            vjust = 1.2, size = 2.8, lineheight = 0.9, colour = "firebrick") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.45))) +
  facet_nested_wrap(~ signature + from, scales = "free_y", ncol = 3,   # 1+2 | 3 | 3 panels: no signature split across rows
                    nest_line = element_line(colour = "grey40")) +
  labs(title = sprintf("spicyR: normal cell type \u2192 Tumour DT-k+\n(raw p < %g; lowest-p radius per panel)", p_cut),
       x = NULL, y = "spicyR pairwise association (per slide)", colour = "Slide") +
  theme_bw(base_size = 18) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"))
ggsave(file.path(out_dir, "spicyBoxPlot_DTpos_merged.png"), p, width = 10, height = 7, dpi = 200)

cat("\n==================== 10.7.3.merge_spicyBoxPlot done ====================\n")

#!/usr/bin/env Rscript
# 6.4.2.1.redraw_top3_pathways_1x5.R   (run-once)
# Redraws only top_pathways_top3_per_module_pos.png as a 1x5 figure from the cached
# top3_pathways_per_module_pos.csv (no 6.4.2 re-run). Mirrors the plot code in 6.4.2.merged_module_aggregate.R.
#
# Reads:  ~/VisHD/6.4.merged_module_analysis/pathway_enrichment/top3_pathways_per_module_pos.csv
# Writes: ~/VisHD/6.4.merged_module_analysis/pathway_enrichment/top_pathways_top3_per_module_pos.png

suppressPackageStartupMessages({library(tidyverse)})
path_dir <- path.expand("~/VisHD/6.4.merged_module_analysis/pathway_enrichment")
top3 <- read_csv(file.path(path_dir, "top3_pathways_per_module_pos.csv"), show_col_types = FALSE)
top_n_summary <- 3
d_top <- top3 %>%
  group_by(signature) %>%
  arrange(desc(n_recur), desc(mean_NES), .by_group = TRUE) %>%
  mutate(ID_wrap = str_wrap(gsub("_", " ", ID), width = 25),
         plot_id = paste(signature, ID_wrap, sep = "||")) %>%
  ungroup() %>%
  mutate(plot_id = factor(plot_id, levels = rev(plot_id)))
n_sig_top <- dplyr::n_distinct(d_top$signature)
p_top <- ggplot(d_top, aes(plot_id, mean_NES, fill = geneset)) +
  geom_col() +
  geom_text(aes(label = n_recur), hjust = -0.2, size = 8) +
  coord_flip() +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  scale_x_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = NULL, y = "Average NES score", fill = "gene set",
       title = sprintf("Top %d recurrent enriched pathways\nper module (pos vs neg)", top_n_summary)) +
  theme_bw(base_size = 24) +
  theme(strip.text = element_text(face = "bold"))
ggsave(file.path(path_dir, "top_pathways_top3_per_module_pos.png"), p_top,
       width = n_sig_top * 6, height = 5.5, dpi = 150, limitsize = FALSE)
cat("Done.\n")

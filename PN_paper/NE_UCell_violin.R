#!/usr/bin/env Rscript
# PN_paper/NE_UCell_violin.R   (run-once)
# NE UCell score (sig_NE from signature_check.R) on tumour-only cells (tumour/tumour_srt.qs2),
# Pre (CB*) vs Post (DT) violins per patient, 1 x 8 panels. UCell on the SpaNorm assay
# (slot "data"), as in 9.1. Two-sided Wilcoxon rank-sum per patient, BH over 8 patients.
# Outputs (PN_paper/pseudobulk/): NE_UCell_violin_Pre_vs_Post.pdf,
#   NE_UCell_violin_source.csv (per cell), NE_UCell_violin_stats.csv
#
#   Rscript ~/VisHD/PN_paper/NE_UCell_violin.R

suppressPackageStartupMessages({
  library(qs2)
  library(Seurat)
  library(UCell, lib.loc = "~/R_Library/4.5")
  library(dplyr)
  library(ggplot2)
})

base_dir <- path.expand("~/VisHD")
out_dir  <- file.path(base_dir, "PN_paper/pseudobulk")
samples  <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
              "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")

# sig_NE + apply_alias, taken from signature_check.R as the pseudobulk scripts do
src <- readLines(file.path(base_dir, "PN_paper/signature_check.R"))
eval(parse(text = src[grep("^tis_T", src):(grep("^sig_TIS", src) - 1)]))

scores <- bind_rows(lapply(samples, function(s) {
  srt <- qs_read(file.path(base_dir, s, "tumour/tumour_srt.qs2"))
  DefaultAssay(srt) <- "SpaNorm"
  genes <- intersect(apply_alias(sig_NE, rownames(srt)), rownames(srt))
  message(s, ": ", ncol(srt), " tumour cells, NE ", length(genes), "/", length(sig_NE), " genes")
  srt <- AddModuleScore_UCell(srt, features = list(NE = genes), slot = "data")
  tibble(sample = s, category = srt$category, NE_UCell = srt$NE_UCell)
})) %>%
  mutate(status  = factor(ifelse(grepl("^CB", category), "Pre", "Post"), levels = c("Pre", "Post")),
         patient = factor(sub("LUT-245-", "", sample), levels = sub("LUT-245-", "", samples)))
write.csv(scores, file.path(out_dir, "NE_UCell_violin_source.csv"), row.names = FALSE)

stats <- scores %>% group_by(patient) %>%
  summarise(n_pre = sum(status == "Pre"), n_post = sum(status == "Post"),
            median_pre = median(NE_UCell[status == "Pre"]),
            median_post = median(NE_UCell[status == "Post"]),
            p = if (n_pre > 0 && n_post > 0)
                  wilcox.test(NE_UCell[status == "Post"], NE_UCell[status == "Pre"])$p.value
                else NA_real_,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         label = ifelse(is.na(p_adj), "",
                 ifelse(p_adj < 1e-300, "padj < 1e-300",
                        paste0("padj = ", formatC(signif(p_adj, 2), format = "g", digits = 2)))))
write.csv(stats, file.path(out_dir, "NE_UCell_violin_stats.csv"), row.names = FALSE)
print(as.data.frame(stats), digits = 3)

ytop <- max(scores$NE_UCell)
theme_small <- theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "none",
        plot.margin = margin(2, 2, 2, 2))
p <- ggplot(scores, aes(status, NE_UCell, fill = status)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.25, colour = "grey30") +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.25, fill = "white", colour = "grey25") +
  geom_text(data = stats, aes(x = 1.5, y = ytop * 1.08, label = label), size = 1.6,
            inherit.aes = FALSE) +
  scale_fill_manual(values = c(Pre = "#93d6f3", Post = "#fa87e5")) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  facet_wrap(~ patient, nrow = 1, labeller = labeller(patient = function(x) paste("Patient", x))) +
  labs(x = NULL, y = "NE UCell score") + theme_small
ggsave(file.path(out_dir, "NE_UCell_violin_Pre_vs_Post.pdf"), p, width = 18 / 2.54, height = 4 / 2.54)

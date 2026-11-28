#!/usr/bin/env Rscript
# PN_paper/regulon_UCell_spatial.R   (run-once)
# ATF3(+) and FOS(+) regulon UCell scores (regulon_signatures.R) on tumour-only cells
# (tumour/tumour_srt.qs2), UCell on the SpaNorm assay (slot "data") as in NE_UCell_violin.R.
#   regulon_UCell_violin_Pre_vs_Post.pdf   2 x 8 violins (regulon x patient), Pre (CB*) vs Post (DT),
#                                          two-sided Wilcoxon rank-sum, BH over 8 patients per regulon
#   regulon_UCell_spatial/<sample>.png     ImageFeaturePlot of both regulons, colour scale shared
#                                          across slides (0 to the 99th percentile over all cells)
# Source data: regulon_UCell_source.csv (per cell), regulon_UCell_stats.csv
#
#   Rscript ~/VisHD/PN_paper/regulon_UCell_spatial.R

suppressPackageStartupMessages({
  library(qs2)
  library(Seurat)
  library(UCell, lib.loc = "~/R_Library/4.5")
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

base_dir <- path.expand("~/VisHD")
out_dir  <- file.path(base_dir, "PN_paper/pseudobulk")
img_dir  <- file.path(out_dir, "regulon_UCell_spatial")
dir.create(img_dir, showWarnings = FALSE, recursive = TRUE)
samples  <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
              "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")

# apply_alias from signature_check.R, regulons from regulon_signatures.R
src <- readLines(file.path(base_dir, "PN_paper/signature_check.R"))
eval(parse(text = src[grep("^tis_T", src):(grep("^sig_TIS", src) - 1)]))
source(file.path(base_dir, "PN_paper/regulon_signatures.R"))
regs <- list(ATF3_regulon = sig_ATF3, FOS_regulon = sig_FOS)
score_cols <- paste0(names(regs), "_UCell")

score_sample <- function(srt, s) {
  DefaultAssay(srt) <- "SpaNorm"
  feats <- lapply(regs, function(g) intersect(apply_alias(g, rownames(srt)), rownames(srt)))
  message(s, ": ", ncol(srt), " tumour cells | ",
          paste(sprintf("%s %d/%d genes", names(regs), lengths(feats), lengths(regs)), collapse = ", "))
  AddModuleScore_UCell(srt, features = feats, slot = "data")
}

# ---- pass 1: score, per-cell table --------------------------------------------
scores <- bind_rows(lapply(samples, function(s) {
  srt <- score_sample(qs_read(file.path(base_dir, s, "tumour/tumour_srt.qs2")), s)
  tibble(sample = s, cell = colnames(srt), category = srt$category, !!!srt@meta.data[score_cols])
})) %>%
  mutate(status  = factor(ifelse(grepl("^CB", category), "Pre", "Post"), levels = c("Pre", "Post")),
         patient = factor(sub("LUT-245-", "", sample), levels = sub("LUT-245-", "", samples)))
write.csv(scores, file.path(out_dir, "regulon_UCell_source.csv"), row.names = FALSE)

long <- scores %>%
  pivot_longer(all_of(score_cols), names_to = "regulon", values_to = "score") %>%
  mutate(regulon = factor(sub("_regulon_UCell", "(+)", regulon), levels = c("ATF3(+)", "FOS(+)")))

stats <- long %>% group_by(regulon, patient) %>%
  summarise(n_pre = sum(status == "Pre"), n_post = sum(status == "Post"),
            median_pre = median(score[status == "Pre"]),
            median_post = median(score[status == "Post"]),
            p = if (n_pre > 0 && n_post > 0)
                  wilcox.test(score[status == "Post"], score[status == "Pre"])$p.value
                else NA_real_,
            .groups = "drop_last") %>%
  mutate(p_adj = p.adjust(p, method = "BH")) %>%   # BH over the 8 patients, per regulon
  ungroup() %>%
  mutate(label = ifelse(is.na(p_adj), "",
                 ifelse(p_adj < 1e-300, "padj < 1e-300",
                        paste0("padj = ", formatC(signif(p_adj, 2), format = "g", digits = 2)))))
write.csv(stats, file.path(out_dir, "regulon_UCell_stats.csv"), row.names = FALSE)
print(as.data.frame(stats), digits = 3)

# ---- violins ----------------------------------------------------------------------
ytop <- long %>% group_by(regulon) %>% summarise(y = max(score) * 1.08, .groups = "drop")
theme_small <- theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.position = "none",
        plot.margin = margin(2, 2, 2, 2))
p <- ggplot(long, aes(status, score, fill = status)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.25, colour = "grey30") +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.25, fill = "white", colour = "grey25") +
  geom_text(data = left_join(stats, ytop, by = "regulon"), aes(x = 1.5, y = y, label = label),
            size = 1.6, inherit.aes = FALSE) +
  scale_fill_manual(values = c(Pre = "#93d6f3", Post = "#fa87e5")) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  facet_grid(regulon ~ patient, scales = "free_y",
             labeller = labeller(patient = function(x) paste("Patient", x))) +
  labs(x = NULL, y = "Regulon UCell score") + theme_small
ggsave(file.path(out_dir, "regulon_UCell_violin_Pre_vs_Post.pdf"), p, width = 18 / 2.54, height = 7 / 2.54)

# ---- pass 2: ImageFeaturePlot per slide, shared colour limits --------------------
lims <- sapply(score_cols, function(cc) c(0, quantile(scores[[cc]], 0.99)), simplify = FALSE)
for (s in samples) {
  srt <- qs_read(file.path(base_dir, s, "tumour/tumour_srt.qs2"))
  sc  <- filter(scores, sample == s)
  stopifnot(identical(sc$cell, colnames(srt)))
  srt@meta.data[score_cols] <- as.data.frame(sc[score_cols])
  plots <- lapply(score_cols, function(cc) {
    ImageFeaturePlot(srt, features = cc, size = 0.3) +
      scale_fill_viridis_c(limits = lims[[cc]], oob = scales::squish, name = "UCell") +
      scale_colour_viridis_c(limits = lims[[cc]], oob = scales::squish, guide = "none") +
      ggtitle(paste(s, sub("_regulon_UCell", "(+) regulon", cc)))
  })
  ggsave(file.path(img_dir, paste0(s, ".png")), patchwork::wrap_plots(plots, ncol = 2),
         width = 12, height = 6, dpi = 300)
  rm(srt); gc()
}
message("Done: ", out_dir)

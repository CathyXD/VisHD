#!/usr/bin/env Rscript
# PN_paper/pseudobulk_signature_boxplots.R   (run-once)
# Two 9 x 3 cm boxplots of the pseudobulk NE / AD / TIS signature scores (all cells), scored
# exactly as pseudobulk_signature.R (mean z of log-CPM), points coloured by the Gaussian-mixture
# TIS cluster from pseudobulk_TIS_heatmap.R (run that first):
#   signature_Pre_vs_Post.pdf      redraw of pseudobulk_signature.pdf page 1 (paired by slide,
#                                  paired t-test as in the original), CB -> Pre, DT -> Post
#   signature_by_TIS_cluster.pdf   x / fill = TIS cluster, pairwise Wilcoxon rank-sum p-values
# Source data: signature_boxplot_source.csv, signature_boxplot_stats.csv
#
#   Rscript ~/VisHD/PN_paper/pseudobulk_signature_boxplots.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

pb_dir <- path.expand("~/VisHD/PN_paper/pseudobulk")

# Signatures and alias helper, taken from signature_check.R as pseudobulk_signature.R does
src <- readLines(path.expand("~/VisHD/PN_paper/signature_check.R"))
eval(parse(text = src[grep("^tis_T", src):(grep("^sig_TIS", src) - 1)]))
sig_TIS <- c("PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "CCL5", "CXCL9",
             "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3",
             "CD274", "PDCD1LG2", "CD276", "HLA-E", "CD8A", "NKG7")
sig_AD  <- c("AR", "FOLH1", "KLK2", "KLK3", "KLK4", "TMPRSS2", "NKX3-1", "HOXB13", "TRPM8")
sigs <- list(NE = sig_NE, AD = sig_AD, TIS = sig_TIS)

pb <- readRDS(file.path(pb_dir, "pseudobulk_counts.rds"))
lcpm <- log2(t(t(pb$counts) / colSums(pb$counts)) * 1e6 + 1)
z <- t(scale(t(lcpm[rowSums(lcpm) > 0, ])))
scores <- as.data.frame(pb$meta)
for (s in names(sigs)) {
  used <- intersect(apply_alias(sigs[[s]], rownames(pb$counts)), rownames(z))
  message(s, ": ", length(used), "/", length(sigs[[s]]), " genes")
  scores[[s]] <- colMeans(z[used, scores$id, drop = FALSE])
}

# TIS cluster from the heatmap script (same TIS score, Mclust G = 3)
cl <- read.csv(file.path(pb_dir, "TIS_heatmap_columns.csv"))
scores <- scores %>%
  mutate(status = factor(ifelse(group == "CB", "Pre", "Post"), levels = c("Pre", "Post")),
         slide  = as.integer(patient)) %>%
  left_join(select(cl, sample, status, TIS_cluster, TIS_score_check = TIS_score) %>%
              mutate(status = factor(status, levels = c("Pre", "Post"))),
            by = c("sample", "status")) %>%
  mutate(TIS_cluster = factor(TIS_cluster, levels = c("HIGH", "INT", "LOW")))
stopifnot(!anyNA(scores$TIS_cluster), all(abs(scores$TIS - scores$TIS_score_check) < 1e-8))

long <- scores %>%
  select(slide, sample, status, n_cells, TIS_cluster, all_of(names(sigs))) %>%
  pivot_longer(all_of(names(sigs)), names_to = "signature", values_to = "score") %>%
  mutate(signature = factor(signature, levels = names(sigs)))
write.csv(long, file.path(pb_dir, "signature_boxplot_source.csv"), row.names = FALSE)

# ---- statistics ---------------------------------------------------------------
fmt_p <- function(p) paste0("p = ", trimws(formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")))
paired <- long %>% select(slide, status, signature, score) %>%
  pivot_wider(names_from = status, values_from = score) %>%
  group_by(signature) %>%
  summarise(test = "paired t-test (Post vs Pre)", group1 = "Pre", group2 = "Post",
            n1 = n(), n2 = n(), p = t.test(Post, Pre, paired = TRUE)$p.value, .groups = "drop")
pairs <- list(c("HIGH", "INT"), c("INT", "LOW"), c("HIGH", "LOW"))
by_cluster <- bind_rows(lapply(levels(long$signature), function(s) {
  d <- filter(long, signature == s)
  bind_rows(lapply(pairs, function(pr) {
    a <- d$score[d$TIS_cluster == pr[1]]; b <- d$score[d$TIS_cluster == pr[2]]
    tibble(signature = s, test = "Wilcoxon rank-sum", group1 = pr[1], group2 = pr[2],
           n1 = length(a), n2 = length(b), p = wilcox.test(a, b, exact = TRUE)$p.value)
  }))
}))
stats <- bind_rows(paired, by_cluster) %>% mutate(p_label = fmt_p(p))
write.csv(stats, file.path(pb_dir, "signature_boxplot_stats.csv"), row.names = FALSE)
print(as.data.frame(stats), digits = 3)

# ---- plots ------------------------------------------------------------------------
col_cluster <- c(HIGH = "red", INT = "orange", LOW = "grey30")
fw <- 9 / 2.54; fh <- 3 / 2.54
theme_small <- theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.key.size = unit(0.25, "cm"),
        plot.margin = margin(2, 2, 2, 2))
ypos <- long %>% group_by(signature) %>%
  summarise(top = max(score), span = diff(range(score)), .groups = "drop")

# 1. Pre vs Post, paired by slide
lab1 <- paired %>% left_join(ypos, by = "signature") %>% mutate(y = top + 0.12 * span, label = fmt_p(p))
p1 <- ggplot(long, aes(status, score)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.3) +
  geom_line(aes(group = slide), colour = "grey70", linewidth = 0.25) +
  geom_point(aes(colour = TIS_cluster), size = 0.9) +
  geom_text(data = lab1, aes(x = 1.5, y = y, label = label), size = 1.8, inherit.aes = FALSE) +
  scale_colour_manual(values = col_cluster, name = "TIS Cluster") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = "Signature score") + theme_small
ggsave(file.path(pb_dir, "signature_Pre_vs_Post.pdf"), p1, width = fw, height = fh)

# 2. by TIS cluster, pairwise Wilcoxon (brackets stacked above the boxes)
xpos <- setNames(seq_along(col_cluster), names(col_cluster))
lab2 <- by_cluster %>% left_join(ypos, by = "signature") %>%
  group_by(signature) %>%
  mutate(k = row_number(), y = top + span * (0.10 + 0.27 * (k - 1)),
         x1 = xpos[group1], x2 = xpos[group2], label = fmt_p(p)) %>% ungroup() %>%
  mutate(signature = factor(signature, levels = names(sigs)))
p2 <- ggplot(long, aes(TIS_cluster, score)) +
  geom_boxplot(aes(fill = TIS_cluster), width = 0.6, outlier.shape = NA, linewidth = 0.3, alpha = 0.8) +
  geom_point(size = 0.7, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_segment(data = lab2, aes(x = x1, xend = x2, y = y, yend = y), linewidth = 0.25, inherit.aes = FALSE) +
  geom_text(data = lab2, aes(x = (x1 + x2) / 2, y = y, label = label), vjust = -0.3, size = 1.6,
            inherit.aes = FALSE) +
  scale_fill_manual(values = col_cluster, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.10))) +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  labs(x = "TIS Cluster", y = "Signature score") + theme_small
ggsave(file.path(pb_dir, "signature_by_TIS_cluster.pdf"), p2, width = fw, height = fh)
message("Done: ", pb_dir)

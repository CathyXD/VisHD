#!/usr/bin/env Rscript
# PN_paper/pseudobulk_signature_boxplots.R   (run-once)
# Boxplots (3 cm high, 3 cm per panel) of the pseudobulk GSVA scores (all cells), scored exactly as
# pseudobulk_signature.R (GSVA on edgeR TMM log-CPM), points coloured by the Gaussian-mixture
# TIS cluster from pseudobulk_TIS_heatmap.R (run that first; its clusters use the mean-z TIS score).
# Two figure sets, each with its own BH correction:
#   signature_*  NE / AD / TIS          (BH over 3)
#   regulon_*    ATF3(+) / FOS(+)       (BH over 2)
# Per set:
#   <set>_Pre_vs_Post.pdf      paired by slide, two-sided paired Wilcoxon signed-rank, CB -> Pre, DT -> Post
#   <set>_by_TIS_cluster.pdf   x / fill = TIS cluster, exact one-sided Jonckheere-Terpstra
#                              test for a decreasing trend HIGH > INT > LOW
#   Source data: <set>_boxplot_source.csv, <set>_boxplot_stats.csv
#
#   Rscript ~/VisHD/PN_paper/pseudobulk_signature_boxplots.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(GSVA, lib.loc = "~/R_Library/4.5")
  library(edgeR)
})

pb_dir <- path.expand("~/VisHD/PN_paper/pseudobulk")

# Signatures and alias helper, taken from signature_check.R as pseudobulk_signature.R does
src <- readLines(path.expand("~/VisHD/PN_paper/signature_check.R"))
eval(parse(text = src[grep("^tis_T", src):(grep("^sig_TIS", src) - 1)]))
sig_TIS <- c("PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "CCL5", "CXCL9",
             "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3",
             "CD274", "PDCD1LG2", "CD276", "HLA-E", "CD8A", "NKG7")
sig_AD  <- c("SPDEF", "NKX3-1", "HOXB13", "MYC", "TBX3", "GRHL2", "GATA2", "ZNF761", "NFIX",
             "BRCA1", "BRCA2", "KLK3")
source(path.expand("~/VisHD/PN_paper/regulon_signatures.R"))   # sig_ATF3, sig_FOS
sigs <- list(NE = sig_NE, AD = sig_AD, TIS = sig_TIS, ATF3_regulon = sig_ATF3, FOS_regulon = sig_FOS)

pb <- readRDS(file.path(pb_dir, "pseudobulk_counts.rds"))
dge  <- DGEList(pb$counts)
keep <- filterByExpr(dge, group = pb$meta$group)
dge  <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
lcpm <- cpm(dge, log = TRUE)
message("filterByExpr kept ", nrow(lcpm), "/", nrow(pb$counts), " genes")
sig_used <- lapply(sigs, function(g) intersect(apply_alias(g, rownames(pb$counts)), rownames(lcpm)))
for (s in names(sigs)) message(s, ": ", length(sig_used[[s]]), "/", length(sigs[[s]]), " genes")
gsva_es <- gsva(gsvaParam(lcpm, sig_used, kcdf = "Gaussian"), verbose = FALSE)
scores <- as.data.frame(pb$meta)
for (s in names(sigs)) scores[[s]] <- gsva_es[s, scores$id]

# TIS cluster from the heatmap script (same TIS score, Mclust G = 3)
cl <- read.csv(file.path(pb_dir, "TIS_heatmap_columns.csv"))
scores <- scores %>%
  mutate(status = factor(ifelse(group == "CB", "Pre", "Post"), levels = c("Pre", "Post")),
         slide  = as.integer(patient)) %>%
  left_join(select(cl, sample, status, TIS_cluster) %>%
              mutate(status = factor(status, levels = c("Pre", "Post"))),
            by = c("sample", "status")) %>%
  mutate(TIS_cluster = factor(TIS_cluster, levels = c("HIGH", "INT", "LOW")))
stopifnot(!anyNA(scores$TIS_cluster))

make_figs <- function(sig_names, prefix) {
long <- scores %>%
  select(slide, sample, status, n_cells, TIS_cluster, all_of(sig_names)) %>%
  pivot_longer(all_of(sig_names), names_to = "signature", values_to = "score") %>%
  mutate(signature = factor(signature, levels = sig_names))
write.csv(long, file.path(pb_dir, paste0(prefix, "_boxplot_source.csv")), row.names = FALSE)

# ---- statistics ---------------------------------------------------------------
fmt_p <- function(p) paste0("p = ", trimws(formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")))
paired <- long %>% select(slide, status, signature, score) %>%
  pivot_wider(names_from = status, values_from = score) %>%
  group_by(signature) %>%
  summarise(test = "paired Wilcoxon signed-rank (Post vs Pre)", group1 = "Pre", group2 = "Post",
            n1 = n(), n2 = n(), p = wilcox.test(Post, Pre, paired = TRUE, exact = TRUE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))   # BH across the signatures in this figure
# Jonckheere-Terpstra trend test across the ordered clusters HIGH -> INT -> LOW, one-sided for a
# decreasing trend. J = number of (earlier, later) cluster pairs where the later score is higher
# (ties 0.5); small J = decreasing. Exact p by enumerating every assignment of the cluster labels
# (16! / (1! 9! 6!) = 80,080 here).
jt_stat <- function(x, g) {
  lev <- levels(g); s <- 0
  for (i in seq_along(lev)[-length(lev)]) for (j in (i + 1):length(lev)) {
    a <- x[g == lev[i]]; b <- x[g == lev[j]]
    s <- s + sum(outer(a, b, "<")) + 0.5 * sum(outer(a, b, "=="))
  }
  s
}
jt_decreasing_exact <- function(x, g) {
  g <- droplevels(g); n <- length(x); sz <- table(g); lev <- levels(g)
  stopifnot(length(lev) == 3)
  obs <- jt_stat(x, g)
  perm <- c()
  for (i1 in combn(n, sz[[1]], simplify = FALSE)) {
    rest <- setdiff(seq_len(n), i1)
    for (i2 in combn(rest, sz[[2]], simplify = FALSE)) {
      gp <- rep(lev[3], n); gp[i1] <- lev[1]; gp[i2] <- lev[2]
      perm <- c(perm, jt_stat(x, factor(gp, levels = lev)))
    }
  }
  list(J = obs, p = mean(perm <= obs + 1e-9))
}
by_cluster <- bind_rows(lapply(levels(long$signature), function(s) {
  d <- filter(long, signature == s)
  jt <- jt_decreasing_exact(d$score, d$TIS_cluster)
  tibble(signature = s, test = "Jonckheere-Terpstra, exact, one-sided decreasing (HIGH > INT > LOW)",
         group1 = "HIGH", group2 = "LOW", n1 = nrow(d), n2 = nrow(d), J = jt$J, p = jt$p)
})) %>%
  mutate(p_adj = p.adjust(p, method = "BH"))   # BH across the signatures in this figure
fmt_padj <- function(p) sub("^p", "padj", fmt_p(p))
stats <- bind_rows(paired, by_cluster) %>% mutate(p_label = fmt_padj(p_adj))
write.csv(stats, file.path(pb_dir, paste0(prefix, "_boxplot_stats.csv")), row.names = FALSE)
print(as.data.frame(stats), digits = 3)

# ---- plots ------------------------------------------------------------------------
col_cluster <- c(HIGH = "red", INT = "orange", LOW = "grey30")
fw <- 3 * length(sig_names) / 2.54; fh <- 3 / 2.54
theme_small <- theme_bw(base_size = 6) +
  theme(panel.grid = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"), legend.key.size = unit(0.25, "cm"),
        plot.margin = margin(2, 2, 2, 2))
ypos <- long %>% group_by(signature) %>%
  summarise(top = max(score), span = diff(range(score)), .groups = "drop")

# 1. Pre vs Post, paired by slide
lab1 <- paired %>% left_join(ypos, by = "signature") %>% mutate(y = top + 0.12 * span, label = fmt_padj(p_adj))
p1 <- ggplot(long, aes(status, score)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = NA, linewidth = 0.3) +
  geom_line(aes(group = slide), colour = "grey70", linewidth = 0.25) +
  geom_point(aes(colour = TIS_cluster), size = 0.9) +
  geom_text(data = lab1, aes(x = 1.5, y = y, label = label), size = 1.8, inherit.aes = FALSE) +
  scale_colour_manual(values = col_cluster, name = "TIS Cluster") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = "GSVA score") + theme_small
ggsave(file.path(pb_dir, paste0(prefix, "_Pre_vs_Post.pdf")), p1, width = fw, height = fh)

# 2. by TIS cluster, Jonckheere-Terpstra trend p (one label per panel)
lab2 <- by_cluster %>% left_join(ypos, by = "signature") %>%
  mutate(y = top + 0.12 * span, label = paste0("trend ", fmt_padj(p_adj)),
         signature = factor(signature, levels = sig_names))
p2 <- ggplot(long, aes(TIS_cluster, score)) +
  geom_boxplot(aes(fill = TIS_cluster), width = 0.6, outlier.shape = NA, linewidth = 0.3, alpha = 0.8) +
  geom_point(size = 0.7, position = position_jitter(width = 0.12, height = 0, seed = 1)) +
  geom_text(data = lab2, aes(x = 2, y = y, label = label), size = 1.8, inherit.aes = FALSE) +
  scale_fill_manual(values = col_cluster, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  labs(x = "TIS Cluster", y = "GSVA score") + theme_small
ggsave(file.path(pb_dir, paste0(prefix, "_by_TIS_cluster.pdf")), p2, width = fw, height = fh)
}
make_figs(c("NE", "AD", "TIS"), "signature")
make_figs(c("ATF3_regulon", "FOS_regulon"), "regulon")
message("Done: ", pb_dir)

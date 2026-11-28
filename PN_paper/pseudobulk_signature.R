library(qs2)
library(Seurat)
library(Matrix)
library(tidyverse)
library(ggpubr)
library(GSVA, lib.loc = "~/R_Library/4.5")
library(edgeR)

base_dir <- "~/VisHD"
out_dir  <- "~/VisHD/PN_paper/pseudobulk"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

samples <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
             "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
pal_cat <- c(CB = "#93d6f3", DT = "#fa87e5")
min_cells <- 50   # drop pseudobulks built from fewer cells

# ---- signatures (NE / TIS copied from signature_check.R) --------------------
source_lines <- readLines("~/VisHD/PN_paper/signature_check.R")
# brings in tis_T, tis_CB, sig_NE*, symbol_alias, apply_alias
eval(parse(text = source_lines[grep("^tis_T", source_lines):(grep("^sig_TIS", source_lines) - 1)]))
pal_tis <- c(LOW = "#4C72B0", INT = "#DD8452", HIGH = "#C44E52")
sig_TIS <- c("PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "CCL5", "CXCL9",
             "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3",
             "CD274", "PDCD1LG2", "CD276", "HLA-E", "CD8A", "NKG7")
sig_AD  <- c("SPDEF", "NKX3-1", "HOXB13", "MYC", "TBX3", "GRHL2", "GATA2", "ZNF761", "NFIX",
             "BRCA1", "BRCA2", "KLK3")
source("~/VisHD/PN_paper/regulon_signatures.R")   # sig_ATF3, sig_FOS
sigs <- list(NE = sig_NE, AD = sig_AD, TIS = sig_TIS, ATF3_regulon = sig_ATF3, FOS_regulon = sig_FOS)

# ---- 1. pseudobulk: sum raw counts per slide x CB/DT, for each subset -------
subsets <- c(all = NA, tumour_only = "Tumour", normal_only = "Normal")  # compartment filter
pb <- setNames(replicate(length(subsets), list(), simplify = FALSE), names(subsets))
ncell <- pb
for (i in samples) {
  srt <- qs_read(file.path(base_dir, i, "tumour_normal_anno_srt.qs2"))
  counts <- GetAssayData(srt, assay = "Spatial", layer = "counts")
  cat(i, ": default assay =", DefaultAssay(srt), "| counts", nrow(counts), "x", ncol(counts), "| meta rows", ncol(srt), "\n")
  stopifnot(ncol(counts) == nrow(srt@meta.data))
  grp <- ifelse(grepl("^CB", srt$category), "CB", ifelse(srt$category == "DT", "DT", NA))
  for (sub in names(subsets)) {
    keep <- if (is.na(subsets[[sub]])) TRUE else srt$compartment == subsets[[sub]]
    for (g in c("CB", "DT")) {
      idx <- which(grp == g & keep)
      if (length(idx) < min_cells) next
      key <- paste(i, g, sep = "|")
      pb[[sub]][[key]]    <- Matrix::rowSums(counts[, idx, drop = FALSE])
      ncell[[sub]][[key]] <- length(idx)
    }
  }
  rm(srt, counts); gc()
}

# ---- 2-5. analysis, run per subset ------------------------------------------
run_analysis <- function(pb, ncell, out_dir) {
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
pb_mat <- do.call(cbind, pb)
meta <- tibble(id = names(pb), n_cells = unlist(ncell)) |>
  separate(id, c("sample", "group"), sep = "\\|", remove = FALSE) |>
  mutate(group = factor(group, levels = c("CB", "DT")),
         patient = sub("LUT-245-", "", sample),
         tis_group = factor(ifelse(group == "CB", tis_CB[patient], tis_T[patient]),
                            levels = c("LOW", "INT", "HIGH")))
saveRDS(list(counts = pb_mat, meta = meta), file.path(out_dir, "pseudobulk_counts.rds"))

# ---- 2. edgeR TMM log-CPM, signature score = GSVA enrichment score ----------
dge  <- DGEList(pb_mat)
keep <- filterByExpr(dge, group = meta$group)
dge  <- calcNormFactors(dge[keep, , keep.lib.sizes = FALSE])
lcpm <- cpm(dge, log = TRUE)
message("  filterByExpr kept ", nrow(lcpm), "/", nrow(pb_mat), " genes")
sig_used <- lapply(sigs, function(genes) {
  mapped <- apply_alias(genes, rownames(pb_mat))
  changed <- setdiff(mapped, genes)
  if (length(changed)) message("  alias-mapped: ", paste(changed, collapse = ", "))
  used <- intersect(mapped, rownames(lcpm))
  message("  not found: ", paste(setdiff(mapped, rownames(lcpm)), collapse = ", "))
  message(sprintf("  %d/%d genes found", length(used), length(genes)))
  used
})
# continuous log-CPM -> Gaussian kernel CDF
gsva_es <- gsva(gsvaParam(lcpm, sig_used, kcdf = "Gaussian"), verbose = FALSE)
scores <- meta
for (s in names(sigs)) scores[[s]] <- gsva_es[s, scores$id]
write.csv(scores, file.path(out_dir, "pseudobulk_signature_scores.csv"), row.names = FALSE)

# ---- 3. CB vs DT per signature (paired across slides) -----------------------
long <- scores |> pivot_longer(all_of(names(sigs)), names_to = "signature", values_to = "score") |>
  mutate(signature = factor(signature, levels = names(sigs)))

paired_p <- long |>
  select(sample, group, signature, score) |>
  pivot_wider(names_from = group, values_from = score) |>
  drop_na(CB, DT) |>
  group_by(signature) |>
  summarise(n_pairs = n(), mean_diff_DT_minus_CB = mean(DT - CB),
            p_paired_t = if (n() > 1) t.test(DT, CB, paired = TRUE)$p.value else NA,
            p_wilcox   = if (n() > 1) wilcox.test(DT, CB, paired = TRUE, exact = TRUE)$p.value else NA)
write.csv(paired_p, file.path(out_dir, "CB_vs_DT_stats.csv"), row.names = FALSE)
print(as.data.frame(paired_p), digits = 3)

# paired test needs both CB and DT per slide; drop unpaired slides (matches paired_p above)
long_pair <- long |> group_by(sample) |> filter(n_distinct(group) == 2) |> ungroup()
p1 <- ggplot(long_pair, aes(group, score, fill = group)) +
  geom_line(aes(group = sample), colour = "grey60", linewidth = 0.4) +
  geom_boxplot(width = 0.5, alpha = 0.6, outlier.shape = NA) +
  geom_point(shape = 21, size = 2.5, colour = "grey20") +
  stat_compare_means(method = "t.test", paired = TRUE, comparisons = list(c("CB", "DT")),
                     label = "p.format", size = 3) +
  scale_fill_manual(values = pal_cat) +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  labs(x = NULL, y = "pseudobulk GSVA score") +
  theme_bw() + theme(legend.position = "none")

# ---- 4. TIS vs NE correlation, coloured by CB / DT --------------------------
sp_test <- function(x, y) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
r_sp  <- sp_test(scores$TIS, scores$NE)
lab <- sprintf("Spearman rho = %.2f (p = %.3g)\nn = %d pseudobulks",
               r_sp$estimate, r_sp$p.value, nrow(scores))
p2 <- ggplot(scores, aes(TIS, NE)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey30", fill = "grey85", linewidth = 0.6) +
  geom_point(aes(fill = group), shape = 21, size = 3.5, colour = "grey20") +
  ggrepel::geom_text_repel(aes(label = sub("LUT-245-", "", sample)), size = 3, max.overlaps = Inf) +
  annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.05, vjust = 1.1, size = 3.2) +
  scale_fill_manual(values = pal_cat, name = NULL) +
  labs(x = "TIS GSVA score (pseudobulk)", y = "NE GSVA score (pseudobulk)") +
  theme_bw()

cor_by_group <- scores |> group_by(group) |>
  summarise(n = n(), spearman_rho = unname(sp_test(TIS, NE)$estimate),
            p = sp_test(TIS, NE)$p.value) |>
  mutate(group = as.character(group))
write.csv(bind_rows(tibble(group = "all", n = nrow(scores),
                           spearman_rho = unname(r_sp$estimate), p = r_sp$p.value),
                    cor_by_group),
          file.path(out_dir, "TIS_vs_NE_correlation.csv"), row.names = FALSE)

# ---- 5. by TIS group (LOW / INT / HIGH) -------------------------------------
long_t <- long |> filter(!is.na(tis_group))
tis_stats <- long_t |> group_by(signature) |>
  summarise(n = n(),
            kruskal_p = kruskal.test(score ~ tis_group)$p.value,
            spearman_rho_vs_TISgroup = cor(score, as.integer(tis_group), method = "spearman"),
            spearman_p = cor.test(score, as.integer(tis_group), method = "spearman", exact = FALSE)$p.value)
write.csv(tis_stats, file.path(out_dir, "score_by_TIS_group_stats.csv"), row.names = FALSE)
print(as.data.frame(tis_stats), digits = 3)

p3 <- ggplot(long_t, aes(tis_group, score)) +
  geom_boxplot(aes(fill = tis_group), width = 0.5, alpha = 0.5, outlier.shape = NA) +
  geom_point(aes(shape = group), fill = "white", size = 2.8, stroke = 0.8,
             position = position_jitter(width = 0.08, height = 0, seed = 1)) +
  scale_fill_manual(values = pal_tis, guide = "none") +
  scale_shape_manual(values = c(CB = 21, DT = 24), name = NULL) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3,
                     label.x.npc = "left", label.y.npc = "top") +
  facet_wrap(~ signature, scales = "free_y", nrow = 1) +
  labs(x = "TIS group", y = "pseudobulk GSVA score") +
  theme_bw()

sc_t <- scores |> filter(!is.na(tis_group))
p4 <- ggplot(sc_t, aes(TIS, NE)) +
  geom_smooth(method = "lm", formula = y ~ x, colour = "grey30", fill = "grey85", linewidth = 0.6) +
  geom_smooth(aes(colour = tis_group), method = "lm", formula = y ~ x, se = FALSE,
              linewidth = 0.5, linetype = "dashed") +
  geom_point(aes(fill = tis_group, shape = group), size = 3.5, colour = "grey20") +
  ggrepel::geom_text_repel(aes(label = patient), size = 3, max.overlaps = Inf) +
  annotate("text", x = -Inf, y = Inf, label = lab, hjust = -0.05, vjust = 1.1, size = 3.2) +
  scale_fill_manual(values = pal_tis, name = "TIS group") +
  scale_colour_manual(values = pal_tis, guide = "none") +
  scale_shape_manual(values = c(CB = 21, DT = 24), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  labs(x = "TIS GSVA score (pseudobulk)", y = "NE GSVA score (pseudobulk)") +
  theme_bw()

cor_by_tis <- sc_t |> group_by(tis_group) |> filter(n() >= 3) |>
  summarise(n = n(), spearman_rho = unname(sp_test(TIS, NE)$estimate),
            p = sp_test(TIS, NE)$p.value) |>
  mutate(tis_group = as.character(tis_group))
write.csv(cor_by_tis, file.path(out_dir, "TIS_vs_NE_correlation_by_TISgroup.csv"), row.names = FALSE)

# TIS vs NE faceted one variable at a time; rho / p computed independently per facet
facet_cor_plot <- function(dat, facet_var, fill_var, pal, fill_name) {
  st <- dat |> group_by(.data[[facet_var]]) |> filter(n() >= 3) |>
    summarise(n = n(), spearman_rho = unname(sp_test(TIS, NE)$estimate),
              p = sp_test(TIS, NE)$p.value, .groups = "drop") |>
    mutate(label = sprintf("rho = %.2f\np = %.3g\nn = %d", spearman_rho, p, n))
  p <- ggplot(dat, aes(TIS, NE)) +
    geom_smooth(method = "lm", formula = y ~ x, colour = "grey30", fill = "grey85", linewidth = 0.6) +
    geom_point(aes(fill = .data[[fill_var]]), shape = 21, size = 3.5, colour = "grey20") +
    ggrepel::geom_text_repel(aes(label = patient), size = 3, max.overlaps = Inf) +
    geom_text(data = st, aes(label = label), x = -Inf, y = Inf,
              hjust = -0.05, vjust = 1.1, size = 3, inherit.aes = FALSE) +
    scale_fill_manual(values = pal, name = fill_name) +
    facet_wrap(vars(.data[[facet_var]]), scales = "free", nrow = 1) +
    labs(x = "TIS GSVA score (pseudobulk)", y = "NE GSVA score (pseudobulk)") +
    theme_bw()
  list(plot = p, stats = mutate(st, across(all_of(facet_var), as.character)))
}
fc_cat <- facet_cor_plot(scores, "group", "group", pal_cat, "Category")
fc_tis <- facet_cor_plot(sc_t, "tis_group", "tis_group", pal_tis, "TIS group")
write.csv(fc_cat$stats, file.path(out_dir, "TIS_vs_NE_facet_category_stats.csv"), row.names = FALSE)
write.csv(fc_tis$stats, file.path(out_dir, "TIS_vs_NE_facet_TISgroup_stats.csv"), row.names = FALSE)

pdf(file.path(out_dir, "pseudobulk_signature.pdf"), width = 13, height = 4)
print(p1); print(p2); print(p3); print(p4)
dev.off()
pdf(file.path(out_dir, "TIS_vs_NE_facet_category.pdf"), width = 7, height = 4)
print(fc_cat$plot)
dev.off()
pdf(file.path(out_dir, "TIS_vs_NE_facet_TISgroup.pdf"), width = 10, height = 4)
print(fc_tis$plot)
dev.off()
}

for (sub in names(subsets)) {
  message("==== ", sub, " ====")
  if (length(pb[[sub]]) < 3) { message("  too few pseudobulks, skipped"); next }
  run_analysis(pb[[sub]], ncell[[sub]],
               if (sub == "all") out_dir else file.path(out_dir, sub))
}
cat("done\n")

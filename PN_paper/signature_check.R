library(qs2)
library(Seurat)
library(tidyverse)
library(ggpubr)


base_dir <- "~/VisHD"
out_dir <- "~/VisHD/PN_paper/"
setwd(out_dir)
source("~/VisHD/functions.R")
# ---- Simple cluster assignment for LUT-245-XX style IDs ---------------------

# Patient number -> TIS cluster (from TIS2_addsmlpID.csv)
tis_T  <- c("07"="LOW",  "09"="INT",  "10"="LOW", "11"="LOW",   # tumour / PostRT
            "15"="INT", "16"="INT", "17"="LOW", "20"="INT")

tis_CB <- c("07"="LOW",  "09"="LOW",  "10"="INT", "11"=NA,      # core biopsy / PreRT
            "15"="HIGH","16"="LOW", "17"="HIGH","20"="INT")


# ---- 2. NE gene signatures (from NEgenelists.xlsx) --------------------------
sig_NE1 <- c(
  "ASCL1", "CACNA1A", "CALM1", "COTL1", "CPE", "ESPL1", "ETS2", "HEPACAM2",
  "KIAA1211L", "LRRIQ1", "NFIA", "NKX2-2", "NPPA", "NPTX1", "NR0B2", "NSG2", "PEG10",
  "PHGR1", "PHLDA1", "PPFIA2", "PROX1", "RASSF6", "S100A6", "SCGN", "SEC11C",
  "SELENOW", "SLN", "ST18", "SYT1", "TFF3", "TMEM61", "TUBA1A"
)

sig_NE2 <- c(
  "ACPP", "AGT", "APLP1", "ATP1B1", "C1QL1", "C4orf48", "CACNA2D1", "CAST", "CD63",
  "CD81", "CDK5RAP1", "CGA", "CHGA", "CHGB", "CHRNA3", "CNTNAP2", "CPE", "CST3",
  "CYSTM1", "DACH1", "DDC", "DNAJC12", "EGFL7", "ENTPD8", "FXYD3", "GC", "GNAS",
  "GPC5-AS1", "HOPX", "IGFBP2", "INSM1", "KCNK3", "KLK11", "KLK12", "MS4A8", "PAM",
  "PCSK1N", "PEG10", "PPFIA2", "PTPRN2", "RET", "SCG2", "SCG3", "SCGN", "SEC11C",
  "SERGEF", "SEZ6L2", "SMIM22", "SMOC1", "SPINK2", "SSR4", "STMN4", "SYT13", "SYTL5",
  "TENT5A", "TFF1", "TMEM59L", "TMEM61", "TOX", "VGF"
)

sig_NE <- c(
  "ACPP", "AGT", "APLP1", "ASCL1", "ATP1B1", "BRINP2", "C1QL1", "C4orf48", "C7orf57",
  "CACNA1A", "CACNA2D1", "CALCB", "CALM1", "CAST", "CD63", "CD81", "CDK5RAP1",
  "CELF4", "CGA", "CHGA", "CHGB", "CHRNA3", "CNTNAP2", "COTL1", "CPE", "CST3",
  "CYSTM1", "DACH1", "DDC", "DNAJC12", "DST", "EGFL7", "EGR4", "ENTPD8", "ESPL1",
  "ETS2", "FXYD3", "GC", "GNAS", "GPC5-AS1", "HEPACAM2", "HOPX", "HS3ST6", "IGFBP2",
  "INSM1", "ITIH1", "KCNK3", "KCTD12", "KIAA1211L", "KLK11", "KLK12", "LRRC10B",
  "LRRIQ1", "MAP1B", "MDK", "MS4A8", "NAAA", "NFIA", "NKX2-2", "NPPA", "NPTX1",
  "NR0B2", "NSG2", "PAM", "PCSK1N", "PEG10", "PHGR1", "PHLDA1", "PODXL", "PPFIA2",
  "PROX1", "PTPRN2", "RABAC1", "RAP1B", "RASSF6", "RET", "RGS4", "RNF183", "S100A14",
  "S100A6", "SCG2", "SCG3", "SCGN", "SEC11C", "SELENOW", "SERGEF", "SEZ6L2", "SLN",
  "SMIM22", "SMOC1", "SNAP25", "SPINK2", "SRPX", "SSR4", "SSTR2", "ST18", "STMN4",
  "SYT1", "SYT13", "SYTL5", "TENT5A", "TFF1", "TFF3", "TMEM59L", "TMEM61", "TOX",
  "TUBA1A", "VGF", "WNT4"
)

sig_list <- list(NE1 = sig_NE1, NE2 = sig_NE2, NE = sig_NE)
sapply(sig_list, length)   # NE1 = 32, NE2 = 60, NE = 109

# Optional: some of these are legacy HGNC symbols. If your reference used the
# current symbols, map them before scoring (check against your rownames first).
symbol_alias <- c(
  "ACPP"       = "ACP3",
  "KIAA1211L"  = "CRACDL",
  "SELENOW"    = "SEPW1",    # reverse this if your annotation is newer
  "TENT5A"     = "FAM46A"
)
apply_alias <- function(genes, universe, alias = symbol_alias) {
  miss <- setdiff(genes, universe)
  fix  <- alias[intersect(miss, names(alias))]
  fix  <- fix[fix %in% universe]
  if (length(fix)) genes[match(names(fix), genes)] <- fix
  unique(genes)
}

sig_TIS <- c(
  "PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "CCL5", "CXCL9",
  "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3",
  "CD274", "PDCD1LG2", "CD276", "HLA-E", "CD8A", "NKG7"
)

samples <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
             "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
pal_comp <- c(Normal = "#4cb095", Tumour = "#dd9152")
pal_tis  <- c(LOW = "#4C72B0", INT = "#DD8452", HIGH = "#C44E52")
pal_cat  <- c(CB = "#93d6f3", DT = "#fa87e5")

cor_panel <- function(data, facet = NULL, title = NULL, bins = 70) {
  p <- ggplot(data, aes(x = TIS1, y = NE)) +
    geom_hex(bins = bins) +
    scale_fill_gradient(low = "#DEEBF7", high = "#08306B", trans = "log10",
                        name = "bins (log10)") +
    geom_smooth(method = "lm", formula = y ~ x,
                colour = "#B0413E", linewidth = 0.8, se = TRUE) +
    stat_cor(method = "pearson",
             aes(label = paste0("atop(", after_stat(rr.label), ", ",
                                after_stat(p.label), ")")),
             label.x.npc = "left", label.y.npc = 0.97, size = 3.2) +
    labs(title = title, x = "TIS module score", y = "NE module score")
  if (!is.null(facet)) p <- p + facet_wrap(facet, nrow = 1)
  p
}

cor_table <- function(data, ...) {
  data |>
    group_by(...) |>
    summarise(
      n        = n(),
      pearson_r  = cor(TIS1, NE, method = "pearson",  use = "complete.obs"),
      spearman_r = cor(TIS1, NE, method = "spearman", use = "complete.obs"),
      R2       = pearson_r^2,
      p        = cor.test(TIS1, NE, method = "pearson")$p.value,
      .groups  = "drop"
    )
}

vln_panel <- function(data, group, palette, comparisons, title = NULL) {
  ggplot(data, aes(x = .data[[group]], y = score, fill = .data[[group]])) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.3, colour = "grey30") +
    geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.3,
                 fill = "white", colour = "grey25") +
    stat_compare_means(method = "wilcox.test", comparisons = comparisons,
                       label = "p.format", size = 2, tip.length = 0.01, vjust = 1.5) +
    scale_fill_manual(values = palette, name = NULL) +
    facet_wrap(~ signature, scales = "free_y", nrow = 2) +
    labs(title = title, x = NULL, y = "module score") +
    theme(legend.position = "none")
}


for(i in samples){
    srt <- qs_read(file.path(base_dir, i, "tumour_normal_anno_srt.qs2"))
    srt <- AddModuleScore(srt, features = list(sig_TIS), name = "TIS")
    srt <- AddModuleScore(srt, features = sig_list)
    colnames(srt@meta.data)[colnames(srt@meta.data) %in% paste0("Cluster", 1:3)] <- names(sig_list)
    patient <- gsub("LUT-245-", "", i)
    srt$TIS_cluster <- NA
    srt$TIS_cluster[grepl("CB", srt$category)] <- tis_CB[patient]
    srt$TIS_cluster[srt$category == "DT"]  <- tis_T[patient]

    meta <- FetchData(srt, vars = c("category", "compartment", "TIS_cluster", "TIS1", "NE1", "NE2", "NE"))
    coords <- GetTissueCoordinates(srt)
    meta <- cbind(meta, coords)
    meta$sample <- i
    write.csv(meta, file = paste0(i, "_meta.csv"), row.names = FALSE)

    df <- meta |>
  mutate(
    cat_group   = factor(ifelse(grepl("^CB", category), "CB", "DT"),
                         levels = c("CB", "DT")),
    compartment = factor(compartment, levels = c("Tumour", "Normal")),
    TIS_cluster = factor(TIS_cluster, levels = c("LOW", "INT", "HIGH"))
  )
  sig_cols <- c("NE", "NE1", "NE2", "TIS1")
  df_long <- df |>
  select(cat_group, compartment, TIS_cluster, all_of(sig_cols)) |>
  pivot_longer(all_of(sig_cols), names_to = "signature", values_to = "score") |>
  mutate(signature = factor(signature, levels = sig_cols))

pA1 <- cor_panel(df, title = "NE vs TIS - all bins")

# A2 by category (CB vs DT)
pA2 <- cor_panel(df, facet = vars(cat_group), title = "NE vs TIS - by category")

# A3 by compartment (Tumour vs Normal)
pA3 <- cor_panel(df, facet = vars(compartment), title = "NE vs TIS - by compartment")

# A4 category x compartment
pA4 <- ggplot(df, aes(TIS1, NE)) +
  geom_hex(bins = 60) +
  scale_fill_gradient(low = "#DEEBF7", high = "#08306B", trans = "log10",
                      name = "bins (log10)") +
  geom_smooth(method = "lm", formula = y ~ x, colour = "#B0413E", linewidth = 0.8) +
  stat_cor(method = "pearson",
           aes(label = paste0("atop(", after_stat(rr.label), ", ",
                              after_stat(p.label), ")")), size = 3, label.y.npc = 0.97) +
  facet_grid(compartment ~ cat_group) +
  labs(title = "NE vs TIS - category x compartment",
       x = "TIS module score", y = "NE module score")

pB1 <- ggplot(df_long, aes(x = signature, y = score, fill = signature)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3, colour = "grey30") +
  geom_boxplot(width = 0.12, outlier.shape = NA, linewidth = 0.3,
               fill = "white", colour = "grey25") +
  scale_fill_manual(values = c(NE = "#93d6f3", NE1 = "#6BAED6",
                               NE2 = "#9ECAE1", TIS1 = "#fa87e5")) +
  labs(title = "Module score distributions - all bins", x = NULL, y = "module score") +
  theme(legend.position = "none")

# B2 by category (CB vs DT)
pB2 <- vln_panel(df_long, "cat_group", pal_cat, list(c("CB", "DT")),
                 "Module scores - CB vs DT")

# B3 by compartment (Tumour vs Normal)
pB3 <- vln_panel(df_long, "compartment", pal_comp, list(c("Tumour", "Normal")),
                 "Module scores - Tumour vs Normal")

# B4 category x compartment
pB4 <- ggplot(df_long, aes(x = cat_group, y = score, fill = cat_group)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.3, colour = "grey30") +
  geom_boxplot(width = 0.14, outlier.shape = NA, linewidth = 0.3,
               fill = "white", colour = "grey25") +
  stat_compare_means(method = "wilcox.test", comparisons = list(c("CB", "DT")),
                     label = "p.format", size = 2.8, tip.length = 0.01, vjust = 1.5) +
  scale_fill_manual(values = pal_cat, name = NULL) +
  facet_grid(signature ~ compartment, scales = "free_y") +
  labs(title = "Module scores - CB vs DT within each compartment",
       x = NULL, y = "module score") +
  theme(legend.position = "none")

pdf(paste0(i, ".pdf"), width = 4, height = 3)
    print(dark_dim_plot(srt, group.by = "category"))
    print(dark_dim_plot(srt, group.by = "compartment", cols = pal_comp))
    print(dark_dim_plot(srt, group.by = "TIS_cluster", cols = pal_tis) + ggtitle("TIS clusters"))
    print(dark_feature_plot(srt, feature = "TIS1") + ggtitle("TIS score"))
    print(dark_feature_plot(srt, feature = "NE1") + ggtitle("NE1 score"))
    print(dark_feature_plot(srt, feature = "NE2") + ggtitle("NE2 score"))
    print(dark_feature_plot(srt, feature = "NE") + ggtitle("NE score"))
    print(pA1)
    print(pA2)
    print(pA3)
    print(pA4)
    print(pB1)
    print(pB2)
    print(pB3)
    print(pB4)
dev.off()

cor_summary <- bind_rows(
  cor_table(df)                          |> mutate(stratum = "all"),
  cor_table(df, cat_group)               |> mutate(stratum = paste0("cat:", cat_group)),
  cor_table(df, compartment)             |> mutate(stratum = paste0("comp:", compartment)),
  cor_table(df, cat_group, compartment)  |> mutate(stratum = paste0(cat_group, "/", compartment))
) |> select(stratum, n, pearson_r, spearman_r, R2, p)

print(as.data.frame(cor_summary), digits = 3)
write.csv(cor_summary, paste0(i, "_correlation_summary.csv"), row.names = FALSE)
cat("\n\n", i, " done.\n\n")
}

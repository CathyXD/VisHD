#!/usr/bin/env Rscript
# lemur_tumour_normal.R   (stand-alone, run-once)
# Applies LEMUR (full gene matrix, no HVG subsetting) (https://github.com/const-ae/lemur) to the tumour+normal
# integrated object, tumour cells only: latent embedding (slide-aligned), DT-vs-CB DE,
# DE neighbourhoods, and the same UMAP variables as 9.2.tumour_normal_visual/umap
# (compartment, module_anno, category, subclone; faceted by slide).
#
# Reads:  ~/VisHD/9.4.tumour_normal_integration/integrated_pearson_srt.qs2
# Writes: ~/VisHD/lemur_tumour_normal/
#           lemur_fit.qs2, lemur_umap.csv, de_DT_vs_CB.csv,
#           de_neighbourhoods.csv, umap/*.png, deg/*.png
#   Rscript lemur_tumour_normal.R

suppressPackageStartupMessages({
  library(Seurat); library(ggplot2); library(dplyr); library(pals)
  library(SingleCellExperiment)
  library(qs2)
  library(lemur, lib.loc = "~/R_Library/4.5")
})

N_EMB <- 30; SEED <- 1
out_dir <- path.expand("~/VisHD/lemur_tumour_normal")
umap_dir <- file.path(out_dir, "umap"); deg_dir <- file.path(out_dir, "deg")
for (d in c(umap_dir, deg_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
set.seed(SEED)

# ── Load + normalise ────────────────────────────────────────────────────────
srt <- qs_read(path.expand("~/VisHD/9.4.tumour_normal_integration/integrated_pearson_srt.qs2"))
DefaultAssay(srt) <- "Spatial"
# DT vs CB is tested within tumour cells only
srt <- srt[, colnames(srt)[srt$compartment == "Tumour"]]
srt <- NormalizeData(srt, verbose = FALSE)
meta <- srt@meta.data
colnames(meta) <- make.names(colnames(meta), unique = TRUE)  # lemur requires unique colData names
meta$slide <- factor(meta$slide)
# CB1/CB2 (cycle cohorts) collapsed to CB; DT kept -> DE contrast DT vs CB, neighbourhoods grouped by slide
meta$cb_dt <- factor(ifelse(meta$category == "DT", "DT", "CB"), levels = c("CB", "DT"))
stopifnot(!anyNA(meta$cb_dt))
meta$compartment <- factor(meta$compartment, levels = c("Normal", "Tumour"))
stopifnot(!anyNA(meta$compartment))
cat("Cells:", ncol(srt), " slides:", nlevels(meta$slide), "\n")

sce <- SingleCellExperiment(
  assays  = list(counts    = GetAssayData(srt, layer = "counts"),   # needed by find_de_neighborhoods (glmGamPoi)
                 logcounts = GetAssayData(srt, layer = "data")),
  colData = meta[, setdiff(colnames(meta), "cell"), drop = FALSE])
rm(srt); gc()

# ── LEMUR fit (tumour cells): slide as batch covariate, CB/DT as condition ───────────
fit <- lemur(sce, design = ~ slide + cb_dt, n_embedding = N_EMB,
             verbose = TRUE)
fit <- align_harmony(fit)   # remove residual slide effect in the embedding
fit <- test_de(fit, contrast = cond(cb_dt = "DT") - cond(cb_dt = "CB"))
qs_save(fit, file.path(out_dir, "lemur_fit.qs2"))

# ── UMAP of the aligned LEMUR embedding ─────────────────────────────────────
um <- uwot::umap(t(fit$embedding), n_neighbors = 30, min_dist = 0.3,
                 n_threads = 4, ret_model = FALSE)
df <- cbind(as.data.frame(colData(fit)), lemur_umap1 = um[, 1], lemur_umap2 = um[, 2])
df$cell <- colnames(fit)
write.csv(df[, c("cell", "slide", "compartment", "lemur_umap1", "lemur_umap2")],
          file.path(out_dir, "lemur_umap.csv"), row.names = FALSE)

# ── UMAP plots: same variables as 9.2.tumour_normal_visual/umap ─────────────
subclone_pal <- c("Normal" = "grey", "1" = "red", "2" = "royalblue")
pal_for <- function(v) {
  lv <- sort(unique(as.character(df[[v]][!is.na(df[[v]])])))
  if (v == "subclone") return(subclone_pal)
  if (v == "module_anno")
    return(c(Normal = "lightpink", Neg = "lightblue",
             setNames(as.vector(polychrome())[seq_len(length(setdiff(lv, c("Normal", "Neg"))))],
                      setdiff(lv, c("Normal", "Neg")))))
  NULL
}
umap_scatter <- function(v, by_slide) {
  p <- ggplot(df[!is.na(df[[v]]), ], aes(lemur_umap1, lemur_umap2, colour = .data[[v]])) +
    geom_point(size = 0.2) + labs(title = paste("LEMUR UMAP —", v), x = "UMAP_1", y = "UMAP_2") +
    theme_bw(base_size = 8) + guides(colour = guide_legend(override.aes = list(size = 2)))
  pal <- pal_for(v); if (!is.null(pal)) p <- p + scale_colour_manual(values = pal, name = v)
  if (by_slide) p <- p + facet_wrap(~ slide, ncol = 4, scales = "free")
  p
}
vars <- intersect(c("compartment", "module_anno", "module_simple", "category", "subclone",
                    "final_annotation", "slide", "pearson_clusters_batch"), colnames(df))
for (v in vars) {
  ggsave(file.path(umap_dir, sprintf("lemur_%s.png", v)), umap_scatter(v, FALSE),
         width = 7, height = 5.5, dpi = 300)
  if (v != "slide")
    ggsave(file.path(umap_dir, sprintf("lemur_%s_by_slide.png", v)), umap_scatter(v, TRUE),
           width = 13, height = 6.5, dpi = 300, limitsize = FALSE)
}
# Continuous scores (archetype modules, groupdeg UCell) — blue/white/red at median
cont <- grep("_arch_UCell$|_gd_UCell$", colnames(df), value = TRUE)
for (v in cont) {
  mid <- median(df[[v]], na.rm = TRUE)
  p <- ggplot(df[order(df[[v]]), ], aes(lemur_umap1, lemur_umap2, colour = .data[[v]])) +
    geom_point(size = 0.2) +
    scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = mid) +
    labs(title = paste("LEMUR UMAP —", v), x = "UMAP_1", y = "UMAP_2") + theme_bw(base_size = 8)
  ggsave(file.path(umap_dir, sprintf("lemur_%s.png", make.names(v))), p, width = 7, height = 5.5, dpi = 300)
}

# ── DEG: DT vs CB within tumour cells (LEMUR neighbourhoods) ────────────────────────────
de <- as.data.frame(rowData(fit)); de$gene <- rownames(de)
nei <- find_de_neighborhoods(fit, group_by = vars(slide),
                             de_mat = SummarizedExperiment::assay(fit, "DE"))
write.csv(nei, file.path(out_dir, "de_neighbourhoods.csv"), row.names = FALSE)
top <- nei %>% filter(!is.na(adj_pval), adj_pval < 0.05) %>% arrange(desc(abs(lfc)))
write.csv(top, file.path(out_dir, "de_DT_vs_CB.csv"), row.names = FALSE)

if (nrow(nei) > 0) {
  p <- ggplot(nei, aes(lfc, -log10(pmax(adj_pval, 1e-300)),
                       colour = adj_pval < 0.05 & abs(lfc) > 0.5)) +
    geom_point(size = 0.8) + scale_colour_manual(values = c("grey60", "red"), guide = "none") +
    labs(title = "LEMUR neighbourhood DE: DT vs CB", x = "log2FC", y = "-log10 adj p") +
    theme_bw(base_size = 9)
  ggsave(file.path(deg_dir, "volcano_DT_vs_CB.png"), p, width = 6, height = 5, dpi = 300)
}
# Per-cell LFC of top DE genes on the LEMUR UMAP (blue/white/red, centred on 0)
for (g in head(top$name, 12)) {
  df$lfc_g <- SummarizedExperiment::assay(fit, "DE")[g, ]
  p <- ggplot(df, aes(lemur_umap1, lemur_umap2, colour = lfc_g)) + geom_point(size = 0.2) +
    scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "LFC") +
    labs(title = paste(g, "— DT vs CB LFC")) + theme_bw(base_size = 8)
  ggsave(file.path(deg_dir, sprintf("lfc_umap_%s.png", make.names(g))), p, width = 6, height = 5, dpi = 300)
}
cat("Done. Outputs in", out_dir, "\n")

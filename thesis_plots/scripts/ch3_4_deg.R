#!/usr/bin/env Rscript
# thesis_plots/scripts/ch3_4_deg.R
# -----------------------------------------------------------------------------
# Thesis Chapter 3, section 4: tumour pseudobulk DE (Pre vs Post), comparison with
# the public radical-prostatectomy (RP) cohort, and cohort B vs A GSEA.
# Re-implements the plots from saved result tables (no DESeq2 model is refitted;
# vst() is recomputed on the saved dds objects for the heatmaps, as the originals did).
#
# Reproduces (originals):
#   2_volcano_DT_vs_CB      5.3.DESeq2_results/paired/png/2_volcano_DT_vs_CB.png
#                           (5.3.1.redraw_volcano_paired.R + 5.3.0.volcano_plot.R)
#   2_volcano_Post_vs_Pre   5.5.public_data_compare/png/2_volcano_Post_vs_Pre.png (5.5.public_data_compare.R)
#   4_heatmap_top_DEGs      5.3.DESeq2_results/paired/png/4_heatmap_top_DEGs.png (5.3.3.redraw_heatmap_paired.R)
#                           + alternative: 5.5.public_data_compare/png/4_heatmap_top_DEGs.png (5.5)
#   6_venn_Post_vs_DT       5.5.public_data_compare/png/6_venn_Post_vs_DT.png (5.5; "this study" set switched to the headline paired result)
#   7_venn_Pre_vs_CB        5.5.public_data_compare/png/7_venn_Pre_vs_CB.png  (5.5; "this study" set switched to the headline paired result)
#   enrich_cohortB_vs_A_DT_allgenes_dotplot
#                           5.3.DESeq2_results/paired/enrich_cohortB_vs_A_DT_allgenes_dotplot.pdf
#                           (5.3.1.integrate_DESeq2_deg.R, functions.R::pathwayenrich_dotplot)
#
# Inputs:
#   ~/VisHD/5.3.DESeq2_results/paired/deseq2_res_DT_vs_CB.Rds
#   ~/VisHD/5.3.DESeq2_results/paired/deseq2_dds.Rds
#   ~/VisHD/5.3.DESeq2_results/paired/enrich_cohortB_vs_A_DT_allgenes.Rds
#   ~/VisHD/5.5.public_data_compare/deseq2_res_Post_vs_Pre.Rds
#   ~/VisHD/5.5.public_data_compare/deseq2_dds.Rds
#
# Outputs (thesis_plots/chapter 3/4/ and .../source_data/<same name>.csv):
#   (sizes width x height; guide lists height x width)
#   volcano_paired_post_vs_pre.pdf                 5 x 4 cm
#   volcano_public_rp_post_vs_pre.pdf              5 x 4 cm
#   heatmap_top_degs_paired_post_vs_pre.pdf        12 x 4 cm
#   venn_up_in_post_this_study_vs_public.pdf       3.5 x 3.5 cm
#   venn_up_in_pre_this_study_vs_public.pdf        3.5 x 3.5 cm
#   gsea_dotplot_cohort_b_vs_a_post_allgenes.pdf   10 x 7.5 cm
#   source_data: one CSV per PDF (+ venn_overlap_summary.csv)
#   Supplementary (thesis_plots/chapter 3/supplementary/ + source_data/):
#   heatmap_top_degs_public_rp_post_vs_pre.pdf     8 x 13 cm  (public RP cohort)
#
# Run:
#   cd /scratch/pawsey1172/sweng/VisHD && sbatch --mem=30G --time=0:30:00 thesis_plots/run_thesis.slurm scripts/ch3_4_deg.R
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)    # before DESeq2 so rlang comes from the system library
  library(DESeq2, lib.loc = "~/R_Library/4.5")
  library(ggplot2)
  library(ggrepel)
  library(ggforce)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")

SEC  <- "4"
out  <- chapter_dir(SEC)
p53  <- path.expand("~/VisHD/5.3.DESeq2_results/paired")
p55  <- path.expand("~/VisHD/5.5.public_data_compare")
LFC  <- 1.25; PADJ <- 0.05                # Venn "Up" sets (as 5.5); volcanoes use volcano_thesis() (|log2FC| > 1)
pt   <- function(x) x / .pt                # font pt -> ggplot text size

# ── 1. Volcano: this study, paired by sample and subclone (headline) ────────
res53 <- readRDS(file.path(p53, "deseq2_res_DT_vs_CB.Rds"))
v1 <- volcano_thesis(res53, n_label = 20)   # guide rule: padj<0.05 & |log2FC|>1, top 20 per side
save_thesis(v1$plot, file.path(out, "volcano_paired_post_vs_pre.pdf"), 5, 4)
save_source(v1$data, SEC, "volcano_paired_post_vs_pre")

# ── 2. Volcano: public RP cohort (Post vs Pre, paired by patient) ───────────
res55 <- readRDS(file.path(p55, "deseq2_res_Post_vs_Pre.Rds"))
v2 <- volcano_thesis(res55, n_label = 20)
save_thesis(v2$plot, file.path(out, "volcano_public_rp_post_vs_pre.pdf"), 5, 4)
save_source(v2$data, SEC, "volcano_public_rp_post_vs_pre")

# ── Heatmap helper (top 30 up + 30 down by |lfc|/padj, VST z-score, clipped ±3) ─
top_deg_z <- function(dds, res, drop_mt = FALSE, n = 30) {
  sig <- res %>% filter(!is.na(padj), padj < PADJ) %>% mutate(score = abs(log2FoldChange) / padj)
  if (drop_mt) sig <- filter(sig, !grepl("^MT-", gene))
  genes <- bind_rows(sig %>% filter(log2FoldChange > 0) %>% slice_max(score, n = n),
                     sig %>% filter(log2FoldChange < 0) %>% slice_max(score, n = n)) %>% pull(gene)
  m <- t(scale(t(assay(vst(dds, blind = TRUE))[genes, , drop = FALSE])))
  pmin(pmax(m, -3), 3)
}
z_col <- colorRamp2(c(-3, 0, 3), unname(pal_diverging[c("low", "mid", "high")]))
hm_gp <- list(title_gp = gpar(fontsize = 6), labels_gp = gpar(fontsize = 5),
              grid_width = unit(0.25, "cm"), grid_height = unit(0.25, "cm"))
ht_opt$TITLE_PADDING <- unit(1, "mm")

# ── 3. Heatmap: this study, paired (rows = pseudobulks, cols = genes) ──────
dds53 <- readRDS(file.path(p53, "deseq2_dds.Rds"))
meta53 <- as.data.frame(colData(dds53))
# guide size 4 x 12 cm (h x w): top 15 per direction so 5 pt gene names fit; pseudobulk
# row names hidden (Category / Slide / Subclone annotations identify each row)
m53 <- t(top_deg_z(dds53, res53, drop_mt = TRUE, n = 15))
cat53 <- factor(prepost(meta53[rownames(m53), "category_bin"]), levels = c("Pre", "Post"))
sub53 <- sub(".*_sc", "", as.character(meta53[rownames(m53), "sample_subclone"]))
sl53  <- short_slide(sub("_sc.*", "", as.character(meta53[rownames(m53), "sample_subclone"])))
ra <- rowAnnotation(
  Category = cat53, Slide = sl53, Subclone = sub53,
  col = list(Category = pal_category, Slide = pal_slide[unique(sl53)], Subclone = pal_subclone[c("1", "2")]),
  show_annotation_name = FALSE,
  simple_anno_size = unit(0.2, "cm"), annotation_legend_param = hm_gp)
h53 <- Heatmap(m53, name = "Z-score", col = z_col, left_annotation = ra,
               row_labels = short_slide(sub("__(DT|CB)$", "", rownames(m53))),
               show_row_names = FALSE, row_names_gp = gpar(fontsize = 5), column_names_gp = gpar(fontsize = 5, fontface = "italic"),
               column_names_rot = 90, row_split = cat53, row_title_gp = gpar(fontsize = 6),
               clustering_method_rows = "ward.D2", heatmap_legend_param = hm_gp,
               row_dend_width = unit(0.5, "cm"), column_dend_height = unit(0.3, "cm"),
               rect_gp = gpar(col = NA))
save_thesis(h53, file.path(out, "heatmap_top_degs_paired_post_vs_pre.pdf"), 12, 4)
save_source(data.frame(pseudobulk = sub("__(DT|CB)$", "", rownames(m53)), category = cat53,
                       slide = sl53, subclone = sub53, m53, check.names = FALSE),
            SEC, "heatmap_top_degs_paired_post_vs_pre")

# ── 4. Heatmap: public RP cohort (supplementary) ────────────────────
dds55 <- readRDS(file.path(p55, "deseq2_dds.Rds"))
meta55 <- as.data.frame(colData(dds55))
m55 <- top_deg_z(dds55, res55)
grp55 <- factor(as.character(meta55[colnames(m55), "group"]), levels = c("Pre", "Post"))
pat55 <- as.character(meta55[colnames(m55), "sample"])
# TODO move to 00_palettes.R — public RP cohort patients (original used pals::polychrome)
pal_rp_patient <- setNames(as.vector(pals::polychrome(length(unique(pat55)))), sort(unique(pat55)))
ha <- HeatmapAnnotation(
  Group = grp55, Patient = pat55,
  col = list(Group = pal_category, Patient = pal_rp_patient),
  annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 6),
  simple_anno_size = unit(0.2, "cm"), annotation_legend_param = hm_gp)
h55 <- Heatmap(m55, name = "Z-score", col = z_col, top_annotation = ha,
               row_names_gp = gpar(fontsize = 5, fontface = "italic"), column_names_gp = gpar(fontsize = 5),
               column_split = grp55, column_title_gp = gpar(fontsize = 6),
               clustering_method_columns = "ward.D2", heatmap_legend_param = hm_gp,
               row_dend_width = unit(0.5, "cm"), column_dend_height = unit(0.5, "cm"),
               rect_gp = gpar(col = NA))
save_thesis(h55, file.path(chapter_dir("supplementary"), "heatmap_top_degs_public_rp_post_vs_pre.pdf"), 8, 13)
save_source(data.frame(gene = rownames(m55), m55, check.names = FALSE), "supplementary",
            "heatmap_top_degs_public_rp_post_vs_pre")

# ── 5. Venns: public RP vs this study (headline paired DESeq2, res53; the original
#    5.5 Venns used the unpaired 5.3.2.tn_DESeq2 result instead) ─
up <- function(d) d$gene[!is.na(d$padj) & d$padj < PADJ & d$log2FoldChange >  LFC]
dn <- function(d) d$gene[!is.na(d$padj) & d$padj < PADJ & d$log2FoldChange < -LFC]

# Area-proportional two-circle Venn (ggforce): radius ~ sqrt(n), centre distance
# solved so the lens area matches the overlap (circles apart when overlap = 0).
venn2 <- function(a, b, name_a, name_b, fill) {
  na <- length(a); nb <- length(b); nab <- length(intersect(a, b))
  ra <- sqrt(na / pi); rb <- sqrt(nb / pi)
  lens <- function(d) {
    if (d >= ra + rb) return(0); if (d <= abs(ra - rb)) return(pi * min(ra, rb)^2)
    ra^2 * acos((d^2 + ra^2 - rb^2) / (2 * d * ra)) + rb^2 * acos((d^2 + rb^2 - ra^2) / (2 * d * rb)) -
      0.5 * sqrt((-d + ra + rb) * (d + ra - rb) * (d - ra + rb) * (d + ra + rb))
  }
  dd <- if (nab == 0) (ra + rb) * 1.08 else
    uniroot(function(d) lens(d) - nab, c(abs(ra - rb) + 1e-6, ra + rb - 1e-6))$root
  circ <- data.frame(set = c(name_a, name_b), x0 = c(0, dd), y0 = 0, r = c(ra, rb))
  xa_only <- if (nab == 0) 0 else (dd - rb - ra) / 2      # midpoint of the part of A outside B
  xb_only <- if (nab == 0) dd else (ra + dd + rb) / 2
  num <- data.frame(x = c(xa_only, xb_only, (dd - rb + ra) / 2), y = 0,
                    n = c(na - nab, nb - nab, nab), region = c("A only", "B only", "Both"))
  if (nab == 0) num <- num[1:2, ]
  # Narrow lens (tiny overlap): lift the overlap count above the circles with a leader line
  lead <- NULL
  if (nab > 0 && (ra + rb - dd) < 0.3 * min(ra, rb)) {
    xl <- num$x[3]; yl <- max(ra, rb) * 0.75
    lead <- data.frame(x = xl, y = 0, xend = xl, yend = yl * 0.92)
    num$y[3] <- yl
  }
  p <- ggplot() +
    geom_circle(data = circ, aes(x0 = x0, y0 = y0, r = r, fill = set), alpha = 0.45,
                colour = "black", linewidth = 0.25) +
    {if (!is.null(lead)) geom_segment(data = lead, aes(x, y, xend = xend, yend = yend), linewidth = 0.2)} +
    geom_text(data = num, aes(x, y, label = n), size = pt(6), vjust = ifelse(num$region == "Both" & !is.null(lead), 0, 0.5)) +
    geom_text(data = circ, aes(x0, -r - max(r) * 0.12, label = set), size = pt(5), vjust = 1) +
    scale_fill_manual(values = setNames(fill, c(name_a, name_b)), guide = "none") +
    coord_fixed(clip = "off") + theme_void() +
    theme(plot.background = element_rect(fill = "transparent", colour = NA),
          plot.margin = margin(2, 6, 10, 6))
  src <- data.frame(gene = union(a, b)) %>%
    mutate(gene_set = ifelse(gene %in% a & gene %in% b, paste(name_a, "&", name_b),
                             ifelse(gene %in% a, name_a, name_b))) %>% arrange(gene_set, gene)
  list(plot = p, data = src, summary = data.frame(set_a = name_a, set_b = name_b,
                                                  n_a = na, n_b = nb, n_overlap = nab))
}
A_PUB <- "Public RP cohort"; A_OUR <- "This study"
vp <- venn2(up(res55), up(res53), paste0("Up in Post\n(", A_PUB, ")"), paste0("Up in Post\n(", A_OUR, ")"),
            c(scales::muted(pal_category[["Post"]], l = 75, c = 40), pal_category[["Post"]]))
save_thesis(vp$plot, file.path(out, "venn_up_in_post_this_study_vs_public.pdf"), 3.5, 3.5)
save_source(vp$data, SEC, "venn_up_in_post_this_study_vs_public")
vq <- venn2(dn(res55), dn(res53), paste0("Up in Pre\n(", A_PUB, ")"), paste0("Up in Pre\n(", A_OUR, ")"),
            c(scales::muted(pal_category[["Pre"]], l = 80, c = 30), pal_category[["Pre"]]))
save_thesis(vq$plot, file.path(out, "venn_up_in_pre_this_study_vs_public.pdf"), 3.5, 3.5)
save_source(vq$data, SEC, "venn_up_in_pre_this_study_vs_public")
save_source(rbind(vp$summary, vq$summary), SEC, "venn_overlap_summary")

# ── 6. GSEA dotplot: cohort B vs A, Post cells, all genes ranked by log2FC ──
enr <- readRDS(file.path(p53, "enrich_cohortB_vs_A_DT_allgenes.Rds"))
pg  <- pathwayenrich_dotplot(enr, tempfile(fileext = ".pdf"), wrap = 40)
pg$layers[[1]]$aes_params$linewidth <- 0.25
pg <- pg + scale_colour_gradient(low = pal_diverging[["high"]], high = pal_diverging[["low"]], name = "Adjusted p") +
  scale_size_continuous(range = c(0.5, 2.5), name = "Set size") +
  facet_grid(geneset ~ ., scales = "free_y", space = "free_y", drop = TRUE,
             labeller = as_labeller(c(Hallmark = "Hallmark", C5 = "C5", C6 = "C6", Archetype = "Archetype",
                                      MetaProgMalignant = "Malignant\nmetaprograms"))) +
  labs(x = "NES", y = NULL)
pg <- thesis_style(pg) + theme(strip.text.y = element_text(angle = 0, size = 5),
                               panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3),
                               panel.grid.major = element_line(colour = "grey92", linewidth = 0.2))
save_thesis(pg, file.path(out, "gsea_dotplot_cohort_b_vs_a_post_allgenes.pdf"), 10, 7.5)
save_source(pg$data %>% select(geneset, ID, NES, setSize, p.adjust), SEC,
            "gsea_dotplot_cohort_b_vs_a_post_allgenes")

message("Section 4 done.")

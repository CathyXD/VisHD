# thesis_plots/scripts/ch3_6_normal_annotation.R
# -----------------------------------------------------------------------------
# Purpose : Chapter 3 section 6 — final normal-cell annotation of the integrated
#           normal-cell object: (a) marker DotPlot by final annotation,
#           (b) batch-corrected UMAP coloured by final annotation,
#           (c) per slide x Pre/Post cell count of each annotation (boxplot).
#
# Reproduces (8.5.1.additional_analysis.R, sections 0, 1, 3c):
#   8.4.final_clear_normal_integration/final_annotation_analysis/0_marker_list_dotplot.png
#   8.4.final_clear_normal_integration/final_annotation_analysis/1_final_annotation_DimPlot.png
#   8.4.final_clear_normal_integration/final_annotation_analysis/3c_final_annotation_count_boxplot.png
#
# Input   : ~/VisHD/8.4.final_clear_normal_integration/normal_srt_final_anno.qs2
#             (4.8 GB; assay SCT, reduction pearsonbatchumap, meta cell_ID/slide/category)
#           ~/VisHD/8.4.final_clear_normal_integration/final_annotation.csv
#             (cell_ID -> final_annotation; LEGACY labels, passed through relabel_celltype())
#
# Output  : ~/VisHD/thesis_plots/chapter 3/6/
#             dotplot_normal_marker_expression_by_cell_type.pdf  (18 x 5 cm, width x height)
#             umap_normal_cells_by_cell_type.pdf                 (6 x 5 cm)
#             boxplot_normal_cell_count_by_cell_type.pdf         (7 x 6 cm)
#           ~/VisHD/thesis_plots/chapter 3/6/source_data/
#             dotplot_normal_marker_expression_by_cell_type.csv  (Seurat DotPlot data:
#               marker_group, gene, cell_type, avg_exp, avg_exp_scaled, pct_exp)
#             umap_normal_cells_by_cell_type.csv   (per cell: cell_ID, slide, category, UMAP_1, UMAP_2, cell_type)
#             boxplot_normal_cell_count_by_cell_type.csv (slide, category, cell_type, n, prop)
#
# Notes   : The heavy object is loaded only if the dotplot/UMAP source CSVs are
#           missing (or FORCE=1); the plots are then drawn from the source CSVs.
#           category CB* -> Pre, otherwise Post (as 8.5 cat2).
#
# Run     : cd /scratch/pawsey1172/sweng/VisHD &&
#           sbatch --mem=200G --time=2:00:00 thesis_plots/run_thesis.slurm scripts/ch3_6_normal_annotation.R
# -----------------------------------------------------------------------------
source("~/VisHD/thesis_plots/R/00_thesis_helpers.R")
suppressPackageStartupMessages({ library(Seurat); library(qs2); library(dplyr); library(tidyr) })

sec <- "6"
out <- chapter_dir(sec)
nm_dot  <- "dotplot_normal_marker_expression_by_cell_type"
nm_umap <- "umap_normal_cells_by_cell_type"
nm_box  <- "boxplot_normal_cell_count_by_cell_type"
src <- function(n) file.path(out, "source_data", paste0(n, ".csv"))

celltype_levels <- c("CAF", "Smooth muscle", "Endo/Pericyte", "Macrophages",
                     "B/T cells", "Plasma", "Epithelial", "SVEC", "Glial cells")

# Marker panels exactly as 8.5 section 0; panel names made readable/canonical
marker_list <- list(
  "CAF"           = c("COL1A1", "COL1A2", "DCN", "LUM", "SFRP4"),
  "Smooth muscle" = c("ACTA2", "MYH11", "TAGLN", "CNN1", "DES"),
  "Endo/Pericyte" = c("RGS5", "NOTCH3", "MCAM", "BCAM", "PDGFRB"),
  "Macrophages"   = c("CD68", "CD163", "CSF1R", "C1QA", "MS4A7"),
  "T cells"       = c("TRAC", "TRBC2", "IL7R", "IL32", "IKZF1"),
  "B cells"       = c("MS4A1", "CD79A", "CD79B", "CD19", "BANK1"),
  "Plasma"        = c("MZB1", "JCHAIN", "XBP1", "IGHG1", "TXNDC5"),
  "Epithelial"    = c("KRT5", "KRT15", "KRT17", "TACSTD2", "CLDN4"),
  "SVEC"          = c("SEMG1", "SEMG2", "MUC6", "PIP", "PATE1"),
  "Glial cells"   = c("S100B", "NRXN1", "SCN7A", "PMP22", "PTGDS")
)

# ── Stage 1: heavy object -> light source CSVs ────────────────────────────────
if (Sys.getenv("FORCE") == "1" || !file.exists(src(nm_dot)) || !file.exists(src(nm_umap))) {
  srt <- qs_read(path.expand("~/VisHD/8.4.final_clear_normal_integration/normal_srt_final_anno.qs2"))
  anno <- read.csv(path.expand("~/VisHD/8.4.final_clear_normal_integration/final_annotation.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE)
  rownames(anno) <- anno$cell_ID
  srt$final_annotation <- factor(relabel_celltype(anno[srt$cell_ID, "final_annotation"]),
                                 levels = celltype_levels)
  cat("NA final_annotation:", sum(is.na(srt$final_annotation)), "/", ncol(srt), "\n")
  print(table(srt$category, useNA = "ifany"))

  emb <- Embeddings(srt, "pearsonbatchumap")
  umap_df <- data.frame(cell_ID   = srt$cell_ID[rownames(emb)],
                        slide     = srt$slide[rownames(emb)],
                        category  = ifelse(startsWith(as.character(srt$category[rownames(emb)]), "CB"),
                                           "Pre", "Post"),
                        UMAP_1    = emb[, 1], UMAP_2 = emb[, 2],
                        cell_type = as.character(srt$final_annotation[rownames(emb)]),
                        stringsAsFactors = FALSE)
  save_source(umap_df, sec, nm_umap)

  feats <- lapply(marker_list, function(g) intersect(g, rownames(srt[["SCT"]])))
  feats <- feats[lengths(feats) > 0]
  d <- DotPlot(srt, features = feats, group.by = "final_annotation", assay = "SCT")$data
  dot_df <- data.frame(marker_group = as.character(d$feature.groups),
                       gene = as.character(d$features.plot),
                       cell_type = as.character(d$id),
                       avg_exp = d$avg.exp, avg_exp_scaled = d$avg.exp.scaled,
                       pct_exp = d$pct.exp)
  save_source(dot_df, sec, nm_dot)
  rm(srt); invisible(gc())
}

umap_df <- read.csv(src(nm_umap), check.names = FALSE, stringsAsFactors = FALSE)
dot_df  <- read.csv(src(nm_dot),  check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(na.omit(unique(umap_df$cell_type)) %in% names(pal_celltype)))

# ── (a) marker DotPlot ────────────────────────────────────────────────────────
dot_df$marker_group <- factor(dot_df$marker_group, levels = names(marker_list))
dot_df$gene      <- factor(dot_df$gene, levels = unique(unlist(marker_list)))
dot_df$cell_type <- factor(dot_df$cell_type, levels = celltype_levels)
p_dot <- ggplot(dot_df, aes(gene, cell_type)) +
  geom_point(aes(size = pct_exp, colour = avg_exp_scaled)) +
  facet_grid(~ marker_group, scales = "free_x", space = "free_x") +
  scale_size_area(max_size = 2.5, name = "Percent expressed") +
  scale_colour_gradient2(low = pal_diverging["low"], mid = pal_diverging["mid"],
                         high = pal_diverging["high"], midpoint = 0,
                         name = "Average expression") +
  labs(x = NULL, y = NULL)
p_dot <- thesis_style(p_dot) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        strip.text = element_text(size = 5, margin = margin(1, 1, 1, 1)),
        panel.spacing = unit(0.5, "mm"),
        panel.border = element_rect(fill = NA, colour = "grey70", linewidth = 0.2))
save_thesis(p_dot, file.path(out, paste0(nm_dot, ".pdf")), 18, 5)

# ── (b) UMAP by final annotation ──────────────────────────────────────────────
set.seed(1)
ud <- umap_df[!is.na(umap_df$cell_type), ]
ud <- ud[sample(nrow(ud)), ]
ud$cell_type <- factor(ud$cell_type, levels = celltype_levels)
p_umap <- ggplot(ud, aes(UMAP_1, UMAP_2, colour = cell_type)) +
  geom_point(size = 0.08, stroke = 0, shape = 16) +
  scale_colour_manual(values = pal_celltype, name = "Cell type") +
  guides(colour = guide_legend(override.aes = list(size = 1.5))) +
  labs(x = "UMAP 1", y = "UMAP 2")
p_umap <- rasterise_points(thesis_style(p_umap))
save_thesis(p_umap, file.path(out, paste0(nm_umap, ".pdf")), 6, 5)

# ── (c) Cell count per slide x category ───────────────────────────────────────
comp <- umap_df %>%
  filter(!is.na(cell_type)) %>%
  count(slide, category, cell_type) %>%
  group_by(slide, category) %>% mutate(prop = n / sum(n)) %>% ungroup() %>%
  complete(slide, category, cell_type, fill = list(n = 0, prop = 0))
save_source(comp, sec, nm_box)
comp$category <- factor(comp$category, levels = c("Pre", "Post"))
ord <- comp %>% group_by(cell_type) %>% summarise(m = median(n)) %>% arrange(desc(m)) %>% pull(cell_type)
comp$cell_type <- factor(comp$cell_type, levels = ord)
set.seed(1)
p_box <- ggplot(comp, aes(cell_type, n)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, fill = NA) +
  geom_jitter(aes(colour = slide, shape = category), width = 0.15, height = 0,
              size = 0.9, alpha = 0.85) +
  scale_colour_manual(values = pal_slide, name = "Slide") +
  scale_shape_manual(values = c(Pre = 16, Post = 17), name = "Category") +
  labs(x = NULL, y = "Cell count (per slide x category)")
p_box <- rasterise_points(thesis_style(p_box)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_thesis(p_box, file.path(out, paste0(nm_box, ".pdf")), 7, 6)

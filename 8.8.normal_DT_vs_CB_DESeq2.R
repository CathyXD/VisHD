#!/usr/bin/env Rscript
# 8.8.normal_DT_vs_CB_DESeq2.R
# Pseudobulk DESeq2 of DT (post-treatment) vs CB (pre-treatment) in NORMAL cells,
# input = 8.4 object (normal_srt_final_anno.qs2). Followed by GO GSEA (C5: GOBP/GOCC/GOMF).
#
# Pseudobulk unit = slide x final_annotation x category_bin (CB1/CB2 -> "CB").
#   A. Overall model  : ~ slide + final_annotation + category_bin ; contrast DT vs CB
#      (cell-type-adjusted effect of treatment across all normal cell types)
#   B. Per cell type  : ~ slide + category_bin within each final_annotation, using
#      only slides that have both CB and DT pseudobulks for that cell type
# Positive log2FC = higher in DT.

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(Matrix)
  library(dplyr)
  library(tibble)
  library(DESeq2, lib.loc = "~/R_Library/4.5")
  library(ggplot2)
  library(ggrepel)
  library(clusterProfiler)
})
source("~/VisHD/functions.R")   # pathwayenrich_dotplot()

# ── Config ────────────────────────────────────────────────────────────────────
base_dir  <- "~/VisHD"
in_f      <- file.path(base_dir, "8.4.final_clear_normal_integration", "normal_srt_final_anno.qs2")
outdir    <- file.path(base_dir, "8.8.normal_DT_vs_CB_DESeq2")
png_dir   <- file.path(outdir, "png")
dir.create(png_dir, showWarnings = FALSE, recursive = TRUE)

min_cells    <- 10   # min cells per pseudobulk
min_slides   <- 3    # min slides with both CB and DT for a per-cell-type test
lfc_cut      <- 0.5
padj_cut     <- 0.05

# GO term sets from MSigDB C5 (tibble: gs_name, gene_symbol)
C5 <- readRDS(file.path(base_dir, "C5.Rds"))
go_sets <- lapply(c(GOBP = "^GOBP_", GOCC = "^GOCC_", GOMF = "^GOMF_"), function(p) {
  d <- C5[grepl(p, C5$gs_name), c("gs_name", "gene_symbol")]
  setNames(as.data.frame(d), c("term", "gene"))
})

# ── 1. Load and pseudobulk ────────────────────────────────────────────────────
srt <- qs_read(in_f)
meta <- srt@meta.data %>%
  mutate(category_bin = case_when(category == "DT" ~ "DT",
                                  grepl("^CB", category) ~ "CB",
                                  TRUE ~ NA_character_)) %>%
  filter(!is.na(category_bin), !is.na(final_annotation), final_annotation != "Removed")
cat("Cells used:", nrow(meta), "\n")
print(table(meta$final_annotation, meta$category_bin))

counts <- GetAssayData(srt, assay = "Spatial", layer = "counts")[, rownames(meta)]
rm(srt); invisible(gc())

meta$group <- paste(meta$slide, meta$final_annotation, meta$category_bin, sep = "__")
G <- sparse.model.matrix(~ 0 + factor(meta$group))
colnames(G) <- sub("^factor\\(meta\\$group\\)", "", colnames(G))
pb_counts <- as.matrix(counts %*% G)

pb_meta <- meta %>%
  group_by(group) %>%
  summarise(slide = dplyr::first(slide), final_annotation = dplyr::first(final_annotation),
            category_bin = dplyr::first(category_bin), n_cells = n(), .groups = "drop") %>%
  filter(n_cells >= min_cells) %>%
  column_to_rownames("group")
pb_counts <- pb_counts[, rownames(pb_meta), drop = FALSE]
cat(ncol(pb_counts), "pseudobulks after n_cells >=", min_cells, "\n")
write.csv(pb_meta %>% rownames_to_column("group"), file.path(outdir, "pseudobulk_meta.csv"), row.names = FALSE)

# ── 2. Helpers ────────────────────────────────────────────────────────────────
run_deseq <- function(counts, meta, design, sf_type = "ratio") {
  keep <- rowSums(counts >= 10) >= max(2, floor(ncol(counts) / 5))
  meta$category_bin <- factor(meta$category_bin, levels = c("CB", "DT"))
  dds <- DESeqDataSetFromMatrix(counts[keep, , drop = FALSE], colData = meta, design = design)
  dds <- DESeq(dds, sfType = sf_type, parallel = FALSE)
  res <- as.data.frame(results(dds, contrast = c("category_bin", "DT", "CB"), alpha = padj_cut)) %>%
    rownames_to_column("gene") %>% arrange(padj)
  list(dds = dds, res = res)
}

run_go_gsea <- function(res) {
  r <- res %>% filter(!is.na(stat)) %>% distinct(gene, .keep_all = TRUE) %>% arrange(dplyr::desc(stat))
  gl <- setNames(r$stat, r$gene)
  lapply(go_sets, function(gs)
    tryCatch(GSEA(gl, TERM2GENE = gs, minGSSize = 10, maxGSSize = 500, pvalueCutoff = 1,
                  eps = 0, verbose = FALSE),
             error = function(e) NULL))
}

go_table <- function(enrich_list) {
  bind_rows(lapply(names(enrich_list), function(nm) {
    e <- enrich_list[[nm]]
    if (is.null(e) || nrow(e@result) == 0) return(NULL)
    cbind(collection = nm, e@result)
  }))
}

volcano <- function(res, title) {
  res %>% filter(!is.na(pvalue)) %>%
    mutate(sig = !is.na(padj) & padj < padj_cut & abs(log2FoldChange) > lfc_cut,
           direction = case_when(sig & log2FoldChange > 0 ~ "Up in DT",
                                 sig & log2FoldChange < 0 ~ "Up in CB", TRUE ~ "NS"),
           label = ifelse(sig & rank(padj) <= 40, gene, NA_character_)) %>%
    ggplot(aes(log2FoldChange, -log10(pvalue + 1e-300), colour = direction, label = label)) +
    geom_point(size = 0.8, alpha = 0.7) +
    geom_text_repel(size = 2.5, max.overlaps = 25, na.rm = TRUE) +
    scale_colour_manual(values = c(NS = "grey70", `Up in DT` = "firebrick", `Up in CB` = "royalblue")) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
    labs(title = title, x = "log2FC (DT vs CB)", y = "-log10(p)") +
    theme_classic()
}

# ── 3. A. Overall model ───────────────────────────────────────────────────────
# Run with the default median-of-ratios size factors ("overall") and with
# sfType = "poscounts" ("overall_poscounts"), which is robust to the many zeros
# in pseudobulk counts that leave few genes usable for the ratio estimator.
sf_dirs <- c(ratio = "overall", poscounts = "overall_poscounts")
for (sf_type in names(sf_dirs)) {
  sf <- sf_dirs[[sf_type]]
  cat("\n[A] Overall: ~ slide + final_annotation + category_bin, sfType =", sf_type, "\n")
  A <- run_deseq(pb_counts, pb_meta, ~ slide + final_annotation + category_bin, sf_type)
  outA <- file.path(outdir, sf); dir.create(outA, showWarnings = FALSE)
  saveRDS(A$dds, file.path(outA, "deseq2_dds.Rds"))
  write.csv(A$res, file.path(outA, "deseq2_res.csv"), row.names = FALSE)
  cat("  DEGs:", sum(A$res$padj < padj_cut & abs(A$res$log2FoldChange) > lfc_cut, na.rm = TRUE),
      " (up in DT:", sum(A$res$padj < padj_cut & A$res$log2FoldChange > lfc_cut, na.rm = TRUE), ")\n")
  cat("  size factors range:", signif(range(sizeFactors(A$dds)), 3), "\n")
  ggsave(file.path(png_dir, paste0("A_volcano_", sf, ".png")),
         volcano(A$res, paste0("Normal cells, DT vs CB (adj. slide + cell type; ", sf_type, ")")),
         width = 7, height = 5, dpi = 200)

  vsd <- vst(A$dds, blind = TRUE)
  pca <- plotPCA(vsd, intgroup = c("category_bin", "final_annotation", "slide"), returnData = TRUE)
  pv  <- round(100 * attr(pca, "percentVar"))
  ggsave(file.path(png_dir, paste0("A_PCA_", sf, ".png")),
         ggplot(pca, aes(PC1, PC2, colour = final_annotation, shape = category_bin)) +
           geom_point(size = 3) +
           labs(x = paste0("PC1: ", pv[1], "%"), y = paste0("PC2: ", pv[2], "%")) + theme_classic(),
         width = 8, height = 6, dpi = 200)

  enrA <- run_go_gsea(A$res)
  saveRDS(enrA, file.path(outA, "GO_gsea.Rds"))
  write.csv(go_table(enrA), file.path(outA, "GO_gsea.csv"), row.names = FALSE)
  pathwayenrich_dotplot(enrA, file.path(png_dir, paste0("A_GO_GSEA_dotplot_", sf, ".pdf")))
}

# ── 4. B. Per cell type ───────────────────────────────────────────────────────
cat("\n[B] Per cell type: ~ slide + category_bin\n")
outB <- file.path(outdir, "per_celltype"); dir.create(outB, showWarnings = FALSE)
summ <- list(); go_all <- list()
for (ct in sort(unique(pb_meta$final_annotation))) {
  m <- pb_meta %>% filter(final_annotation == ct)
  both <- m %>% group_by(slide) %>% filter(n_distinct(category_bin) == 2) %>% pull(slide) %>% unique()
  if (length(both) < min_slides) {
    cat("  ", ct, ": skipped (", length(both), " slides with both CB and DT)\n", sep = ""); next
  }
  m <- m %>% filter(slide %in% both)
  B <- run_deseq(pb_counts[, rownames(m), drop = FALSE], m, ~ slide + category_bin)
  tag <- gsub("[^A-Za-z0-9]+", "_", ct)
  write.csv(B$res, file.path(outB, paste0("deseq2_res_", tag, ".csv")), row.names = FALSE)
  ggsave(file.path(png_dir, paste0("B_volcano_", tag, ".png")),
         volcano(B$res, paste0(ct, " — DT vs CB (", length(both), " slides)")), width = 7, height = 5, dpi = 200)
  enr <- run_go_gsea(B$res)
  saveRDS(enr, file.path(outB, paste0("GO_gsea_", tag, ".Rds")))
  gt <- go_table(enr); if (!is.null(gt) && nrow(gt)) go_all[[ct]] <- cbind(final_annotation = ct, gt)
  pathwayenrich_dotplot(enr, file.path(png_dir, paste0("B_GO_GSEA_", tag, ".pdf")))
  summ[[ct]] <- data.frame(final_annotation = ct, n_slides = length(both), n_pseudobulk = nrow(m),
    n_up_DT = sum(B$res$padj < padj_cut & B$res$log2FoldChange >  lfc_cut, na.rm = TRUE),
    n_up_CB = sum(B$res$padj < padj_cut & B$res$log2FoldChange < -lfc_cut, na.rm = TRUE))
  cat("  ", ct, ": ", summ[[ct]]$n_up_DT, " up DT / ", summ[[ct]]$n_up_CB, " up CB\n", sep = "")
}
write.csv(bind_rows(summ), file.path(outB, "DEG_summary.csv"), row.names = FALSE)
write.csv(bind_rows(go_all), file.path(outB, "GO_gsea_all_celltypes.csv"), row.names = FALSE)

message("\nDone. Results in: ", outdir)

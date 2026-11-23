#!/usr/bin/env Rscript
# PN_paper/pseudobulk_TIS_heatmap.R   (run-once)
# Heatmap of TIS gene z-scores across the slide x Pre/Post pseudobulks of pseudobulk_signature.R
# (all cells). Rows = TIS genes sliced by functional group; columns = pseudobulks ordered by TIS
# z-score. Column annotations (top -> bottom): TIS z-score (points), 3-group Gaussian-mixture
# TIS cluster of that score, LuPSMA status (Pre = CB, Post = DT).
# HLA-E / HLA-DQA1 / HLA-DRB1 are not on the Visium HD panel; NKG7 is placed with CD8 T cell.
# Outputs: PN_paper/pseudobulk/TIS_heatmap.pdf (5 x 5 cm) + TIS_heatmap_zscore.csv
#          + TIS_heatmap_columns.csv
#
#   Rscript ~/VisHD/PN_paper/pseudobulk_TIS_heatmap.R

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(mclust)
})

pb_dir <- path.expand("~/VisHD/PN_paper/pseudobulk")
pb     <- readRDS(file.path(pb_dir, "pseudobulk_counts.rds"))
counts <- pb$counts; meta <- as.data.frame(pb$meta)

# Same transform and TIS score as pseudobulk_signature.R: log-CPM, per-gene z across pseudobulks,
# score = mean z of the TIS genes present
lcpm <- log2(t(t(counts) / colSums(counts)) * 1e6 + 1)
z    <- t(scale(t(lcpm[rowSums(lcpm) > 0, ])))
sig_TIS <- c("PSMB10", "HLA-DQA1", "HLA-DRB1", "CMKLR1", "CCL5", "CXCL9",
             "CD27", "CXCR6", "IDO1", "STAT1", "TIGIT", "LAG3",
             "CD274", "PDCD1LG2", "CD276", "HLA-E", "CD8A", "NKG7")
tis_used <- intersect(sig_TIS, rownames(z))
message("TIS genes found: ", length(tis_used), "/18; missing: ",
        paste(setdiff(sig_TIS, tis_used), collapse = ", "))
meta$TIS_score <- colMeans(z[tis_used, meta$id, drop = FALSE])

# Gaussian mixture (mclust, G = 3) on the TIS score; components named by their mean
set.seed(1)
gm <- Mclust(meta$TIS_score, G = 3, verbose = FALSE)
rank_lab <- c("LOW", "INT", "HIGH")[rank(gm$parameters$mean)]
meta$TIS_cluster      <- factor(rank_lab[gm$classification], levels = c("HIGH", "INT", "LOW"))
meta$TIS_cluster_prob <- apply(gm$z, 1, max)
message("Mclust model ", gm$modelName, "; cluster sizes: ",
        paste(names(table(meta$TIS_cluster)), table(meta$TIS_cluster), collapse = ", "))

meta$status <- factor(ifelse(meta$group == "CB", "Pre", "Post"), levels = c("Pre", "Post"))
meta$label  <- paste(as.integer(meta$patient), meta$status)
meta <- meta[order(-meta$TIS_score), ]

# Rows: functional groups (order as requested; genes absent from the panel dropped)
groups <- list(
  "CD8 T cell"             = c("HLA-E", "CD8A", "NKG7"),
  "Immune\ncheckpoints"    = c("TIGIT", "LAG3", "CD274", "PDCD1LG2", "CD276"),
  "IFNG\nresponse"         = c("CCL5", "CXCL9", "CD27", "CXCR6", "IDO1", "STAT1"),
  "Antigen\npresentation"  = c("PSMB10", "HLA-DQA1", "CMKLR1")
)
row_df <- data.frame(gene = unlist(groups), group = rep(names(groups), lengths(groups)))
row_df <- row_df[row_df$gene %in% rownames(z), ]
row_df$group <- factor(row_df$group, levels = names(groups))

mat <- z[row_df$gene, meta$id, drop = FALSE]
colnames(mat) <- meta$label

# Source data
write.csv(data.frame(gene = row_df$gene, group = gsub("\n", " ", row_df$group), mat, check.names = FALSE),
          file.path(pb_dir, "TIS_heatmap_zscore.csv"), row.names = FALSE)
write.csv(meta[, c("label", "sample", "status", "n_cells", "TIS_score", "TIS_cluster",
                   "TIS_cluster_prob")],
          file.path(pb_dir, "TIS_heatmap_columns.csv"), row.names = FALSE)

# Plot
fs <- 4.5
col_status  <- c(Pre = "#89CFF0", Post = "#AA4A44")
col_cluster <- c(HIGH = "red", INT = "orange", LOW = "grey30")
top <- HeatmapAnnotation(
  "TIS z-score" = anno_points(meta$TIS_score, size = unit(0.8, "mm"), pch = 16,
                              gp = gpar(col = col_cluster[as.character(meta$TIS_cluster)]),
                              axis_param = list(gp = gpar(fontsize = fs - 1)),
                              height = unit(0.45, "cm")),
  "TIS Cluster"    = meta$TIS_cluster,
  "LuPSMA Status"  = meta$status,
  col = list("TIS Cluster" = col_cluster, "LuPSMA Status" = col_status),
  simple_anno_size = unit(1.5, "mm"), gap = unit(0.4, "mm"),
  annotation_name_gp = gpar(fontsize = fs), annotation_name_side = "left",
  annotation_name_rot = 0, show_legend = FALSE)

col_z <- colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B"))
ht <- Heatmap(mat, name = "z-score", col = col_z, show_heatmap_legend = FALSE,
  top_annotation = top,
  row_split = row_df$group, cluster_rows = FALSE, cluster_columns = FALSE,
  row_title_rot = 0, row_title_gp = gpar(fontsize = fs), row_gap = unit(0.5, "mm"),
  row_names_gp = gpar(fontsize = 4), column_names_gp = gpar(fontsize = 4),
  rect_gp = gpar(col = "white", lwd = 0.3),
  width = unit(2.4, "cm"), height = unit(2.0, "cm"))

# Compact legends, packed by hand into a strip along the bottom of the 5 x 5 cm page
lg_args <- list(title_gp = gpar(fontsize = fs, fontface = "bold"), labels_gp = gpar(fontsize = fs),
                title_position = "leftcenter", grid_height = unit(1.3, "mm"),
                grid_width = unit(1.3, "mm"))
lgd <- packLegend(
  do.call(Legend, c(list(title = "TIS Cluster", labels = names(col_cluster),
                         legend_gp = gpar(fill = col_cluster), nrow = 1), lg_args)),
  do.call(Legend, c(list(title = "LuPSMA Status", labels = names(col_status),
                         legend_gp = gpar(fill = col_status), nrow = 1), lg_args)),
  do.call(Legend, c(list(title = "z-score", col_fun = col_z, at = c(-2, 0, 2),
                         direction = "horizontal", legend_width = unit(1, "cm")),
                    lg_args[setdiff(names(lg_args), "grid_width")])),
  direction = "horizontal", gap = unit(2, "mm"), row_gap = unit(0.8, "mm"),
  max_width = unit(4.8, "cm"))

pdf(file.path(pb_dir, "TIS_heatmap.pdf"), width = 5 / 2.54, height = 5 / 2.54)
draw(ht, heatmap_legend_list = list(lgd), heatmap_legend_side = "bottom",
     legend_gap = unit(1, "mm"), padding = unit(c(1, 1, 1, 1), "mm"))
dev.off()
print(meta[, c("label", "n_cells", "TIS_score", "TIS_cluster", "TIS_cluster_prob")], digits = 3)
message("Done: ", pb_dir)

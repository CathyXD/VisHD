#!/usr/bin/env Rscript
# 6.3.2.clean_groupgene.R   (run-once)
# Cleans the merged groupgene modules (DT-1..DT-5 + CB-only, as built in
# 6.3.1.archetype_module_Jaccard.r) so every gene belongs to exactly one module.
#
# A gene present in >1 module ("shared") is assigned to the module whose unique
# (non-shared) genes it correlates with best: for each module the gene belongs to,
# score = mean cross-sample Spearman r between the gene and that module's unique
# genes; the gene goes to the module with the highest score. Genes with no
# computable score (absent / zero-variance, or no unique genes in any of their
# modules) are dropped and listed.
#
# Reads:  6.3.archetype_module_Jaccard/groupgene.csv (+ merged_module_key.csv check),
#         LUT-245-XX/tumour/tumour_srt.qs2
# Writes: 6.3.archetype_module_Jaccard/clean_groupgene/
#           groupgene_clean.Rds / .csv, shared_gene_assignment.csv,
#           groupgene_correlation_before.png / _after.png
#
#   Rscript 6.3.2.clean_groupgene.R

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
  library(ComplexHeatmap)
  library(circlize)
  library(RColorBrewer)
})

samples <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
             "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
base_dir <- path.expand("~/VisHD")
src_dir  <- file.path(base_dir, "6.3.archetype_module_Jaccard")
outdir   <- file.path(src_dir, "clean_groupgene")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ── Rebuild the merged groupgene (DT-1..5 + CB-only orphans) ─────────────────
gg_df <- read.csv(file.path(src_dir, "groupgene.csv"), stringsAsFactors = FALSE)
mods  <- split(gg_df$gene, gg_df$group)
dt    <- grep("^DT", names(mods), value = TRUE)
orphans   <- setdiff(union(mods[["CB-1"]], mods[["CB-2"]]), unlist(mods[dt]))
groupgene <- c(mods[dt], list("CB-only" = sort(orphans)))
key <- read.csv(file.path(src_dir, "merged_module_key.csv"), stringsAsFactors = FALSE)
stopifnot(all(lengths(groupgene)[key$module] == key$n_genes))
cat("Modules:", paste(names(groupgene), lengths(groupgene), sep = "=", collapse = ", "), "\n")

# ── Cross-sample gene-gene Spearman correlation (SpaNorm data, as in 6.3) ────
all_genes <- unique(unlist(groupgene, use.names = FALSE))
MIN_GENES_DETECTED <- 5      # per cell: min number of group genes with raw count > 0
cor_list <- list()
kept_tbl <- list()
for (s in samples) {
  f <- file.path(base_dir, s, "tumour", "tumour_srt.qs2")
  if (!file.exists(f)) next
  message("Correlating group genes for ", s, " ...")
  srt <- qs_read(f)
  assay <- if ("SpaNorm" %in% Assays(srt)) "SpaNorm" else "Spatial"
  DefaultAssay(srt) <- assay
  if (assay == "Spatial") srt <- NormalizeData(srt, verbose = FALSE)
  g    <- intersect(all_genes, rownames(srt))
  # drop cells with low expression of the group genes: need >= MIN_GENES_DETECTED
  # of them with a non-zero raw count
  det  <- colSums(GetAssayData(srt, assay = "Spatial", layer = "counts")[g, , drop = FALSE] > 0)
  keep <- det >= MIN_GENES_DETECTED
  message("  ", s, ": kept ", sum(keep), " / ", length(keep), " cells")
  kept_tbl[[s]] <- data.frame(sample = s, n_cells = length(keep), n_kept = sum(keep))
  expr <- t(as.matrix(GetAssayData(srt, assay = assay, layer = "data")[g, keep, drop = FALSE]))
  cc   <- suppressWarnings(cor(expr, method = "spearman"))
  cm   <- matrix(NA_real_, length(all_genes), length(all_genes),
                 dimnames = list(all_genes, all_genes))
  cm[rownames(cc), colnames(cc)] <- cc
  cor_list[[s]] <- cm
  rm(srt, expr, cc); gc()
}
write.csv(do.call(rbind, kept_tbl), file.path(outdir, "cells_kept_per_sample.csv"), row.names = FALSE)
cor_sum <- Reduce(`+`, lapply(cor_list, function(m) { m[is.na(m)] <- 0; m }))
cor_n   <- Reduce(`+`, lapply(cor_list, function(m) (!is.na(m)) * 1L))
cor_avg <- cor_sum / cor_n
cor_avg[cor_n == 0] <- NA

# ── Assign shared genes by mean correlation with each module's unique genes ──
cnt    <- table(unlist(groupgene, use.names = FALSE))
shared <- names(cnt)[cnt > 1]
uniq   <- lapply(groupgene, function(x) setdiff(x, shared))
cat(length(shared), "shared genes of", length(all_genes), "\n")

assign_tbl <- do.call(rbind, lapply(shared, function(g) {
  ms <- names(groupgene)[vapply(groupgene, function(x) g %in% x, logical(1))]
  sc <- vapply(ms, function(m) {
    u <- intersect(uniq[[m]], colnames(cor_avg))
    if (!g %in% rownames(cor_avg) || length(u) == 0) return(NA_real_)
    v <- mean(cor_avg[g, u], na.rm = TRUE)
    if (is.nan(v)) NA_real_ else v
  }, numeric(1))
  data.frame(gene = g, modules = paste(ms, collapse = "/"),
             scores = paste0(ms, "=", round(sc, 3), collapse = "; "),
             assigned = if (all(is.na(sc))) NA_character_ else ms[which.max(sc)],
             stringsAsFactors = FALSE)
}))
write.csv(assign_tbl, file.path(outdir, "shared_gene_assignment.csv"), row.names = FALSE)
print(assign_tbl)
if (anyNA(assign_tbl$assigned))
  message("Dropped (no computable score): ", paste(assign_tbl$gene[is.na(assign_tbl$assigned)], collapse = ", "))

groupgene_clean <- lapply(names(groupgene), function(m) {
  keep <- c(uniq[[m]], assign_tbl$gene[which(assign_tbl$assigned == m)])
  groupgene[[m]][groupgene[[m]] %in% keep]            # keep original gene order
})
names(groupgene_clean) <- names(groupgene)
stopifnot(!anyDuplicated(unlist(groupgene_clean, use.names = FALSE)))
cat("Clean module sizes:", paste(names(groupgene_clean), lengths(groupgene_clean), sep = "=", collapse = ", "), "\n")
saveRDS(groupgene_clean, file.path(outdir, "groupgene_clean_shared_only.Rds"))   # before refinement

# ── Refinement: re-check EVERY gene against all modules ───────────────────────
# A gene's score for a module = mean cross-sample r with that module's other genes
# (the gene itself excluded). A gene moves to the module with the highest score if
# that beats its current module by more than MOVE_MARGIN. Scores are recomputed from
# the updated membership each round until nothing moves (or MAX_ITER).
MOVE_MARGIN <- 0
MAX_ITER    <- 10
module_score <- function(gg, g) vapply(names(gg), function(m) {
  u <- intersect(setdiff(gg[[m]], g), colnames(cor_avg))
  if (!g %in% rownames(cor_avg) || length(u) == 0) return(NA_real_)
  v <- mean(cor_avg[g, u], na.rm = TRUE)
  if (is.nan(v)) NA_real_ else v
}, numeric(1))
membership <- function(gg) setNames(rep(names(gg), lengths(gg)), unlist(gg, use.names = FALSE))

original_module <- membership(groupgene_clean)
moves <- list()
converged <- FALSE
for (it in seq_len(MAX_ITER)) {
  member     <- membership(groupgene_clean)
  new_member <- member
  for (g in names(member)) {
    sc   <- module_score(groupgene_clean, g)
    here <- member[[g]]
    if (is.na(sc[[here]])) next
    best <- names(sc)[which.max(sc)]
    if (best != here && sc[[best]] - sc[[here]] > MOVE_MARGIN) {
      new_member[[g]] <- best
      moves[[length(moves) + 1]] <- data.frame(iteration = it, gene = g, from = here, to = best,
                                               r_from = sc[[here]], r_to = sc[[best]],
                                               delta = sc[[best]] - sc[[here]])
    }
  }
  if (identical(new_member, member)) { converged <- TRUE; break }
  groupgene_clean <- lapply(setNames(names(groupgene_clean), names(groupgene_clean)), function(m) {
    gs <- names(new_member)[new_member == m]
    gs[order(match(gs, all_genes))]
  })
  message("Refinement round ", it, ": moved ", sum(new_member != member), " genes")
}
if (!converged) message("Refinement did not converge in ", MAX_ITER, " rounds")
moves_df <- if (length(moves)) do.call(rbind, moves) else data.frame()
write.csv(moves_df, file.path(outdir, "gene_moves.csv"), row.names = FALSE)

final_member <- membership(groupgene_clean)
score_tbl <- do.call(rbind, lapply(names(final_member), function(g) {
  data.frame(gene = g, original_module = original_module[[g]], final_module = final_member[[g]],
             t(round(module_score(groupgene_clean, g), 4)), check.names = FALSE, stringsAsFactors = FALSE)
}))
write.csv(score_tbl, file.path(outdir, "gene_module_correlation.csv"), row.names = FALSE)
cat("Refinement moved", sum(final_member != original_module[names(final_member)]), "genes\n")
cat("Refined module sizes:", paste(names(groupgene_clean), lengths(groupgene_clean), sep = "=", collapse = ", "), "\n")

# drop modules that ended up too small
MIN_MODULE_SIZE <- 10
small <- names(groupgene_clean)[lengths(groupgene_clean) < MIN_MODULE_SIZE]
if (length(small) > 0) {
  message("Removing modules with < ", MIN_MODULE_SIZE, " genes: ",
          paste(small, lengths(groupgene_clean)[small], sep = "=", collapse = ", "))
  groupgene_clean <- groupgene_clean[setdiff(names(groupgene_clean), small)]
}
cat("Final module sizes:", paste(names(groupgene_clean), lengths(groupgene_clean), sep = "=", collapse = ", "), "\n")

saveRDS(groupgene_clean, file.path(outdir, "groupgene_clean.Rds"))
write.csv(data.frame(group = rep(names(groupgene_clean), lengths(groupgene_clean)),
                     gene  = unlist(groupgene_clean, use.names = FALSE)),
          file.path(outdir, "groupgene_clean.csv"), row.names = FALSE)

# ── Before / after gene-gene correlation heatmaps (correlation-distance clustering) ──
# split = TRUE splits rows/columns by group (gg) and clusters within each block;
# split = FALSE draws one global dendrogram. Both use correlation distance (1 - r).
# Genes with no more than min_pos correlations > r_cut (excluding self) are filtered out.
plot_cor_heatmap <- function(gg, cmat, file, title, split = FALSE, r_cut = 0, min_pos = 10) {
  gg  <- lapply(gg, function(x) intersect(x, rownames(cmat)))
  gg  <- gg[lengths(gg) > 0]
  ord <- unlist(gg, use.names = FALSE)
  gv  <- rep(names(gg), lengths(gg))
  ng  <- length(gg)
  cols <- setNames(
    if (ng <= 8) brewer.pal(max(3, ng), "Set2")[seq_len(ng)]
    else colorRampPalette(brewer.pal(8, "Set2"))(ng), names(gg))
  m <- cmat[ord, ord]
  m[is.na(m)] <- 0
  rownames(m) <- colnames(m) <- make.unique(ord)      # shared genes repeat in the "before" plot
  n_pos <- rowSums(m > r_cut) - (diag(m) > r_cut)      # correlations > r_cut, self excluded
  keep  <- n_pos > min_pos
  message(basename(file), ": filtered out ", sum(!keep), " / ", length(keep), " genes (<= ",
          min_pos, " correlations > ", r_cut, ")")
  m  <- m[keep, keep, drop = FALSE]
  gv <- gv[keep]
  clust <- if (split) {
    gsplit   <- factor(gv, levels = intersect(names(gg), unique(gv)))
    cor_dist <- function(x) as.dist(1 - m[rownames(x), rownames(x), drop = FALSE])
    list(row_split = gsplit, column_split = gsplit,
         clustering_distance_rows = cor_dist, clustering_distance_columns = cor_dist,
         clustering_method_rows = "average", clustering_method_columns = "average")
  } else {
    hc <- hclust(as.dist(1 - m), method = "average")
    list(cluster_rows = hc, cluster_columns = hc)
  }
  png(file, width = 1600, height = 1500, res = 150)
  ht <- draw(do.call(Heatmap, c(list(
    m, name = "Spearman r", column_title = title,
    col = colorRamp2(c(-0.3, 0, 0.3), c("steelblue", "white", "indianred")),
    show_row_names = FALSE, show_column_names = FALSE,
    top_annotation  = HeatmapAnnotation(group = gv, col = list(group = cols)),
    left_annotation = rowAnnotation(group = gv, col = list(group = cols))), clust)))
  dev.off()
  return(ht)
}
plot_cor_heatmap(groupgene, cor_avg, file.path(outdir, "groupgene_correlation_before.png"),
                 "Group-gene correlation (before cleaning; shared genes repeated)", split = FALSE)
ht2 <- plot_cor_heatmap(groupgene_clean, cor_avg, file.path(outdir, "groupgene_correlation_after.png"),
                 "Group-gene correlation (after cleaning)", split = FALSE, r_cut = 0.05, min_pos = 10)
plot_cor_heatmap(groupgene_clean, cor_avg, file.path(outdir, "groupgene_correlation_after_split.png"),
                 "Group-gene correlation (after cleaning)", split = TRUE)

tree <- column_dend(ht2)

K <- 4                                     # number of branches to cut the tree into
hc  <- as.hclust(tree)
grp <- cutree(hc, k = K)
write.csv(data.frame(gene = names(grp), cluster = unname(grp)),
          file.path(outdir, sprintf("groupgene_clusters_k%d.csv", K)), row.names = FALSE)
png(file.path(outdir, "groupgene_correlation_after_dendrogram.png"), width = 2000, height = 800, res = 150)
plot(hc, hang = -1, cex = 0.45, xlab = "", sub = "",
     main = sprintf("Group-gene correlation dendrogram (after cleaning), split into %d", K))
rect.hclust(hc, k = K, border = seq_len(K) + 1)
dev.off()
cat("Done. Outputs in", outdir, "\n")

#!/usr/bin/env Rscript
# 6.4.2.0.signature_pos_GSEA.R   (run-once, after 6.4.2.merged_module_aggregate.R)
# Standalone GSEA for the per-module pseudobulk DESeq2 (pos vs neg), split out of
# 6.4.2.merged_module_aggregate.R. Ranks ALL tested genes by the Wald stat (not just padj < 0.05
# genes) and keeps every pathway (pvalueCutoff = 1); apply the p.adjust cutoff downstream.
#
# Reads:  ~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos/DT_*/deseq2_res_pos_vs_neg.Rds
# Writes: DT_*/enrich_pos_vs_neg.Rds, DT_*/png/GSEA_pos_vs_neg_dotplot.pdf
# Then run 6.4.2.2.DESeq2_signature_top_pathways.R to redraw the top-pathway figure.

suppressPackageStartupMessages({
  library(tidyverse)
  library(clusterProfiler)
})
base_dir <- "~/VisHD"
source(file.path(base_dir, "functions.R"))        # pathwayenrich_dotplot()

# Same collections as 6.4.2.merged_module_aggregate.R (gene_sets_deseq)
list_to_term2gene <- function(lst) {
  data.frame(term = rep(names(lst), lengths(lst)),
             gene = unlist(lst, use.names = FALSE), stringsAsFactors = FALSE)
}
archetype_module <- readRDS(file.path(base_dir, "public_signature/clean_module.Rds"))
meta_programs <- readxl::read_excel(
  file.path(base_dir, "public_signature/meta_programs_2025-01-29.xlsx"),
  sheet = "Malignant", col_names = TRUE
) |>
  purrr::map(~ as.character(na.omit(.x)))
gene_sets_deseq <- list(Hallmark = readRDS(file.path(base_dir, "Hall.Rds")),
                        C6 = readRDS(file.path(base_dir, "C6.Rds")),
                        C5 = readRDS(file.path(base_dir, "C5.Rds")),
                        Archetype = list_to_term2gene(archetype_module),
                        MetaProgMalignant = list_to_term2gene(meta_programs))

sigpos_outdir <- path.expand(file.path(base_dir, "6.4.merged_module_analysis", "DESeq2_signature_pos"))
for (sig_dir in list.files(sigpos_outdir, pattern = "^DT_", full.names = TRUE)) {
  f <- file.path(sig_dir, "deseq2_res_pos_vs_neg.Rds")
  if (!file.exists(f)) next
  cat("\n", basename(sig_dir), "\n")
  rank_df <- readRDS(f) %>% filter(!is.na(stat)) %>% arrange(desc(stat))
  gene_list <- setNames(rank_df$stat, rank_df$gene)
  # warnings (e.g. fgsea ties / unbalanced stats) are logged, not treated as failure
  enrich_list <- lapply(names(gene_sets_deseq), function(nm)
    withCallingHandlers(
      tryCatch(clusterProfiler::GSEA(gene_list, TERM2GENE = gene_sets_deseq[[nm]],
                                     pvalueCutoff = 1, verbose = FALSE),
               error = function(e) { cat("  [", nm, "] ERROR:", conditionMessage(e), "\n"); NULL }),
      warning = function(w) {
        cat("  [", nm, "] warning:", conditionMessage(w), "\n"); invokeRestart("muffleWarning")
      }))
  names(enrich_list) <- names(gene_sets_deseq)
  saveRDS(enrich_list, file.path(sig_dir, "enrich_pos_vs_neg.Rds"))
  dir.create(file.path(sig_dir, "png"), showWarnings = FALSE)
  pathwayenrich_dotplot(enrich_list, file.path(sig_dir, "png", "GSEA_pos_vs_neg_dotplot.pdf"))
  cat("  genes ranked:", length(gene_list), "| pathways tested:",
      paste(names(enrich_list), vapply(enrich_list, function(r) if (is.null(r)) 0L else nrow(r@result), 1L),
            sep = "=", collapse = " "), "\n")
}
cat("Done.\n")

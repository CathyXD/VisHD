#!/usr/bin/env Rscript
# PN_paper/DT_vs_CB_DESeq2.R   (run-once)
# Collects the source tables behind two 5.3 figures into PN_paper/DT_vs_CB_DESeq2/ and
# replots both as PDF from those tables:
#   5.3.DESeq2_results/paired/png/2_volcano_DT_vs_CB.png  -> volcano_DT_vs_CB.pdf
#   5.3.DESeq2_results/paired/enrich_DT_vs_CB_dotplot.pdf -> GSEA_dotplot_DT_vs_CB.pdf
# Pseudobulk DESeq2, DT vs CB, paired by sample and subclone (5.3.1.integrate_DESeq2_deg.R).
#
#   Rscript ~/VisHD/PN_paper/DT_vs_CB_DESeq2.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(clusterProfiler)   # class definitions for the saved gseaResult objects
})
# (volcano style is defined below; 5.3.0.volcano_plot.R no longer used)

src_dir <- path.expand("~/VisHD/5.3.DESeq2_results/paired")
out_dir <- path.expand("~/VisHD/PN_paper/DT_vs_CB_DESeq2")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. collect source tables ------------------------------------------------
# Volcano: full DESeq2 result (one row per gene)
res <- readRDS(file.path(src_dir, "deseq2_res_DT_vs_CB.Rds"))
write.csv(res, file.path(out_dir, "volcano_DT_vs_CB_source.csv"), row.names = FALSE)

# Dotplot: full GSEA tables of every gene-set collection, and the subset the dotplot shows
# (same selection as pathwayenrich_dotplot() in functions.R: padj < 0.05, top 10 by padj per set)
top_n <- 10; padj_cut <- 0.05
enrich <- readRDS(file.path(src_dir, "enrich_DT_vs_CB.Rds"))
gsea_all <- bind_rows(lapply(names(enrich), function(nm) {
  r <- enrich[[nm]]
  if (is.null(r) || nrow(r@result) == 0) return(NULL)
  data.frame(geneset = nm, r@result, row.names = NULL, check.names = FALSE)
}))
write.csv(gsea_all, file.path(out_dir, "GSEA_DT_vs_CB_all_results.csv"), row.names = FALSE)

dot <- gsea_all %>%
  filter(!is.na(p.adjust), p.adjust < padj_cut) %>%
  group_by(geneset) %>% arrange(p.adjust, .by_group = TRUE) %>% slice_head(n = top_n) %>% ungroup() %>%
  select(geneset, ID, NES, setSize, p.adjust)
write.csv(dot, file.path(out_dir, "GSEA_dotplot_DT_vs_CB_source.csv"), row.names = FALSE)

# ---- 2. replot from the collected tables -------------------------------------
# Volcano on adjusted p: grey = padj >= 0.05; black = padj < 0.05; red / blue (boxed labels) =
# padj < 0.05 with log2FC > 1 / < -1. Genes with padj = NA (DESeq2 independent filtering) are not drawn.
lfc_cut <- 1
res <- read.csv(file.path(out_dir, "volcano_DT_vs_CB_source.csv")) %>%
  filter(!is.na(padj)) %>%
  mutate(y = -log10(padj),
         class = case_when(padj < 0.05 & log2FoldChange >  lfc_cut ~ "up",
                           padj < 0.05 & log2FoldChange < -lfc_cut ~ "down",
                           padj < 0.05                             ~ "sig",
                           TRUE                                    ~ "ns"))
cols <- c(ns = "grey80", sig = "black", up = "firebrick", down = "royalblue")
lab  <- filter(res, class %in% c("up", "down"))
p_vol <- ggplot(res, aes(log2FoldChange, y, colour = class)) +
  geom_point(data = filter(res, class == "ns"), size = 0.8, alpha = 0.7) +
  geom_point(data = filter(res, class != "ns"), size = 1.8) +
  geom_label_repel(data = lab, aes(label = gene), size = 2.6, label.size = 0.25,
                   label.padding = 0.15, box.padding = 0.3, segment.size = 0.2,
                   max.overlaps = Inf, show.legend = FALSE) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
  annotate("text", x = -Inf, y = Inf, label = "Pre LuPSMA DEGs",  hjust = -0.1, vjust = 1.5,
           colour = "royalblue", fontface = "bold", size = 4) +
  annotate("text", x =  Inf, y = Inf, label = "Post LuPSMA DEGs", hjust = 1.1,  vjust = 1.5,
           colour = "firebrick", fontface = "bold", size = 4) +
  scale_colour_manual(values = cols, guide = "none") +
  labs(x = "Log2 fold change", y = expression(-Log[10]~P[adj])) +
  theme_classic()
ggsave(file.path(out_dir, "volcano_DT_vs_CB.pdf"), p_vol, width = 7, height = 6)
message("Volcano: ", sum(res$class == "up"), " red / ", sum(res$class == "down"), " blue / ",
        sum(res$class == "sig"), " black; ", nrow(res), " genes with padj drawn")

# Dotplot in the pathwayenrich_dotplot() style (functions.R)
dot <- read.csv(file.path(out_dir, "GSEA_dotplot_DT_vs_CB_source.csv")) %>%
  filter(geneset != "MetaProgMalignant")   # not shown in the paper figure
# Pathway labels: drop the collection prefix, sentence case, keep acronyms / gene symbols upper case
keep_upper <- c("TNFA", "NFKB", "MAPK", "RNA", "II", "STK33")
pretty_term <- function(id) {
  x <- tolower(gsub("_", " ", sub("^(HALLMARK|GOBP|GOCC|GOMF)_", "", id)))
  for (w in keep_upper) x <- gsub(paste0("\\b", tolower(w), "\\b"), w, x)
  paste0(toupper(substr(x, 1, 1)), substring(x, 2))
}
set_order <- intersect(names(enrich), unique(dot$geneset))
dot <- dot %>%
  mutate(geneset = factor(geneset, levels = set_order),
         label   = stringr::str_wrap(pretty_term(ID), 36)) %>%
  arrange(geneset, NES) %>%
  mutate(y = factor(paste(geneset, label, sep = "||"), levels = paste(geneset, label, sep = "||")))
p <- ggplot(dot, aes(NES, y, size = setSize, colour = p.adjust)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_point() + scale_size(range = c(0.8, 3)) +
  scale_y_discrete(labels = function(x) sub("^.*\\|\\|", "", x)) +
  scale_colour_gradient(low = "firebrick", high = "steelblue", name = "adj p", n.breaks = 3, guide = guide_colourbar(barwidth = unit(2.5, "cm"), barheight = unit(0.25, "cm"))) +
  facet_grid(geneset ~ ., scales = "free_y", space = "free_y", drop = TRUE) +
  labs(x = "NES", y = NULL, title = "GSEA enrichment") +
  theme_bw(base_size = 6) +
  theme(strip.text.y = element_text(angle = 270, face = "bold"), legend.position = "bottom", legend.box = "vertical", legend.key.size = unit(0.3, "cm"), legend.margin = margin(0, 0, 0, 0),
        panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "GSEA_dotplot_DT_vs_CB copy.pdf"), p, width = 8 / 2,
       height = max(4, 0.3 * nrow(dot) + 1.5 * length(set_order)) / 2, limitsize = FALSE)
message("Done: ", out_dir)

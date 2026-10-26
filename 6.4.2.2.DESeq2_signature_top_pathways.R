#!/usr/bin/env Rscript
# 6.4.2.2.DESeq2_signature_top_pathways.R   (run-once, after 6.4.2.0.signature_pos_GSEA.R)
# Per module (DT-1..DT-5) pathway figures from the pseudobulk DESeq2 (pos vs neg) GSEA:
#   1. top 3 positive + top 3 negative NES, pooled over GO (C5), oncogenic (C6) and Hallmark,
#      significant (p.adjust < 0.05)
#   2. same selection from the malignant meta-programs (MetaProgMalignant)
#   3. all archetype modules (AR, Inflammation, NE1, NE2, Cycling, Glycolysis); * = p.adjust < 0.05
#
# Reads:  ~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos/DT_*/enrich_pos_vs_neg.Rds
# Writes: ~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos/
#           top_pathways_top3pos_top3neg_per_module.{png,csv}   (C5/C6/Hallmark)
#           top_metaprogram_top3pos_top3neg_per_module.{png,csv}
#           archetype_enrichment_per_module.{png,csv}

suppressPackageStartupMessages({library(tidyverse)})
sig_dir <- path.expand("~/VisHD/6.4.merged_module_analysis/DESeq2_signature_pos")
top_n <- 3
padj_cut <- 0.05

res_all <- bind_rows(lapply(list.files(sig_dir, pattern = "^DT_", full.names = TRUE), function(d) {
  f <- file.path(d, "enrich_pos_vs_neg.Rds")
  if (!file.exists(f)) return(NULL)
  el <- readRDS(f)
  bind_rows(lapply(names(el), function(gs) {
    r <- el[[gs]]
    if (is.null(r) || nrow(r@result) == 0) return(NULL)
    as.data.frame(r@result) %>% mutate(geneset = gs, signature = sub("^DT_", "DT-", basename(d)))
  }))
})) %>% filter(!is.na(NES))

pick_top <- function(res) {
  res <- res %>% filter(p.adjust < padj_cut)
  bind_rows(
    res %>% filter(NES > 0) %>% group_by(signature) %>% slice_max(NES, n = top_n, with_ties = FALSE),
    res %>% filter(NES < 0) %>% group_by(signature) %>% slice_min(NES, n = top_n, with_ties = FALSE)) %>%
    ungroup()
}

# Display labels: drop collection prefix, capitalise each word (special terms kept as written),
# append a small tag for the source collection, e.g. "Androgen Response (Hallmark)".
special <- c(AR = "AR", MYC = "MYC", EMT = "EMT", RNA = "RNA", TRNA = "tRNA", DNA = "DNA",
             TNFA = "TNF\u03b1", NFKB = "NF-\u03baB", STK33 = "STK33", NE1 = "NE1", NE2 = "NE2",
             G2 = "G2", V1 = "V1", ATP = "ATP", MP = "MP")
cap_word <- function(w) {
  if (!nzchar(w)) return(w)
  parts <- strsplit(w, "-", fixed = TRUE)[[1]]
  parts <- vapply(parts, function(x) {
    core <- sub("^\\(", "", x); open <- if (grepl("^\\(", x)) "(" else ""
    close <- if (grepl("\\)$", core)) ")" else ""; core <- sub("\\)$", "", core)
    up <- toupper(core)
    out <- if (!is.na(special[up])) special[[up]]
           else if (grepl("^MP[0-9]+$", up) || grepl("^[IVX]+$", up) || grepl("[0-9]", up)) up
           else paste0(toupper(substr(core, 1, 1)), tolower(substring(core, 2)))
    paste0(open, out, close)
  }, "")
  paste(parts, collapse = "-")
}
clean_label <- function(id, geneset) {
  tag <- if (geneset == "Hallmark") " (Hallmark)"
         else if (geneset == "C6") " (C6)"
         else if (geneset == "C5") paste0(" (", sub("^GO(BP|CC|MF)_.*$", "\\1", id), ")")
         else ""
  x <- sub("^(HALLMARK|GOBP|GOCC|GOMF)_", "", id)
  x <- gsub("_", " ", x)
  x <- sub("^LYSINE N METHYL", "LYSINE N-METHYL", x)   # keep the N-methyl hyphen
  x <- gsub(" - ", " \u2013 ", x, fixed = TRUE)
  words <- strsplit(x, " ", fixed = TRUE)[[1]]
  words <- vapply(words, cap_word, "")
  small <- tolower(words) %in% c("via", "of", "and", "in", "to", "the", "for", "by")
  words[small & seq_along(words) > 1] <- tolower(words[small & seq_along(words) > 1])
  paste0(paste(words, collapse = " "), tag)
}

plot_modules <- function(d, title, file, wrap = 32, per_panel = 10, height = 10, star = FALSE) {
  d <- d %>%
    mutate(ID_wrap = str_wrap(mapply(clean_label, ID, geneset), width = wrap),
           plot_id = paste(signature, geneset, ID_wrap, sep = "||")) %>%
    group_by(signature) %>% arrange(desc(NES), .by_group = TRUE) %>% ungroup() %>%
    mutate(plot_id = factor(plot_id, levels = rev(plot_id)),
           sig = p.adjust < padj_cut)
  rng <- max(abs(d$NES)) * 1.15
  p <- ggplot(d, aes(plot_id, NES, fill = geneset)) +
    geom_col() +
    geom_hline(yintercept = 0) +
    coord_flip() +
    facet_wrap(~ signature, scales = "free_y", nrow = 1) +
    scale_x_discrete(labels = function(x) sub("^.*\\|\\|", "", sub("^[^|]*\\|\\|", "", x))) +
    scale_y_continuous(limits = c(-rng, rng)) +
    labs(x = NULL, y = "NES", fill = "gene set", title = title) +
    theme_bw(base_size = 24) +
    theme(strip.text = element_text(face = "bold"))
  if (star)
    p <- p + geom_text(data = filter(d, sig), label = "*", size = 12,
                       aes(y = ifelse(NES > 0, NES + rng * 0.05, NES - rng * 0.05)))
  ggsave(file, p, width = n_distinct(d$signature) * per_panel, height = height, dpi = 150,
         limitsize = FALSE)
}

sub_title <- sprintf("(DESeq2 pos vs neg, GSEA p.adjust < %s)", padj_cut)

# 1. C5 / C6 / Hallmark
top1 <- pick_top(res_all %>% filter(geneset %in% c("C5", "C6", "Hallmark")))
write_csv(select(top1, signature, geneset, ID, NES, p.adjust, setSize),
          file.path(sig_dir, "top_pathways_top3pos_top3neg_per_module.csv"))
plot_modules(top1, sprintf("Top %d positive / %d negative pathways per module\n%s", top_n, top_n, sub_title),
             file.path(sig_dir, "top_pathways_top3pos_top3neg_per_module.png"))

# 2. meta-programs
top2 <- pick_top(res_all %>% filter(geneset == "MetaProgMalignant"))
write_csv(select(top2, signature, geneset, ID, NES, p.adjust, setSize),
          file.path(sig_dir, "top_metaprogram_top3pos_top3neg_per_module.csv"))
plot_modules(top2, sprintf("Top %d positive / %d negative meta-programs per module\n%s", top_n, top_n, sub_title),
             file.path(sig_dir, "top_metaprogram_top3pos_top3neg_per_module.png"))

# 3. archetype modules: all six, significance marked
arch <- res_all %>% filter(geneset == "Archetype")
write_csv(select(arch, signature, geneset, ID, NES, p.adjust, setSize),
          file.path(sig_dir, "archetype_enrichment_per_module.csv"))
plot_modules(arch, sprintf("Archetype module enrichment per module\n(DESeq2 pos vs neg, * = GSEA p.adjust < %s)", padj_cut),
             file.path(sig_dir, "archetype_enrichment_per_module.png"), height = 6, star = TRUE)
cat("Done.\n")

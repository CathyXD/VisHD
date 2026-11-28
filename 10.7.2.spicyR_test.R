#!/usr/bin/env Rscript
# 10.7.2.spicyR_test.R   (run-once, all 8 samples)
# spicyR test of cell-type co-localisation change CB (pre-) vs DT (post-treatment).
#
#   * pairing   = slide (LUT-245-XX) enters as a covariate (`slide`), each slide x condition
#                 image is its own unit. spicy(subject=) cannot be used: it requires every
#                 subject to sit in ONE condition, but each slide has both CB and DT.
#                 This mirrors the paired DESeq2 design (~sample + category).
#   * condition = category_bin (CB vs DT; levels c("CB","DT"), so positive effect = DT > CB)
#   * image     = slide x condition   (each slide contributes one CB and one DT "image")
#   * cell type = full `final_annotation` (all normal cell types + detailed tumour
#                 group labels from groupdeg), NOT pooled into Tumour/Normal
#   * radii     = 10, 20, 30, 50, 100 µm (spicy() takes r in µm; FOV pixels are
#                 already converted in 10.7.1; 0.29 µm/px)
#
# Outputs (~/VisHD/10.7.spicyR_test/):
#   tables/spicy_filtered_r<r>.csv         pairs passing the filters: excess_ref (CB), excess_comp (DT),
#                                          excess_difference (effect size), p_value, p_adj
#                                          + n_valid_slides, n_slides_data, n_concordant, FDR recomputed
#   tables/spicy_unfiltered_r<r>.csv       reference fit on all slides, no filters
#   tables/spicy_filtered_all_radii.csv    stacked over radii
#   tables/cells_per_image_celltype.csv    cell counts per slide x condition image
#   tables/spicy_significant.csv           pairs with p_adj < fdr_cut
#   tables/spicy_top_pairs.csv             top pairs per radius (by raw p) incl. effect size
#   tables/spaghetti_*_r<r>.csv            per-slide values behind each spaghetti plot
#   plots/signifPlot_r<r>.png              spicyR::signifPlot (only radii with FDR hits)
#   plots/spicyBoxPlot_r<r>_<from>__<to>.png   spicyR::spicyBoxPlot (significant pairs)
#   plots/passing_pairs/                   signifPlot (FDR) + spicyBoxPlot for ALL filter-passing pairs
#   plots/spaghetti_top_r<r>.png           per-patient CB->DT change for the top pairs
#   plots/spaghetti_signif_r<r>.png        same, significant pairs only
#   plots/effect_size_volcano_r<r>.png     effect size vs -log10 p
#
# With only ~8 pairs, power is limited: the spaghetti plots and effect sizes are
# the primary output; p-values are secondary. Raw-p top pairs are written
# regardless of FDR so near-misses can be inspected.
#
# Reference: https://www.bioconductor.org/packages/devel/bioc/vignettes/spicyR/inst/doc/spicyR.html
# NOTE: needs spicyR >= devel (spicy(..., r=, imageID=, cellType=) interface), i.e. R >= 4.6:
#       run in the dhi.io/r-base:4 image with spicyR installed in ~/R_Library/4.6
#       (see run_10.7.0.install.slurm). Run 10.7.1.export_cells_spicyR.R first.
#
#   Rscript 10.7.2.spicyR_test.R [detailed|collapsed|DT-1..DT-5|DT-1neg..DT-5neg]
#     detailed  (default) full normal annotation + detailed tumour group labels, all pairs
#     collapsed every "Tumour ..." label -> "Tumour"; tests normal cell type -> Tumour only
#     DT-1..DT-5 tumour cells split into "Tumour DT-k+" / "Tumour DT-k-" by signature positivity
#                (pos_DT-k from 10.7.1); tests normal cell type -> "Tumour DT-k+" only
#     DT-kneg    same, but the target is "Tumour DT-k-" (signature-negative tumour cells)
#   Outputs go to ~/VisHD/10.7.spicyR_test/<mode>/ (cells_table.rds stays in the parent).

.libPaths(c("~/R_Library/4.6", .libPaths()))   # spicyR + deps built for R 4.6

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(SummarizedExperiment)
  library(SpatialExperiment)
  library(S4Vectors)
  library(spicyR)
})

setwd("~/VisHD")

mode <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(mode)) mode <- "detailed"
sig <- if (grepl("^DT-[1-5](neg)?$", mode)) sub("neg$", "", mode) else NULL   # signature-positivity mode
sig_sign <- if (grepl("neg$", mode)) "-" else "+"   # which population is the target ("DT-kneg" tests normal -> Tumour DT-k-)
stopifnot(mode %in% c("detailed", "collapsed") || !is.null(sig))
cat("Mode:", mode, "\n")

radii_um  <- c(10, 20, 30, 50, 100)
fdr_cut   <- 0.05
min_cells <- 50       # drop cell types with fewer cells than this across the cohort
min_img_cells <- 20  # a slide counts for a pair only if both types have >= this many cells in BOTH its CB and DT image
min_slides    <- 1    # no slide-count cutoff; only the per-image min_img_cells filter applies (1-slide pairs: effect size only, p = NA)
exclude_slides <- c("LUT-245-10", "LUT-245-11", "LUT-245-17")   # left out of both analyses
n_top     <- 12       # top pairs (by raw p) drawn in the spaghetti panels per radius

base_dir <- "~/VisHD/10.7.spicyR_test"
out_dir  <- file.path(base_dir, mode)
tbl_dir  <- file.path(out_dir, "tables")
plt_dir  <- file.path(out_dir, "plots")
for (d in c(tbl_dir, plt_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

safe <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)

# ══════════════════════════════════════════════════════════════════════════════
# 1. Build one SpatialExperiment: image = slide x CB/DT, subject = slide
# ══════════════════════════════════════════════════════════════════════════════
# (exclude_slides are dropped right after loading the cell table)
# Cell table written by 10.7.1.export_cells_spicyR.R (R 4.5 image; this script runs on R >= 4.6).
cells <- readRDS(file.path(base_dir, "cells_table.rds"))
cells <- cells[!is.na(cells$cellType) & !is.na(cells$condition) &
                 !cells$cellType %in% c("Removed") & !cells$subject %in% exclude_slides, ]
cat("Excluded slides:", paste(exclude_slides, collapse = ", "), "| slides analysed:",
    paste(sort(unique(cells$subject)), collapse = ", "), "\n")

if (mode == "collapsed")   # pool all tumour group labels (incl. "Tumour Neg") into one "Tumour"
  cells$cellType <- ifelse(grepl("^Tumour", cells$cellType), "Tumour", cells$cellType)

# Drop rare cell types (spicy needs cells of both types per image to score a pair).
ct_n  <- table(cells$cellType)
keep  <- names(ct_n)[ct_n >= min_cells]
cat("Cell types kept:", length(keep), "of", length(ct_n),
    "(dropped: ", paste(setdiff(names(ct_n), keep), collapse = ", "), ")\n")
cells <- cells[cells$cellType %in% keep, ]

if (!is.null(sig)) {   # tumour cells -> "Tumour DT-k+" / "Tumour DT-k-" by signature positivity
  is_t <- grepl("^Tumour", cells$cellType)
  pos  <- cells[[paste0("pos_", sig)]] %in% TRUE
  cells$cellType[is_t] <- paste0("Tumour ", sig, ifelse(pos[is_t], "+", "-"))
}
target <- if (!is.null(sig)) paste0("Tumour ", sig, sig_sign) else "Tumour"

cells$imageID   <- paste(cells$subject, cells$condition, sep = "_")
cells$condition <- factor(cells$condition, levels = c("CB", "DT"))   # DT vs CB

design <- unique(cells[, c("subject", "condition")])
n_pair <- sum(table(design$subject) == 2)
cat("Subjects with both CB and DT:", n_pair, "of", length(unique(cells$subject)), "\n")
print(table(cells$imageID))

spe <- SpatialExperiment(
  assay         = matrix(0, nrow = 1, ncol = nrow(cells),
                         dimnames = list("dummy", NULL)),
  colData       = DataFrame(cells[, c("cellType", "condition", "subject", "imageID")], slide = factor(cells$subject)),
  spatialCoords = as.matrix(cells[, c("x", "y")])
)
colnames(spe) <- paste0("cell", seq_len(ncol(spe)))
rm(cells); gc()

# ══════════════════════════════════════════════════════════════════════════════
# 2. spicy() per radius, with per-slide cell-count + slide-support filters
# ══════════════════════════════════════════════════════════════════════════════
# A slide only counts for a pair (from, to) if BOTH cell types have >= min_img_cells
# cells in BOTH that slide's CB image and its DT image. A pair is only tested if
# >= min_slides slides qualify; the model is then refitted on the qualifying slides
# only (grouped by identical slide set so spicy() is run once per group), and the BH
# FDR is recomputed over the retained pairs.
img_n  <- table(spe$imageID, spe$cellType)
slides <- sort(unique(as.character(spe$subject)))
type_ok <- sapply(colnames(img_n), function(ct)
  vapply(slides, function(s) img_n[paste0(s, "_CB"), ct] >= min_img_cells &&
                             img_n[paste0(s, "_DT"), ct] >= min_img_cells, logical(1)))
rownames(type_ok) <- slides
cat("\nSlides passing >=", min_img_cells, "cells in BOTH CB and DT, per cell type:\n")
print(sort(colSums(type_ok)))
write.csv(as.data.frame.matrix(img_n), file.path(tbl_dir, "cells_per_image_celltype.csv"))

# Per-pair support from a fitted res: slides with a non-NA value in both conditions,
# and how many of those move in the same direction as the overall effect.
support <- function(res, pair, eff) {
  v  <- res$pairwiseAssoc[[pair]]
  sl <- sub("_(CB|DT)$", "", res$imageID)
  cb <- tapply(v[res$condition == "CB"], sl[res$condition == "CB"], mean)
  dt <- tapply(v[res$condition == "DT"], sl[res$condition == "DT"], mean)
  d  <- dt[names(cb)] - cb
  d  <- d[!is.na(d)]
  c(n_slides_data = length(d), n_concordant = sum(sign(d) == sign(eff)))
}

res_unf <- list()   # unfiltered fit on all slides (reference only)
filt    <- list()   # per radius: list(tab = filtered table, res = pair -> res_g)
for (rr in radii_um) {
  cat("\n=== r =", rr, "µm ===\n")
  res <- tryCatch(
    spicy(spe, condition = "condition", covariates = "slide", r = rr,
          imageID = "imageID", cellType = "cellType"),
    error = function(e) { message("spicy failed at r=", rr, ": ", conditionMessage(e)); NULL })
  if (is.null(res)) next
  res_unf[[as.character(rr)]] <- res
  tab <- res$cellResults; tab$pair <- rownames(tab); tab$r <- rr
  write.csv(tab, file.path(tbl_dir, paste0("spicy_unfiltered_r", rr, ".csv")), row.names = FALSE)
  # collapsed / DT-k modes: only normal cell type -> target tumour population (FDR over these pairs only)
  if (mode != "detailed") tab <- tab[tab$to == target & !grepl("^Tumour", tab$from), , drop = FALSE]

  # Qualifying slides per pair, then group pairs sharing the same slide set.
  vs  <- mapply(function(a, b) slides[type_ok[, a] & type_ok[, b]], tab$from, tab$to,
                SIMPLIFY = FALSE)
  nvs <- lengths(vs)
  key <- vapply(vs, paste, "", collapse = "|")
  keep_pair <- nvs >= min_slides
  cat("pairs:", nrow(tab), "| with >=", min_slides, "qualifying slides:", sum(keep_pair),
      "| distinct slide sets:", length(unique(key[keep_pair])), "\n")

  pieces <- list(); res_of <- list()
  for (k in unique(key[keep_pair])) {
    sel <- which(key == k)
    sl  <- vs[[sel[1]]]
    spe_g <- spe[, spe$subject %in% sl]
    spe_g$slide <- droplevels(factor(spe_g$slide))
    cov_g <- if (length(sl) > 1) "slide" else NULL   # single slide: no residual df, p will be NA
    fit <- tryCatch(
      spicy(spe_g, condition = "condition", covariates = cov_g, r = rr,
            imageID = "imageID", cellType = "cellType",
            from = unique(tab$from[sel]), to = unique(tab$to[sel])),
      error = function(e) NULL)
    if (is.null(fit))   # fall back to the full pair grid
      fit <- tryCatch(spicy(spe_g, condition = "condition", covariates = cov_g, r = rr,
                            imageID = "imageID", cellType = "cellType"),
                      error = function(e) { message("group fit failed: ", conditionMessage(e)); NULL })
    if (is.null(fit)) next
    ct <- fit$cellResults; ct$pair <- rownames(ct)
    ct <- ct[ct$pair %in% tab$pair[sel], , drop = FALSE]
    ct$valid_slides   <- paste(sub("LUT-245-", "", sl), collapse = ",")
    ct$n_valid_slides <- length(sl)
    sup <- t(vapply(seq_len(nrow(ct)), function(i) support(fit, ct$pair[i], ct$excess_difference[i]),
                    numeric(2)))
    ct$n_slides_data <- sup[, 1]; ct$n_concordant <- sup[, 2]
    pieces[[k]] <- ct
    for (pp in ct$pair) res_of[[pp]] <- fit
  }
  if (length(pieces) == 0) { message("no pairs retained at r=", rr); next }
  common <- Reduce(intersect, lapply(pieces, colnames))
  ftab <- do.call(rbind, lapply(pieces, function(x) x[, common, drop = FALSE]))
  ftab <- ftab[!is.na(ftab$n_slides_data) & ftab$n_slides_data >= min_slides, , drop = FALSE]
  ftab$p_adj <- p.adjust(ftab$p_value, method = "BH")   # FDR over the retained pairs only
  ftab$r <- rr
  rownames(ftab) <- ftab$pair
  cat("retained after slide-support filter:", nrow(ftab), "pairs; BH p_adj < ", fdr_cut, ": ",
      sum(ftab$p_adj < fdr_cut, na.rm = TRUE), "\n")
  write.csv(ftab, file.path(tbl_dir, paste0("spicy_filtered_r", rr, ".csv")), row.names = FALSE)
  filt[[as.character(rr)]] <- list(tab = ftab, res = res_of)
}
stopifnot(length(filt) > 0)

all_tab <- do.call(rbind, lapply(filt, function(f) f$tab))
rownames(all_tab) <- NULL
write.csv(all_tab, file.path(tbl_dir, "spicy_filtered_all_radii.csv"), row.names = FALSE)

sig_tab <- all_tab[!is.na(all_tab$p_adj) & all_tab$p_adj < fdr_cut, ]
sig_tab <- sig_tab[order(sig_tab$p_adj), ]
write.csv(sig_tab, file.path(tbl_dir, "spicy_significant.csv"), row.names = FALSE)
cat("\nSignificant pairs (filtered, p_adj <", fdr_cut, ") by radius:\n")
print(table(factor(sig_tab$r, levels = radii_um)))

top_tab <- all_tab %>% group_by(r) %>% slice_min(p_value, n = n_top, with_ties = FALSE) %>% ungroup()
write.csv(top_tab, file.path(tbl_dir, "spicy_top_pairs.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 3. Plots
# ══════════════════════════════════════════════════════════════════════════════
# Per-patient (slide) change CB -> DT for given pairs, annotated with effect size + p.
# `res_of` maps pair -> the fit (qualifying slides only) that produced its statistics.
spaghetti <- function(res_of, pairs, tab, file, title) {
  if (length(pairs) == 0) return(invisible(NULL))
  long <- do.call(rbind, lapply(pairs, function(pp) {
    res <- res_of[[pp]]
    data.frame(subject = sub("_(CB|DT)$", "", res$imageID), condition = res$condition,
               value = res$pairwiseAssoc[[pp]], pair = pp)
  }))
  long$condition <- factor(long$condition, levels = c("CB", "DT"))
  lab <- tab[match(pairs, tab$pair), ]
  lab$label <- sprintf("%s\nΔ=%.3f  p=%.2g  FDR=%.2g  slides=%d (%d concordant)",
                       gsub("__", " → ", lab$pair), lab$excess_difference, lab$p_value,
                       lab$p_adj, lab$n_slides_data, lab$n_concordant)
  long$label <- factor(lab$label[match(long$pair, lab$pair)], levels = lab$label)
  write.csv(long, file.path(tbl_dir, sub("\\.png$", ".csv", basename(file))), row.names = FALSE)

  # Subjects present in both conditions get a line; the others show as points only.
  both <- long %>% filter(!is.na(value)) %>% group_by(pair, subject) %>%
    filter(n_distinct(condition) == 2) %>% ungroup()
  mean_df <- long %>% group_by(label, condition) %>%
    summarise(value = mean(value, na.rm = TRUE), .groups = "drop")
  p <- ggplot(long, aes(condition, value)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    geom_line(data = both, aes(group = subject, colour = subject), alpha = 0.8) +
    geom_point(aes(colour = subject), size = 2) +
    geom_point(data = mean_df, shape = 95, size = 9, colour = "black") +
    facet_wrap(~ label, scales = "free_y") +
    labs(title = title, x = NULL,
         y = "spicyR pairwise association (per slide)",
         subtitle = paste0("Slides with >=", min_img_cells, " cells of both types in both CB and DT only. ",
                           "Each line = one slide; black bar = mean. Δ = DT − CB model effect."),
         colour = "Slide") +
    theme_bw(base_size = 9) +
    theme(strip.text = element_text(size = 7))
  nc <- min(4, length(pairs)); nr <- ceiling(length(pairs) / nc)
  ggsave(file, p, width = 3.4 * nc + 1.5, height = 3.4 * nr + 0.8, dpi = 150, limitsize = FALSE)
}

# subtitle with FDR, raw p and delta (DT - CB effect) for a pair
box_label <- function(tab, pp) {
  r <- tab[match(pp, tab$pair), ]
  labs(subtitle = sprintf("FDR = %.3g | raw p = %.3g | \u0394 = %+.3f",
                          r$p_adj, r$p_value, r$excess_difference))
}

for (rr in names(filt)) {
  res_of <- filt[[rr]]$res
  tab    <- filt[[rr]]$tab

  # Effect size vs significance
  tab$sig <- !is.na(tab$p_adj) & tab$p_adj < fdr_cut
  pv <- ggplot(tab, aes(excess_difference, -log10(p_value), colour = sig)) +
    geom_point(alpha = 0.6) +
    scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"),
                        name = paste0("FDR<", fdr_cut)) +
    labs(title = paste0("spicyR DT vs CB (filtered), r = ", rr, " µm"),
         x = "Effect size (excess_difference, DT − CB)", y = "-log10 p") +
    theme_bw()
  ggsave(file.path(plt_dir, paste0("effect_size_volcano_r", rr, ".png")),
         pv, width = 6, height = 5, dpi = 150)

  # Spaghetti: top pairs by raw p (always) and significant pairs (if any)
  top_pairs <- head(tab$pair[order(tab$p_value)], n_top)
  spaghetti(res_of, top_pairs, tab, file.path(plt_dir, paste0("spaghetti_top_r", rr, ".png")),
            paste0("Top ", n_top, " pairs by raw p, r = ", rr, " µm"))

  # All pairs passing the cell-count / slide-support filters (not only FDR-significant):
  # signifPlot on raw p + a spicyBoxPlot per pair, in plots/passing_pairs/.
  pass_dir <- file.path(plt_dir, "passing_pairs")
  dir.create(pass_dir, showWarnings = FALSE)
  tryCatch({
    rf <- res_unf[[rr]]
    cm <- intersect(colnames(rf$cellResults), colnames(tab))
    rf$cellResults <- tab[, cm, drop = FALSE]
    png(file.path(pass_dir, paste0("signifPlot_passing_r", rr, ".png")),
        width = 9, height = 8, units = "in", res = 150)
    print(signifPlot(rf, fdr = FALSE, breaks = c(-0.5, 0.5, 0.1)))
    dev.off()
  }, error = function(e) { while (!is.null(dev.list())) dev.off()
                           message("signifPlot(passing) failed r=", rr, ": ", conditionMessage(e)) })
  for (pp in tab$pair) {
    ft <- strsplit(pp, "__", fixed = TRUE)[[1]]
    tryCatch({
      bp <- spicyBoxPlot(res_of[[pp]], from = ft[1], to = ft[2]) + box_label(tab, pp)
      png(file.path(pass_dir, paste0("spicyBoxPlot_r", rr, "_", safe(ft[1]), "__", safe(ft[2]), ".png")),
          width = 5, height = 5, units = "in", res = 150)
      print(bp)
      dev.off()
    }, error = function(e) { while (!is.null(dev.list())) dev.off()
                             message("spicyBoxPlot(passing) failed ", pp, ": ", conditionMessage(e)) })
  }

  sig_pairs <- tab$pair[tab$sig]
  if (length(sig_pairs) == 0) { cat("r =", rr, ": no FDR-significant pairs\n"); next }

  spaghetti(res_of, head(sig_pairs[order(tab$p_adj[match(sig_pairs, tab$pair)])], 24), tab,
            file.path(plt_dir, paste0("spaghetti_signif_r", rr, ".png")),
            paste0("FDR-significant pairs, r = ", rr, " µm"))

  # signifPlot: full fit with cellResults swapped for the filtered table
  tryCatch({
    rf <- res_unf[[rr]]
    cm <- intersect(colnames(rf$cellResults), colnames(tab))
    rf$cellResults <- tab[, cm, drop = FALSE]
    png(file.path(plt_dir, paste0("signifPlot_r", rr, ".png")),
        width = 9, height = 8, units = "in", res = 150)
    print(signifPlot(rf, fdr = FALSE, breaks = c(-0.5, 0.5, 0.1)))
    dev.off()
  }, error = function(e) { while (!is.null(dev.list())) dev.off()
                           message("signifPlot failed r=", rr, ": ", conditionMessage(e)) })

  # spicyBoxPlot per significant pair (fit restricted to qualifying slides)
  for (pp in sig_pairs) {
    ft <- strsplit(pp, "__", fixed = TRUE)[[1]]
    tryCatch({
      bp <- spicyBoxPlot(res_of[[pp]], from = ft[1], to = ft[2]) + box_label(tab, pp)
      png(file.path(plt_dir, paste0("spicyBoxPlot_r", rr, "_", safe(ft[1]), "__", safe(ft[2]), ".png")),
          width = 5, height = 5, units = "in", res = 150)
      print(bp)
      dev.off()
    }, error = function(e) { while (!is.null(dev.list())) dev.off()
                             message("spicyBoxPlot failed ", pp, ": ", conditionMessage(e)) })
  }
}

saveRDS(lapply(filt, function(f) f$tab), file.path(out_dir, "spicy_filtered_tables.rds"))
cat("\n10.7.spicyR_test done ->", out_dir, "\n")

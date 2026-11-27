# thesis_plots/R/00_thesis_helpers.R
# -----------------------------------------------------------------------------
# Shared style + I/O helpers for the thesis Chapter 3 figures
# (rules from PN_paper/pseudobulk/Thesis_plots_guide.md):
#   * sizes in cm; fonts 5–7 pt; NO plot titles
#   * multi-word axis labels in Sentence case
#   * point layers rasterised (DimPlot / ImageDimPlot / FeaturePlot / scatter)
#   * CB -> Pre, DT -> Post in every label
#   * facet strips/panels on white; PDF page background transparent
#
# Input : none (sources 00_palettes.R and ~/VisHD/functions.R)
# Output: functions only
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrastr)
})

THESIS_ROOT <- path.expand("~/VisHD/thesis_plots")
source(file.path(THESIS_ROOT, "R", "00_palettes.R"))
source(path.expand("~/VisHD/functions.R"))   # dark_feature_plot, dark_dim_plot, ...

# Output dir for a chapter section, e.g. chapter_dir("2") -> ".../chapter 3/2"
chapter_dir <- function(section) {
  d <- file.path(THESIS_ROOT, "chapter 3", section)
  dir.create(file.path(d, "source_data"), recursive = TRUE, showWarnings = FALSE)
  d
}

# ── Relabelling ──────────────────────────────────────────────────────────────
# CB/DT -> Pre/Post in category labels ("DT" -> "Post", "DT_vs_CB" -> "Post_vs_Pre").
# Module names keep their DT-k / CB-k form ("DT-4", "Tumour DT-3/DT-4" unchanged).
prepost <- function(x) {
  f <- function(v) {
    v <- gsub("(?<![A-Za-z])CB(?![A-Za-z])(?!-[0-9])", "Pre",  v, perl = TRUE)
    gsub("(?<![A-Za-z])DT(?![A-Za-z])(?!-[0-9])", "Post", v, perl = TRUE)
  }
  if (is.factor(x)) factor(f(as.character(x)), levels = unique(f(levels(x)))) else f(x)
}

# Slide names shortened to "P" + number: "LUT-245-07" -> "P07", "LUT-245-11_CB" -> "P11-Pre"
# (also inside longer ids, e.g. "LUT-245-07_sc1" -> "P07_sc1"). Applied automatically to every
# ggplot (incl. patchwork panels) by save_thesis() and to every table by
# save_source(); ComplexHeatmap labels must call short_slide() explicitly.
#   guide: "LUT-245-07 -> P07, LUT-245-11_CB -> P11-Pre"
short_slide <- function(x) {
  f <- function(v) {
    v <- gsub("LUT-245-([0-9]+)_(CB[0-9]*|Pre)(?![A-Za-z0-9])", "P\\1-Pre",  v, perl = TRUE)
    v <- gsub("LUT-245-([0-9]+)_(DT|Post)(?![A-Za-z0-9])",      "P\\1-Post", v, perl = TRUE)
    gsub("LUT-245-", "P", v, fixed = TRUE)
  }
  if (is.factor(x)) factor(f(as.character(x)), levels = unique(f(levels(x)))) else f(x)
}
short_slide_df <- function(d) {
  if (!is.data.frame(d)) return(d)
  for (j in seq_along(d)) if (is.character(d[[j]]) || is.factor(d[[j]])) d[[j]] <- short_slide(d[[j]])
  d
}
short_slide_plot <- function(p) {
  if (!inherits(p, "ggplot")) return(p)
  if (inherits(p, "patchwork")) p$patches$plots <- lapply(p$patches$plots, short_slide_plot)
  p$data <- short_slide_df(p$data)
  for (l in p$layers) if (is.data.frame(l$data)) l$data <- short_slide_df(l$data)
  p
}

# Legacy 8.4 normal labels -> canonical (8.update_cell_identity.r)
relabel_celltype <- function(x) {
  map <- c("Pericyte" = "Endo/Pericyte", "B cells" = "B/T cells", "Neurons" = "Glial cells")
  x <- as.character(x)
  hit <- x %in% names(map)
  x[hit] <- map[x[hit]]
  x
}

# Sentence case for axis/legend titles: "Average Expression Level" -> "Average expression level".
# Gene symbols / acronyms (all caps, or containing digits) and Pre/Post/UMAP kept as is.
sentence_case <- function(s) {
  vapply(s, function(z) {
    if (is.na(z) || !nzchar(z)) return(z)
    w <- strsplit(z, " ", fixed = TRUE)[[1]]
    keep <- grepl("^[A-Z0-9/_.()-]{2,}$", w) | grepl("[0-9]", w) |
            w %in% c("Pre", "Post", "UMAP", "UCell")
    w[!keep] <- tolower(w[!keep])
    out <- paste(w, collapse = " ")
    paste0(toupper(substr(out, 1, 1)), substr(out, 2, nchar(out)))
  }, character(1), USE.NAMES = FALSE)
}

# ── Theme ────────────────────────────────────────────────────────────────────
theme_thesis <- function(base = 6) {
  theme_classic(base_size = base) %+replace%
    theme(
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      axis.title        = element_text(size = 6),
      axis.text         = element_text(size = 5, colour = "black"),
      legend.title      = element_text(size = 6),
      legend.text       = element_text(size = 5),
      legend.key.size   = unit(0.25, "cm"),
      strip.text        = element_text(size = 6, margin = margin(1, 1, 1, 1)),
      strip.background  = element_rect(fill = "white", colour = "black", linewidth = 0.3),
      panel.background  = element_rect(fill = "white", colour = NA),
      plot.background   = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.key        = element_rect(fill = "transparent", colour = NA),
      axis.line         = element_line(linewidth = 0.3),
      axis.ticks        = element_line(linewidth = 0.3)
    )
}

# Remove titles (Seurat adds them) and apply the thesis theme — works on a
# single ggplot or a patchwork (`&` applies to every panel).
thesis_style <- function(p, base = 6) {
  if (inherits(p, "patchwork")) p & theme_thesis(base) & labs(title = NULL)
  else p + theme_thesis(base) + labs(title = NULL)
}

# Rasterise point/polygon layers for small PDFs (single ggplot).
# For a patchwork, rasterise each panel before combining.
# dev = "ragg_png" avoids grey halos round near-white points on the transparent background.
rasterise_points <- function(p, dpi = 600, dev = "cairo") {
  ggrastr::rasterise(p, layers = c("Point", "Polygon", "Scattermore"), dpi = dpi, dev = dev)
}

# ── Saving ───────────────────────────────────────────────────────────────────
# Transparent-background PDF, size in cm. ComplexHeatmap objects also accepted.
save_thesis <- function(p, file, width, height) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  if (inherits(p, c("Heatmap", "HeatmapList"))) {
    grDevices::cairo_pdf(file, width = width / 2.54, height = height / 2.54, bg = "transparent")
    ComplexHeatmap::draw(p, background = "transparent", padding = unit(c(3, 2, 2, 2), "mm"))   # b, l, t, r: room for rotated column labels
    grDevices::dev.off()
  } else {
    p <- short_slide_plot(p)
    ggsave(file, p, width = width, height = height, units = "cm",
           device = grDevices::cairo_pdf, bg = "transparent", limitsize = FALSE)
  }
  message("saved: ", file)
  invisible(file)
}

# Source data next to the figure: chapter 3/<section>/source_data/<name>.csv
save_source <- function(df, section, name) {
  f <- file.path(chapter_dir(section), "source_data", paste0(name, ".csv"))
  utils::write.csv(short_slide_df(as.data.frame(df)), f, row.names = FALSE)
  message("source data: ", f)
  invisible(f)
}

# ── Volcano (guide rule) ─────────────────────────────────────────────────────
# Coloured only if padj < 0.05 and |log2FC| > 1 (negative = blue/Pre, positive = red/Post);
# repelled italic labels for the top `n_label` genes (smallest padj) on each side;
# the two sides are labelled ("Pre" left, "Post" right). `highlight` genes (optional)
# get a black outline and are always labelled. Points rasterised.
# res: data.frame with gene, log2FoldChange, pvalue, padj.
volcano_thesis <- function(res, n_label = 20, lfc = 1, padj_cut = 0.05, highlight = NULL,
                           xlab = "log2 fold change (Post / Pre)") {
  d <- as.data.frame(res)
  d <- d[!is.na(d$pvalue), ]
  d$y <- -log10(d$pvalue)
  sig <- !is.na(d$padj) & d$padj < padj_cut
  d$direction <- ifelse(sig & d$log2FoldChange >  lfc, "Up in Post",
                 ifelse(sig & d$log2FoldChange < -lfc, "Up in Pre", "NS"))
  top <- function(dir) { s <- d[d$direction == dir, ]; head(s[order(s$padj, s$pvalue), "gene"], n_label) }
  d$labelled    <- d$gene %in% c(top("Up in Post"), top("Up in Pre"), highlight)
  d$highlighted <- d$gene %in% highlight
  lab <- d[d$labelled, ]
  lab$lab_col <- ifelse(lab$direction == "NS", "grey30", pal_direction[lab$direction])
  xr <- max(abs(d$log2FoldChange)) * 1.05
  p <- ggplot(d, aes(log2FoldChange, y)) +
    geom_point(data = d[d$direction == "NS", ], colour = pal_direction[["NS"]], size = 0.3, stroke = 0, shape = 16) +
    geom_point(data = d[d$direction != "NS", ], aes(colour = direction), size = 0.6, stroke = 0, shape = 16) +
    geom_point(data = d[d$highlighted, ], aes(fill = direction), shape = 21, colour = "black",
               size = 1, stroke = 0.25) +
    geom_vline(xintercept = c(-lfc, lfc), linetype = "dashed", colour = "grey40", linewidth = 0.25) +
    ggrepel::geom_text_repel(data = lab, aes(label = gene), colour = lab$lab_col, size = 5 / .pt,
                             fontface = "italic", max.overlaps = Inf, box.padding = 0.15,
                             segment.size = 0.15, min.segment.length = 0, seed = 1) +
    annotate("text", x = -xr, y = Inf, label = "Pre",  hjust = 0, vjust = 1.2, size = 6 / .pt,
             colour = pal_direction[["Up in Pre"]], fontface = "bold") +
    annotate("text", x =  xr, y = Inf, label = "Post", hjust = 1, vjust = 1.2, size = 6 / .pt,
             colour = pal_direction[["Up in Post"]], fontface = "bold") +
    scale_colour_manual(values = pal_direction, guide = "none") +
    scale_fill_manual(values = pal_direction, guide = "none") +
    scale_x_continuous(limits = c(-xr, xr)) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = xlab, y = "-log10(p-value)")
  p <- thesis_style(p)
  list(plot = rasterise_points(p),
       data = d[, intersect(c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj",
                              "direction", "labelled", "highlighted"), names(d))])
}

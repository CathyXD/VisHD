# 5.3.0.volcano_plot.R
# Shared volcano style for every DESeq2 result of 5.3.1.integrate_DESeq2_deg.R, sourced by
# that script and by 5.3.1.redraw_volcano_paired.R.
#   Dark colours : padj < 0.05 & |log2FC| > 1.25 (red = higher in `pos`, blue = higher in `neg`)
#   Pale colours : padj < 0.05 with |log2FC| 0.5-1.25
#   Hollow grey  : p < 1e-5 & |log2FC| > 1.25 but padj = NA (DESeq2 independent filtering)
# Labels: top `n_label` genes per side by p-value (dark tier first, then pale tier); if a
# side still has fewer than `min_label`, the lowest-p genes of that side are added in grey.
# Needs dplyr, ggplot2, ggrepel.

plot_deseq_volcano <- function(res, out_png, title, pos, neg,
                               n_label = 12, min_label = 5,
                               lfc_cut = 1.25, lfc_weak = 0.5, padj_cut = 0.05,
                               width = 10, height = 6) {
  nice <- c(DT = "DT (post)", CB = "CB (pre)", A = "A (1 cycle)", B = "B (2 cycles)")
  pos_n <- if (pos %in% names(nice)) nice[[pos]] else pos
  neg_n <- if (neg %in% names(nice)) nice[[neg]] else neg
  c_pos <- paste0("Up in ", pos_n, ": padj < 0.05, log2FC > ", lfc_cut)
  c_neg <- paste0("Up in ", neg_n, ": padj < 0.05, log2FC < -", lfc_cut)
  w_pos <- paste0("Up in ", pos_n, ": padj < 0.05, smaller effect")
  w_neg <- paste0("Up in ", neg_n, ": padj < 0.05, smaller effect")
  c_na  <- "padj not computed (low mean count)"

  res <- res %>% dplyr::filter(!is.na(pvalue)) %>%
    dplyr::mutate(y = -log10(pvalue),
      class = dplyr::case_when(
        !is.na(padj) & padj < padj_cut & log2FoldChange >  lfc_cut  ~ c_pos,
        !is.na(padj) & padj < padj_cut & log2FoldChange < -lfc_cut  ~ c_neg,
        !is.na(padj) & padj < padj_cut & log2FoldChange >  lfc_weak ~ w_pos,
        !is.na(padj) & padj < padj_cut & log2FoldChange < -lfc_weak ~ w_neg,
        is.na(padj) & pvalue < 1e-5 & abs(log2FoldChange) > lfc_cut ~ c_na,
        TRUE ~ "Other"))

  cls <- setNames(c("firebrick", "royalblue", "#e8a39d", "#9fb9ee", "grey30", "grey80"),
                  c(c_pos, c_neg, w_pos, w_neg, c_na, "Other"))
  txt <- c("firebrick", "royalblue", "#b5544c", "#3f63b8")   # darker label text for pale tiers
  names(txt) <- c(c_pos, c_neg, w_pos, w_neg)

  pick_side <- function(strong, weak, is_pos) {
    s <- res %>% dplyr::filter(class == strong) %>% dplyr::arrange(pvalue) %>% dplyr::slice_head(n = n_label)
    w <- res %>% dplyr::filter(class == weak)   %>% dplyr::arrange(pvalue) %>%
      dplyr::slice_head(n = max(0, n_label - nrow(s)))
    out <- dplyr::bind_rows(s, w) %>% dplyr::mutate(label_col = unname(txt[class]))
    if (nrow(out) < min_label) {
      f <- res %>% dplyr::filter(!(gene %in% out$gene), if (is_pos) log2FoldChange > 0 else log2FoldChange < 0) %>%
        dplyr::arrange(pvalue) %>% dplyr::slice_head(n = min_label - nrow(out)) %>%
        dplyr::mutate(label_col = "grey40")
      out <- dplyr::bind_rows(out, f)
    }
    out
  }
  lab <- dplyr::bind_rows(pick_side(c_pos, w_pos, TRUE), pick_side(c_neg, w_neg, FALSE))

  n_up <- sum(res$class == c_pos); n_dn <- sum(res$class == c_neg)
  # The y-axis is the raw p-value but genes are called on adjusted p, so the horizontal cutoff
  # is drawn where padj = 0.05 falls on the p-value axis (largest p among genes with padj < 0.05).
  p_at_padj <- suppressWarnings(max(res$pvalue[!is.na(res$padj) & res$padj < padj_cut]))
  y_padj <- if (is.finite(p_at_padj)) -log10(p_at_padj) else NA_real_
  p <- ggplot2::ggplot(res, ggplot2::aes(log2FoldChange, y)) +
    ggplot2::geom_point(data = dplyr::filter(res, class == "Other"), colour = cls[["Other"]], size = 0.8, alpha = 0.7) +
    ggplot2::geom_point(data = dplyr::filter(res, class == c_na), ggplot2::aes(colour = class),
                        shape = 1, size = 1.8, stroke = 0.6) +
    ggplot2::geom_point(data = dplyr::filter(res, !class %in% c("Other", c_na)),
                        ggplot2::aes(colour = class), size = 1.8) +
    ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = gene, colour = I(label_col)), size = 3,
                             max.overlaps = Inf, box.padding = 0.35, segment.size = 0.2, show.legend = FALSE) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", colour = "grey40") +
    ggplot2::geom_vline(xintercept = c(-lfc_weak, lfc_weak), linetype = "dotted", colour = "grey60") +
    {if (!is.na(y_padj)) ggplot2::geom_hline(yintercept = y_padj, linetype = "dashed", colour = "grey40")} +
    {if (!is.na(y_padj)) ggplot2::annotate("text", x = Inf, y = y_padj, label = "padj = 0.05", hjust = 1.05, vjust = -0.5, size = 3, colour = "grey30")} +
    ggplot2::scale_colour_manual(values = cls, breaks = names(cls)[1:5], name = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1, override.aes = list(size = 2.5))) +
    ggplot2::labs(title = title,
         subtitle = sprintf("%d gene(s) up in %s and %d up in %s with padj < 0.05 and |log2FC| > %s (dark colours); labelled: top %d per side by p-value; positive log2FC = higher in %s",
                            n_up, pos_n, n_dn, neg_n, lfc_cut, n_label, pos_n),
         x = paste0("log2 fold change (", pos, " / ", neg, ")"), y = "-log10(p-value)",
         caption = paste0("Dashed lines: padj = 0.05 (shown on the p-value axis) and |log2FC| = ", lfc_cut,
                          ", the cutoffs for the dark colours. Dotted lines: |log2FC| = ", lfc_weak, ", the cutoff for the pale colours.")) +
    ggplot2::theme_classic() +
    ggplot2::theme(legend.position = "right", plot.subtitle = ggplot2::element_text(size = 7),
                   legend.text = ggplot2::element_text(size = 8),
                   plot.caption = ggplot2::element_text(size = 7, colour = "grey30"))
  ggplot2::ggsave(out_png, p, width = width, height = height, dpi = 200)
  message("Saved volcano: ", out_png, "  (", n_up, " up / ", n_dn, " down at |log2FC| > ", lfc_cut, ")")
  invisible(lab$gene)
}

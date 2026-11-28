#!/usr/bin/env Rscript
# 10.7.1.export_cells_spicyR.R   (run-once, all 8 samples; runs in the R 4.5 spatial image)
# Flatten the per-sample tumour_normal_anno_srt.qs2 objects into one plain cell table
# for 10.7.2.spicyR_test.R, which needs R >= 4.6 (spicyR devel) and so cannot load Seurat.
#
# Output: ~/VisHD/10.7.spicyR_test/cells_table.rds
#   data.frame: cellType (final_annotation), condition (CB/DT), subject (slide),
#               x, y (µm; FOV pixels * UM_PER_PX),
#               pos_DT-1 ... pos_DT-5 (logical; signature positivity, tumour cells)
#
#   Rscript 10.7.1.export_cells_spicyR.R

suppressPackageStartupMessages({
  library(Seurat)
  library(qs2)
})

setwd("~/VisHD")

UM_PER_PX <- 0.29     # approximate; same as 10.1.Statial.R / 10.5.1.SPIAT_colocalization.R
out_dir <- "~/VisHD/10.7.spicyR_test"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

paths   <- system("realpath ~/VisHD/LUT-245-*/", intern = TRUE)
samples <- basename(paths)

load_cells <- function(path, sample) {
  srt <- qs_read(file.path(path, "tumour_normal_anno_srt.qs2"))
  meta   <- srt@meta.data
  coords <- GetTissueCoordinates(srt, which = "centroids")
  idx    <- match(colnames(srt), coords$cell)
  stopifnot(!anyNA(idx))
  cat("  ", sample, ":", ncol(srt), "cells\n")
  out <- data.frame(
    cellType  = as.character(meta$final_annotation),
    condition = ifelse(meta$category == "DT", "DT",
                       ifelse(grepl("^CB", meta$category), "CB", NA)),
    subject   = sample,
    x         = coords$x[idx] * UM_PER_PX,
    y         = coords$y[idx] * UM_PER_PX,
    stringsAsFactors = FALSE
  )
  # per-signature positivity (binarised groupdeg UCell, from 9.1): pos_DT-1 ... pos_DT-5
  for (k in 1:5) {
    col <- paste0("DT-", k, "_gd_UCell_pos")
    stopifnot(col %in% colnames(meta))
    out[[paste0("pos_DT-", k)]] <- meta[[col]] == "pos"
  }
  out
}

cells <- do.call(rbind, Map(load_cells, paths, samples))
saveRDS(cells, file.path(out_dir, "cells_table.rds"))
cat("Wrote", nrow(cells), "cells ->", file.path(out_dir, "cells_table.rds"), "\n")
print(table(cells$subject, cells$condition, useNA = "ifany"))

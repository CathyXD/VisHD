# Redraw GSEA dot plots (split by gene set) from saved 5.3 enrich*.Rds lists
library(ggplot2); library(dplyr); library(clusterProfiler)
source("~/VisHD/functions.R")
files <- list.files("~/VisHD/5.3.DESeq2_results", pattern = "^enrich.*\\.Rds$",
                    recursive = TRUE, full.names = TRUE)
for (f in files) {
  el <- readRDS(f)
  out <- sub("\\.Rds$", "_dotplot.pdf", f)
  pathwayenrich_dotplot(el, out)
  cat(f, "->", if (file.exists(out)) "written" else "no significant sets", "\n")
}

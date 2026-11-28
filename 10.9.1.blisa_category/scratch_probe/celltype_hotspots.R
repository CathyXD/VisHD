suppressPackageStartupMessages({library(qs2); library(Matrix); library(blisa, lib.loc = "~/R_Library/4.5")})
base <- "~/VisHD/10.9.test_blisa/LUT-245-07"
out  <- list()
for (cg in c("CB1", "CB2", "DT")) {
  d   <- file.path(base, paste0("category_", cg))
  res <- qs_read(file.path(d, "blisa_res.qs2")); b <- qs_read(file.path(d, "binned.qs2"))
  pw  <- blisaPathway(res)$LR_results
  lr  <- res$LR_results
  nb  <- nrow(res$bins)
  stopifnot(all(sapply(b$counts_by_group, ncol) == nb))
  genes <- function(s) { g <- unlist(strsplit(s, "[,|_ ]+")); g[g %in% rownames(b$counts_matrix)] }
  has <- function(ct, g, bins) {   # every subunit detected in that cell type's counts in the bin
    if (!length(g)) return(rep(FALSE, length(bins)))
    m <- b$counts_by_group[[ct]][g, bins, drop = FALSE]
    colSums(m > 0) == length(g)
  }
  for (j in seq_len(nrow(pw))) {
    p   <- rownames(pw)[j]
    hot <- unique(unlist(pw$sig_index[[j]]))
    if (!length(hot)) next
    ilr <- which(lr$pathway_name == p & lr$sig_numbers > 0)
    for (ct in names(b$counts_by_group)) {
      snd <- rcv <- rep(FALSE, nb)
      for (i in ilr) {
        bi <- lr$sig_index[[i]]
        lg <- genes(ifelse(nzchar(lr$ligand.symbol[i]), lr$ligand.symbol[i], lr$ligand[i]))
        rg <- genes(ifelse(nzchar(lr$receptor.symbol[i]), lr$receptor.symbol[i], lr$receptor[i]))
        snd[bi] <- snd[bi] | has(ct, lg, bi)
        rcv[bi] <- rcv[bi] | has(ct, rg, bi)
      }
      out[[length(out) + 1]] <- data.frame(category = cg, pathway = p, n_bins = nb,
        n_hotspots = length(hot), n_LR = length(ilr), cell_type = ct,
        n_sender = sum(snd[hot]), n_receiver = sum(rcv[hot]))
    }
  }
  cat(cg, "done\n")
}
tab <- do.call(rbind, out)
write.csv(tab, file.path(base, "pathway_celltype_hotspots.csv"), row.names = FALSE)

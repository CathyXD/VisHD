suppressPackageStartupMessages({library(qs2); library(blisa, lib.loc = "~/R_Library/4.5")})
d <- "~/VisHD/10.9.test_blisa/LUT-245-07/category_CB1"
res <- qs_read(file.path(d, "blisa_res.qs2")); b <- qs_read(file.path(d, "binned.qs2"))
cat("== res\n"); str(res, max.level = 2, list.len = 30)
cat("== res$LR_results cols\n"); print(colnames(res$LR_results)); str(res$LR_results[1, ], max.level = 2)
cat("== binned\n"); str(b, max.level = 2, list.len = 30)
pw <- blisaPathway(res); cat("== pw\n"); str(pw, max.level = 2, list.len = 30); str(pw$LR_results[1, ], max.level = 2)

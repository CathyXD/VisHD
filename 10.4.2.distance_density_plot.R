#!/usr/bin/env Rscript
# 10.4.2.distance_density_plot.R   (run-once, after 10.4.1.aggregate_tumour_border.R)
# Signed distance of every cell to the nearest Peripheral tumour cell, computed
# independently for each slide x CB/DT. Sign: positive = towards the tumour
# interior, negative = outside the tumour (sign taken from the pre-merge
# 10.3 Structure: Inside / Internal.margin* / Infiltrated.CoI = +;
# Outside / External.margin* / Stromal.CoI = -). Peripheral tumour cells
# (Border + External.margin; the reference set itself) sit at distance 0.
#
# Reads:  ~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv
#         ~/VisHD/10.3.tumour_border/per_sample_tables/<slide>_cell_position.csv (raw Structure)
# Writes: ~/VisHD/10.4.tumour_border_aggregate/distance_density_plot/
#           signed_distance_per_cell.csv
#           {tumour_signature,normal_celltype}_distance_density_merged.png  (rows = cell identity, cols = slide, CB+DT pooled)
#           {tumour_signature,normal_celltype}_distance_density_split.png   (rows = cell identity, cols = slide, fill = CB/DT)
#         Distances are always computed per slide x CB/DT; "merged" only pools the values for plotting.
#         merged: fill = DT-k+ signature (tumour) or cell type (normal)
#
#   Rscript 10.4.2.distance_density_plot.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(FNN)
})

out_dir <- "~/VisHD/10.4.tumour_border_aggregate/distance_density_plot"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

all_pos <- read.csv("~/VisHD/10.4.tumour_border_aggregate/combined_tables/all_samples_cell_position.csv",
                    stringsAsFactors = FALSE)

raw <- do.call(rbind, lapply(unique(all_pos$slide), function(s) {
  f <- file.path("~/VisHD/10.3.tumour_border/per_sample_tables", paste0(s, "_cell_position.csv"))
  read.csv(f, stringsAsFactors = FALSE)[, c("slide", "cell", "Structure")]
}))
names(raw)[3] <- "Structure_raw"
all_pos <- left_join(all_pos, raw, by = c("slide", "cell")) %>%
  filter(!is.na(Structure), !is.na(category_bin))

inward <- c("Inside", "Internal.margin", "Internal.margin.CoI", "Infiltrated.CoI")
outward <- c("Outside", "External.margin", "External.margin.CoI", "Stromal.CoI")
all_pos$sign <- ifelse(all_pos$Structure_raw %in% inward, 1,
                ifelse(all_pos$Structure_raw %in% outward, -1, 0))

# nearest Peripheral tumour cell, within the same slide x CB/DT
all_pos$dist <- NA_real_
for (g in split(seq_len(nrow(all_pos)), list(all_pos$slide, all_pos$category_bin), drop = TRUE)) {
  d   <- all_pos[g, ]
  ref <- d$Structure == "Peripheral"
  if (sum(ref) == 0) next
  all_pos$dist[g] <- drop(get.knnx(as.matrix(d[ref, c("x", "y")]), as.matrix(d[, c("x", "y")]), k = 1)$nn.dist)
}
all_pos$signed_dist <- all_pos$dist * all_pos$sign
all_pos <- filter(all_pos, !is.na(signed_dist))
write.csv(all_pos[, c("slide", "category_bin", "cell", "cell_type", "final_annotation_detailed",
                      "Structure", "Structure_raw", "signed_dist")],
          file.path(out_dir, "signed_distance_per_cell.csv"), row.names = FALSE)

dens_plot <- function(d, fill_var, title, split) {
  col_var <- if (split) "category_bin" else fill_var
  ggplot(d, aes(signed_dist, fill = .data[[col_var]], colour = .data[[col_var]])) +
    geom_density(alpha = 0.3, linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    # symmetric-log axis: linear near 0, compressed in both tails so the long outside (-) tail stays readable
    scale_x_continuous(transform = scales::pseudo_log_trans(sigma = 100),
                       breaks = c(-1e4, -3e3, -1e3, -300, -100, 0, 100, 300, 1e3, 3e3, 1e4)) +
    facet_grid(.data[[fill_var]] ~ slide, scales = "free_y") +
    labs(x = "signed distance to nearest Peripheral tumour cell (pixels, symlog axis; + inside tumour, - outside)",
         y = "density", title = title, fill = NULL, colour = NULL) +
    theme_bw(base_size = 11) +
    theme(strip.text.y = element_text(angle = 0))
}

# ── Tumour: one density per DT-k+ signature (a cell positive for several counts in each) ──
tum <- filter(all_pos, grepl("^Tumour", final_annotation_detailed))
sigs <- sort(unique(unlist(regmatches(tum$final_annotation_detailed,
                                      gregexpr("DT-[0-9]+", tum$final_annotation_detailed)))))
tum_long <- do.call(rbind, lapply(sigs, function(s)
  tum[grepl(paste0("\\b", s, "\\b"), tum$final_annotation_detailed), ] %>%
    mutate(signature = paste0(s, "+"))))
save_both <- function(d, fill_var, title, prefix) {
  for (split in c(FALSE, TRUE))
    ggsave(file.path(out_dir, paste0(prefix, "_distance_density_", if (split) "split" else "merged", ".png")),
           dens_plot(d, fill_var, title, split),
           width = 2.4 * length(unique(d$slide)) + 3,
           height = 1.4 * length(unique(d[[fill_var]])) + 1.5, dpi = 200, limitsize = FALSE)
}
save_both(tum_long, "signature", "Tumour signature-positive cells: distance to tumour periphery", "tumour_signature")

# ── Normal: one density per cell type ──
nor <- filter(all_pos, cell_type != "Tumour", !is.na(cell_type))
save_both(nor, "cell_type", "Normal cell types: distance to tumour periphery", "normal_celltype")

cat("\n==================== 10.4.1.distance_density_plot done ====================\n")

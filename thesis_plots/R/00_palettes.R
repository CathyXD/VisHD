# thesis_plots/R/00_palettes.R
# -----------------------------------------------------------------------------
# SINGLE SOURCE OF TRUTH for every colour used in the thesis Chapter 3 figures.
# Every thesis_plots/scripts/*.R sources this file (via 00_thesis_helpers.R);
# never define an ad-hoc palette inside a plotting script — add it here instead
# so the same item gets the same colour in every figure
# (e.g. LUT-245-07 is always red).
#
# Input : none
# Output: R objects only (named character vectors / functions), no files.
#
# Palettes are keyed by the DISPLAY label (after prepost()/relabel_celltype()
# in 00_thesis_helpers.R), e.g. "Pre"/"Post", not "CB"/"DT".
# -----------------------------------------------------------------------------

# ── Slides / patients (8 samples) ────────────────────────────────────────────
SLIDES <- c("LUT-245-07", "LUT-245-09", "LUT-245-10", "LUT-245-11",
            "LUT-245-15", "LUT-245-16", "LUT-245-17", "LUT-245-20")
pal_slide <- c(
  "LUT-245-07" = "#E41A1C",  # red
  "LUT-245-09" = "#377EB8",  # blue
  "LUT-245-10" = "#4DAF4A",  # green
  "LUT-245-11" = "#984EA3",  # purple
  "LUT-245-15" = "#FF7F00",  # orange
  "LUT-245-16" = "#A65628",  # brown
  "LUT-245-17" = "#F781BF",  # pink
  "LUT-245-20" = "#666666"   # grey
)
# Plots show the short slide label ("P07" ... "P20", see short_slide()); same colours.
pal_slide <- c(pal_slide, setNames(pal_slide, sub("LUT-245-", "P", names(pal_slide), fixed = TRUE)))

# ── Treatment category: CB = pre-treatment, DT = post-treatment ─────────────
pal_category <- c(Pre  = "#4682B4",   # steelblue
                  Post = "#B22222")   # firebrick

# ── Cohort (A = 1 cycle: 07/09/10; B = 2 cycles: 11/15/16/17/20) ────────────
COHORT <- c("LUT-245-07" = "A", "LUT-245-09" = "A", "LUT-245-10" = "A",
            "LUT-245-11" = "B", "LUT-245-15" = "B", "LUT-245-16" = "B",
            "LUT-245-17" = "B", "LUT-245-20" = "B")
pal_cohort <- c(A = "#1B9E77", B = "#7570B3")

# ── Compartment ──────────────────────────────────────────────────────────────
pal_compartment <- c(Tumour = "#B2182B", Normal = "#2166AC")

# ── Subclone (per-sample labels, NOT aligned across slides) ─────────────────
# Tumour reds (subclone 1 = pal_celltype["Tumour"]) so they never clash with
# normal cell types (gold clashed with CAF). Use the same colours for "Tumour 1/2".
pal_subclone <- c("1" = "#B2182B", "2" = "#67001F", "3" = "#F4A582",
                  "4" = "#8E44AD", Normal = "#D9D9D9")
pal_tumour_subclone <- setNames(pal_subclone[c("1", "2", "3", "4")],
                                paste("Tumour", 1:4))

# ── Normal cell types (canonical labels; see relabel_celltype) ──────────────
pal_celltype <- c(
  "Smooth muscle" = "#8DD3C7",
  "CAF"           = "#E6AB02",
  "Endo/Pericyte" = "#BC80BD",
  "SVEC"          = "#80B1D3",
  "B/T cells"     = "#FB8072",
  "Macrophages"   = "#B3DE69",
  "Epithelial"    = "#FDB462",
  "Glial cells"   = "#CCEBC5",
  "Plasma"        = "#BEBADA",
  "Tumour"        = "#B2182B"
)

# ── Post-treatment tumour modules (groupdeg DT-1..DT-5; names kept as DT-k) ──
pal_module <- c("DT-1" = "#1F78B4", "DT-2" = "#D95F02", "DT-3" = "#7570B3",
                "DT-4" = "#E7298A", "DT-5" = "#66A61E")
pal_module_state <- c(Neg = "#D9D9D9", Transition = "#A6A6A6", Normal = "#F0F0F0")
# Multi-module combinations (e.g. "DT-3/DT-4/DT-5"): purple ramp, stable
# alphabetical order so the same combo always gets the same colour.
pal_module_combo <- function(combos) {
  combos <- sort(unique(as.character(combos)))
  if (!length(combos)) return(character(0))
  setNames(grDevices::colorRampPalette(
    c("#54278F", "#984EA3", "#C51B7D", "#DE77AE", "#F1B6DA"))(max(length(combos), 2))[seq_along(combos)],
    combos)
}
# Full identity palette for any vector of module labels (single, combo, Neg, ...).
# "Tumour DT-2" style labels are matched on the part after "Tumour ".
pal_module_all <- function(labels) {
  labels <- unique(as.character(labels))
  core   <- sub("^Tumour ", "", labels)
  base   <- c(pal_module, pal_module_state)
  combos <- setdiff(core, names(base))
  full   <- c(base, pal_module_combo(combos))
  setNames(unname(full[core]), labels)
}

# ── Archetypes (public_signature/clean_module.Rds) ──────────────────────────
pal_archetype <- c(AR = "#E41A1C", Inflammation = "#FF7F00", NE1 = "#4DAF4A",
                   NE2 = "#006D2C", Cycling = "#377EB8", Glycolysis = "#984EA3")

# ── Tumour-border structures (10.4) ─────────────────────────────────────────
pal_structure <- c("Inside"          = "#F4A6C6",
                   "Infiltrated.CoI" = "#7B3294",
                   "Peripheral"      = "#A6DBA0",
                   "Peripheral.CoI"  = "#1B7837",
                   "Stromal.CoI"     = "#F28E2B",
                   "Outside"         = "#E6D200",
                   "Border"          = "#000000")

# ── DE direction (volcano etc.) ─────────────────────────────────────────────
pal_direction <- c("Up in Post" = "#B22222", "Up in Pre" = "#4682B4",
                   "Up" = "#B22222", "Down" = "#4682B4", "NS" = "#BDBDBD")

# ── Continuous scales ───────────────────────────────────────────────────────
pal_diverging  <- c(low = "#4682B4", mid = "#FFFFFF", high = "#CD5C5C")  # z-score / log2FC
pal_expression <- c(low = "#EDEDED", high = "#08306B")                  # feature plots
pal_dark       <- c(low = "#0058B0", high = "#FFFCB9", bg = "#000000")  # dark spatial (functions.R)

# ── Gene-set collections (pathway barplots / dotplots) ──────────────────────
pal_geneset <- c(C5 = "#F8766D", C6 = "#00BA38", Hallmark = "#619CFF")

# ── Normal epithelial sub-programs (Section 3 heatmap; RColorBrewer Set2) ───
pal_epithelial <- c(Club = "#66C2A5", Hillock = "#FC8D62", Basal = "#8DA0CB", Luminal = "#E78AC3")

# ── AR / FOLH1 expression status (supplementary 6.4) ────────────────────────
pal_gene_status <- c(Negative = "#D9D9D9", Positive = "#CD5C5C")

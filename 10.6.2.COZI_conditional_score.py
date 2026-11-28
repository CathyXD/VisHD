#!/usr/bin/env python
"""10.6.2.COZI_conditional_score.py   (per-sample 1-8, then `aggregate` run-once)

COZI (Schiller et al. 2026, https://github.com/SchapiroLabor/COZIpy) neighbour-preference
analysis on the per-sample tumour+normal Visium HD objects. For every ordered pair of cell
types (index A -> neighbour B) COZI returns
  zscore     (run with normalize_zscore: divided by sqrt(cells in stratum)) observed vs. label-permuted expected A->B neighbour count, conditionally
             normalised by the number of A cells with >=1 B neighbour
  cond_ratio fraction of A cells that have >=1 B neighbour   ("conditional score")

Neighbourhood: kNN graph with k = 15, i.e. the BANKSY `k_geom` used in 9.1 (RunBanksy, k_geom=15),
on the cell centroids.

Two cell-identity sets (ANNOTATIONS):
  final_annotation  `final_annotation` as written by 9.1 (normal subtypes + "Tumour DT-x/DT-y" combos)
  layer_identity    normal cells -> general layer (Stromal/Myeloid/Lymphoid/Epithelial/Neural, same map
                    as 8.5.1.additional_analysis.R); tumour cells -> full tumour identity, unsimplified
                    ("Tumour DT-1", "Tumour DT-1/DT-3", ... exactly as in final_annotation)

Three ways to facet (FACETS). Within each stratum the kNN graph is rebuilt on that stratum's
cells only and COZI is run there:
  whole      every cell of the sample
  structure  SPIAT tumour-border `Structure` from 10.3, merged via PERIPHERAL_MAP (Inside, Peripheral, ...)
  banksy     BANKSY spatial cluster (`banksy_clusters`, exported by 10.6.1.export_banksy_clusters.R)

Inputs (per sample):
  10.3.tumour_border/per_sample_tables/<slide>_cell_position.csv   (x, y, final_annotation, Structure)
  10.6.COZI_conditional_score/banksy_meta/<slide>_banksy.csv       (cell, banksy_clusters)

Outputs under ~/VisHD/10.6.COZI_conditional_score/:
  per_sample_tables/<slide>_<annotation>_<facet>.csv   long COZI table, one row per stratum x A x B
  per_sample_plots/<slide>_<annotation>_<facet>.png    dot-heatmaps (colour = z, size = cond_ratio)
  aggregate/<annotation>_<facet>_mean.csv + .png       mean over samples (whole + structure only;
                                                       BANKSY cluster ids are not comparable across slides)

  python 10.6.2.COZI_conditional_score.py <sample-index 1-8>
  python 10.6.2.COZI_conditional_score.py aggregate

Env: /scratch/pawsey1172/sweng/conda/envs/cozi  (python 3.11, numpy, pandas, scipy, matplotlib, cozipy)
"""
import contextlib
import io
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from cozipy import run_cozi

# ── parameters ────────────────────────────────────────────────────────────────
K_NEIGHBOURS = 15       # BANKSY k_geom
N_PERM = 200
SEED = 0
MIN_STRATUM = 300       # skip strata with fewer cells
MIN_CELL_COUNT = 30     # COZI drops cell types with fewer cells in the stratum
Z_CLIP = 0.5            # colour scale limit for normalised z (~99th pct; display only)

STRUCT_LVLS = ["Inside", "Infiltrated.CoI", "Peripheral", "Peripheral.CoI", "Stromal.CoI", "Outside"]
# Internal.margin -> Inside, Border + External.margin -> Peripheral (tumour);
# Internal.margin.CoI -> Infiltrated.CoI, External.margin.CoI -> Peripheral.CoI (normal)
PERIPHERAL_MAP = {"Internal.margin": "Inside", "Border": "Peripheral", "External.margin": "Peripheral",
                  "Internal.margin.CoI": "Infiltrated.CoI", "External.margin.CoI": "Peripheral.CoI"}

# 8.5.1.additional_analysis.R general_layer_map
GENERAL_LAYER = {
    "B/T cells": "Lymphoid", "Plasma": "Lymphoid", "Macrophages": "Myeloid",
    "Epithelial": "Epithelial", "SVEC": "Epithelial", "Smooth muscle": "Stromal",
    "CAF": "Stromal", "Endo/Pericyte": "Stromal", "Glial cells": "Neural",
}
ANNOTATIONS = ["final_annotation", "layer_identity"]
FACETS = ["whole", "structure", "banksy"]

ROOT = Path(os.environ.get("MYSCRATCH", str(Path.home()))) / "VisHD"
OUT = ROOT / "10.6.COZI_conditional_score"
TBL, PLT, AGG = OUT / "per_sample_tables", OUT / "per_sample_plots", OUT / "aggregate"
BORDER_DIR = ROOT / "10.3.tumour_border" / "per_sample_tables"
BANKSY_DIR = OUT / "banksy_meta"


def sample_names():
    return sorted(p.name for p in ROOT.glob("LUT-245-*") if p.is_dir())


# ── labels ────────────────────────────────────────────────────────────────────
def add_layer_identity(df):
    fa = df["final_annotation"].astype(str)
    is_tum = fa.str.startswith("Tumour")
    unmapped = set(fa[~is_tum]) - set(GENERAL_LAYER)
    if unmapped:
        print(f"  WARNING: no general layer for {sorted(unmapped)}; kept as-is", flush=True)
    out = fa.map(lambda l: GENERAL_LAYER.get(l, l))
    df["layer_identity"] = out
    return df


def load_sample(slide):
    df = pd.read_csv(BORDER_DIR / f"{slide}_cell_position.csv", dtype={"cell": str})
    df["Structure"] = df["Structure"].replace(PERIPHERAL_MAP)
    bk = pd.read_csv(BANKSY_DIR / f"{slide}_banksy.csv", dtype={"cell": str, "banksy_clusters": str})
    df = df.merge(bk, on="cell", how="left")
    df = df.dropna(subset=["x", "y", "final_annotation"]).reset_index(drop=True)
    return add_layer_identity(df)


# ── COZI per stratum ──────────────────────────────────────────────────────────
def cozi(df_sub, annotation):
    with contextlib.redirect_stdout(io.StringIO()):  # cozipy prints every dropped type
        return run_cozi(df_sub[["x", "y"]].to_numpy(float), df_sub[annotation].to_numpy(),
                        nbh_def="knn", n_neighbors=K_NEIGHBOURS, n_permutations=N_PERM,
                        random_state=SEED, min_cell_count=MIN_CELL_COUNT,
                        normalize_zscore=True)


def strata(df, facet):
    if facet == "whole":
        return [("whole", df)]
    col = "Structure" if facet == "structure" else "banksy_clusters"
    levels = df[col].dropna().unique()
    if facet == "structure":
        levels = [l for l in STRUCT_LVLS if l in levels]
    else:
        levels = sorted(levels, key=lambda v: (not str(v).isdigit(), int(v) if str(v).isdigit() else str(v)))
    return [(str(l), df[df[col] == l]) for l in levels]


def run_sample(idx):
    samples = sample_names()
    slide = samples[idx - 1]
    print("Working at", slide, flush=True)
    for d in (TBL, PLT):
        d.mkdir(parents=True, exist_ok=True)
    df = load_sample(slide)
    print(f"  {len(df)} cells", flush=True)

    for annotation in ANNOTATIONS:
        for facet in FACETS:
            rows = []
            for name, sub in strata(df, facet):
                if len(sub) < MIN_STRATUM:
                    print(f"  [{annotation}/{facet}] skip {name}: {len(sub)} cells", flush=True)
                    continue
                res = cozi(sub, annotation)
                if res.empty:
                    continue
                res.insert(0, "stratum", name)
                res.insert(0, "n_stratum_cells", len(sub))
                rows.append(res)
                print(f"  [{annotation}/{facet}] {name}: {len(sub)} cells, "
                      f"{res['index_cell_type'].nunique()} types", flush=True)
            if not rows:
                continue
            tab = pd.concat(rows, ignore_index=True)
            tab.insert(0, "slide", slide)
            tab.to_csv(TBL / f"{slide}_{annotation}_{facet}.csv", index=False)
            plot_facets(tab, f"{slide} — {annotation} — by {facet}",
                        PLT / f"{slide}_{annotation}_{facet}.png")
    print(slide, ": done", flush=True)


# ── plotting: dot-heatmap, colour = z-score, size = conditional ratio ─────────
def type_order(types):
    return sorted(set(types), key=lambda l: (l.startswith("Tumour"), l))


def dot_panel(ax, sub, order, title, show_y=True):
    ix = {t: i for i, t in enumerate(order)}
    d = sub[sub["index_cell_type"].isin(ix) & sub["neighbor_cell_type"].isin(ix)]
    ax.scatter(d["neighbor_cell_type"].map(ix), d["index_cell_type"].map(ix),
               s=8 + 220 * d["cond_ratio"].clip(0, 1), c=d["zscore"].clip(-Z_CLIP, Z_CLIP),
               cmap="RdBu_r", vmin=-Z_CLIP, vmax=Z_CLIP, edgecolor="0.3", linewidth=0.3)
    ax.set_xlim(-0.7, len(order) - 0.3)
    ax.set_ylim(len(order) - 0.3, -0.7)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=90, fontsize=6)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order if show_y else [], fontsize=6)
    ax.set_title(title, fontsize=8)
    ax.set_aspect("equal")
    ax.grid(color="0.92", linewidth=0.4)
    ax.set_axisbelow(True)


def plot_facets(tab, title, path, ncols=5):
    levels = list(dict.fromkeys(tab["stratum"]))
    order = type_order(tab["index_cell_type"])
    ncols = min(ncols, len(levels))
    nrows = int(np.ceil(len(levels) / ncols))
    cell = max(2.6, 0.17 * len(order))
    fig, axes = plt.subplots(nrows, ncols, figsize=(cell * ncols + 2.2, cell * nrows + 1.2),
                             squeeze=False)
    for k, ax in enumerate(axes.ravel()):
        if k >= len(levels):
            ax.axis("off")
            continue
        sub = tab[tab["stratum"] == levels[k]]
        dot_panel(ax, sub, order, f"{levels[k]} (n={int(sub['n_stratum_cells'].iloc[0])})",
                  show_y=(k % ncols == 0))
    fig.suptitle(title, fontsize=11)
    fig.supxlabel("neighbour cell type", fontsize=8)
    fig.supylabel("index cell type", fontsize=8)
    fig.tight_layout(rect=(0, 0, 0.9, 0.97))
    add_legends(fig)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def add_legends(fig):
    sm = plt.cm.ScalarMappable(cmap="RdBu_r", norm=plt.Normalize(-Z_CLIP, Z_CLIP))
    cax = fig.add_axes([0.92, 0.55, 0.015, 0.25])
    fig.colorbar(sm, cax=cax).set_label("COZI z-score / sqrt(N)", fontsize=8)
    handles = [Line2D([], [], marker="o", ls="", mfc="0.7", mec="0.3",
                      markersize=np.sqrt(8 + 220 * v), label=f"{v:.2f}") for v in (0.1, 0.5, 1.0)]
    fig.legend(handles=handles, title="cond. ratio", fontsize=7, title_fontsize=8,
               loc="center right", bbox_to_anchor=(1.0, 0.35), frameon=False)


# ── aggregate across samples ──────────────────────────────────────────────────
def aggregate():
    AGG.mkdir(parents=True, exist_ok=True)
    for annotation in ANNOTATIONS:
        for facet in ("whole", "structure"):
            files = sorted(TBL.glob(f"LUT-245-*_{annotation}_{facet}.csv"))
            if not files:
                continue
            allt = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
            m = (allt.groupby(["stratum", "index_cell_type", "neighbor_cell_type"], sort=False)
                     .agg(zscore=("zscore", "mean"), cond_ratio=("cond_ratio", "mean"),
                          n_samples=("slide", "nunique"),
                          n_stratum_cells=("n_stratum_cells", "sum"))
                     .reset_index())
            # keep pairs seen in >= 2 samples (or all, if only one sample ran)
            m = m[m["n_samples"] >= min(2, allt["slide"].nunique())]
            m.to_csv(AGG / f"{annotation}_{facet}_mean.csv", index=False)
            lv = [l for l in STRUCT_LVLS if l in set(m["stratum"])] if facet == "structure" else ["whole"]
            m = m.assign(stratum=pd.Categorical(m["stratum"], lv, ordered=True)).sort_values("stratum")
            plot_facets(m, f"mean over {allt['slide'].nunique()} samples — {annotation} — by {facet}",
                        AGG / f"{annotation}_{facet}_mean.png", ncols=3)
            print("aggregate:", annotation, facet, "done", flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "aggregate":
        aggregate()
    else:
        run_sample(int(sys.argv[1]))

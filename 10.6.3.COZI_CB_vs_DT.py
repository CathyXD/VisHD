#!/usr/bin/env python
"""10.6.3.COZI_CB_vs_DT.py   (per-sample 1-8, then `compare` run-once)

COZI neighbour preference, CB (pre-treatment) vs DT (post-treatment) tissue. CB and DT cells of a
slide lie in separate tissue pieces (~100% of kNN neighbours share category_bin), so COZI is run
within each piece separately, with the same settings as 10.6.2.COZI_conditional_score.py.

Cell identities (tumour collapsed to a single "Tumour" label so CB and DT are comparable):
  layer    normal -> general layer (Stromal/Myeloid/Lymphoid/Epithelial/Neural)
  subtype  normal -> final_annotation subtype

Outputs under ~/VisHD/10.6.COZI_conditional_score/cb_vs_dt/:
  per_sample_tables/<slide>_<annotation>.csv   stratum = CB / DT
  paired_<annotation>.csv                      one row per slide x A x B present in both CB and DT
  compare_<annotation>.csv + .png              paired (per-slide) DT - CB, Wilcoxon signed-rank

  python 10.6.3.COZI_CB_vs_DT.py <sample-index 1-8>
  python 10.6.3.COZI_CB_vs_DT.py compare
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import wilcoxon

_spec = importlib.util.spec_from_file_location(
    "cozi106", Path(__file__).with_name("10.6.2.COZI_conditional_score.py"))
c106 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c106)

ANNOTATIONS = ["layer", "subtype"]
OUT = c106.OUT / "cb_vs_dt"
TBL = OUT / "per_sample_tables"


def run_sample(idx):
    slide = c106.sample_names()[idx - 1]
    print("Working at", slide, flush=True)
    TBL.mkdir(parents=True, exist_ok=True)
    df = c106.load_sample(slide)
    is_tum = df["final_annotation"].astype(str).str.startswith("Tumour")
    df["layer"] = np.where(is_tum, "Tumour", df["layer_identity"])
    df["subtype"] = np.where(is_tum, "Tumour", df["final_annotation"])
    for annotation in ANNOTATIONS:
        rows = []
        for cat in ("CB", "DT"):
            sub = df[df["category_bin"] == cat]
            if len(sub) < c106.MIN_STRATUM:
                print(f"  [{annotation}] skip {cat}: {len(sub)} cells", flush=True)
                continue
            res = c106.cozi(sub, annotation)
            if res.empty:
                continue
            res.insert(0, "stratum", cat)
            res.insert(0, "n_tumour", int((sub[annotation] == "Tumour").sum()))
            res.insert(0, "n_stratum_cells", len(sub))
            rows.append(res)
            print(f"  [{annotation}] {cat}: {len(sub)} cells, "
                  f"{res['index_cell_type'].nunique()} types", flush=True)
        if rows:
            tab = pd.concat(rows, ignore_index=True)
            tab.insert(0, "slide", slide)
            tab.to_csv(TBL / f"{slide}_{annotation}.csv", index=False)
    print(slide, ": done", flush=True)


def compare():
    for annotation in ANNOTATIONS:
        allt = pd.concat([pd.read_csv(f) for f in sorted(TBL.glob(f"LUT-245-*_{annotation}.csv"))],
                         ignore_index=True)
        w = allt.pivot_table(index=["slide", "index_cell_type", "neighbor_cell_type"],
                             columns="stratum", values=["zscore", "cond_ratio"]).dropna()
        w.columns = [f"{v}_{s}" for v, s in w.columns]
        w = w.reset_index()
        w["dz"] = w["zscore_DT"] - w["zscore_CB"]
        w["dcr"] = w["cond_ratio_DT"] - w["cond_ratio_CB"]
        w.to_csv(OUT / f"paired_{annotation}.csv", index=False)

        def summ(g):
            p = wilcoxon(g["dz"]).pvalue if len(g) >= 4 and g["dz"].abs().sum() > 0 else np.nan
            return pd.Series({"n_slides": len(g), "z_CB": g["zscore_CB"].mean(),
                              "z_DT": g["zscore_DT"].mean(), "mean_dz": g["dz"].mean(),
                              "n_DT_higher": int((g["dz"] > 0).sum()),
                              "cr_CB": g["cond_ratio_CB"].mean(), "cr_DT": g["cond_ratio_DT"].mean(),
                              "wilcoxon_p": p})
        s = (w.groupby(["index_cell_type", "neighbor_cell_type"]).apply(summ, include_groups=False)
              .reset_index().sort_values("wilcoxon_p"))
        s.to_csv(OUT / f"compare_{annotation}.csv", index=False)
        plot_compare(w, annotation)
        print("compare:", annotation, "done", flush=True)


def plot_compare(w, annotation):
    tw = w[(w["index_cell_type"] == "Tumour") | (w["neighbor_cell_type"] == "Tumour")]
    pairs = sorted(set(zip(tw["index_cell_type"], tw["neighbor_cell_type"])),
                   key=lambda p: (p[0] != "Tumour", p))
    fig, axes = plt.subplots(1, 2, figsize=(10, 0.32 * len(pairs) + 1.5), sharey=True)
    for ax, (v, lab) in zip(axes, [("zscore", "COZI z / sqrt(N)"), ("cond_ratio", "cond. ratio")]):
        for k, (a, b) in enumerate(pairs):
            g = tw[(tw["index_cell_type"] == a) & (tw["neighbor_cell_type"] == b)]
            for _, r in g.iterrows():
                ax.plot([r[f"{v}_CB"], r[f"{v}_DT"]], [k - 0.12, k + 0.12], color="0.75", lw=0.6)
            ax.scatter(g[f"{v}_CB"], np.full(len(g), k - 0.12), s=12, color="#1f77b4",
                       label="CB" if k == 0 else None)
            ax.scatter(g[f"{v}_DT"], np.full(len(g), k + 0.12), s=12, color="#d62728",
                       label="DT" if k == 0 else None)
        ax.axvline(0, color="0.5", lw=0.5)
        ax.set_xlabel(lab)
    axes[0].set_yticks(range(len(pairs)))
    axes[0].set_yticklabels([f"{a} → {b}" for a, b in pairs], fontsize=7)
    axes[0].invert_yaxis()
    axes[0].legend(fontsize=7, frameon=False)
    fig.suptitle(f"COZI CB vs DT tissue, paired by slide — {annotation}", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / f"compare_{annotation}.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "compare":
        compare()
    else:
        run_sample(int(sys.argv[1]))

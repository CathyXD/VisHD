#!/usr/bin/env python
"""10.6.4.COZI_structure.py   (per-sample 1-8, then `compare` run-once)

COZI neighbour preference by tumour-border zone (10.3 SPIAT Structure, merged as in 10.4), within
each CB / DT tissue piece. Each raw 10.3 Structure holds only tumour or only normal cells, so a
tumour region is paired with its normal counterpart to give zones that hold both:
  Core    Inside (+Internal.margin)            + Infiltrated.CoI (+Internal.margin.CoI)
  Margin  Peripheral (Border + External.margin) + Peripheral.CoI (External.margin.CoI)
  Distal  Outside                               + Stromal.CoI
The kNN graph is rebuilt within each slide x CB/DT x zone stratum; settings as in
10.6.2.COZI_conditional_score.py. Tumour is one label; normal cells by layer or by subtype.

Outputs under ~/VisHD/10.6.COZI_conditional_score/structure/:
  per_sample_tables/<slide>_<annotation>.csv   one row per CB/DT x zone x A x B
  units_<annotation>.csv                       all strata stacked
  zone_summary_<annotation>.csv                per CB/DT(+All) x zone x pair: mean z, cond_ratio, n units
  zone_tests_<annotation>.csv                  paired Wilcoxon between zones (units = slide x CB/DT)

  python 10.6.4.COZI_structure.py <sample-index 1-8>
  python 10.6.4.COZI_structure.py compare
"""
import importlib.util
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

_spec = importlib.util.spec_from_file_location(
    "cozi106", Path(__file__).with_name("10.6.2.COZI_conditional_score.py"))
c106 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(c106)

ZONES = {"Inside": "Core", "Infiltrated.CoI": "Core",
         "Peripheral": "Margin", "Peripheral.CoI": "Margin",
         "Outside": "Distal", "Stromal.CoI": "Distal"}
ZONE_LVLS = ["Core", "Margin", "Distal"]
ANNOTATIONS = ["layer", "subtype"]
OUT = c106.OUT / "structure"
TBL = OUT / "per_sample_tables"


def run_sample(idx):
    slide = c106.sample_names()[idx - 1]
    print("Working at", slide, flush=True)
    TBL.mkdir(parents=True, exist_ok=True)
    df = c106.load_sample(slide)  # Structure already merged via PERIPHERAL_MAP
    df["zone"] = df["Structure"].map(ZONES)
    is_tum = df["final_annotation"].astype(str).str.startswith("Tumour")
    df["layer"] = np.where(is_tum, "Tumour", df["layer_identity"])
    df["subtype"] = np.where(is_tum, "Tumour", df["final_annotation"])
    for annotation in ANNOTATIONS:
        rows = []
        for cat in ("CB", "DT"):
            for zone in ZONE_LVLS:
                sub = df[(df["category_bin"] == cat) & (df["zone"] == zone)]
                if len(sub) < c106.MIN_STRATUM:
                    print(f"  [{annotation}] skip {cat}/{zone}: {len(sub)} cells", flush=True)
                    continue
                res = c106.cozi(sub, annotation)
                if res.empty:
                    continue
                res.insert(0, "zone", zone)
                res.insert(0, "category_bin", cat)
                res.insert(0, "n_tumour", int((sub[annotation] == "Tumour").sum()))
                res.insert(0, "n_stratum_cells", len(sub))
                rows.append(res)
                print(f"  [{annotation}] {cat}/{zone}: {len(sub)} cells, "
                      f"{res['index_cell_type'].nunique()} types", flush=True)
        if rows:
            tab = pd.concat(rows, ignore_index=True)
            tab.insert(0, "slide", slide)
            tab.to_csv(TBL / f"{slide}_{annotation}.csv", index=False)
    print(slide, ": done", flush=True)


def compare():
    keys = ["index_cell_type", "neighbor_cell_type"]
    for annotation in ANNOTATIONS:
        u = pd.concat([pd.read_csv(f) for f in sorted(TBL.glob(f"LUT-245-*_{annotation}.csv"))],
                      ignore_index=True)
        u["unit"] = u["slide"] + "_" + u["category_bin"]
        u.to_csv(OUT / f"units_{annotation}.csv", index=False)

        both = pd.concat([u, u.assign(category_bin="All")])
        s = (both.groupby(["category_bin", "zone"] + keys)
                 .agg(zscore=("zscore", "mean"), cond_ratio=("cond_ratio", "mean"),
                      n_units=("unit", "nunique"))
                 .reset_index())
        s.to_csv(OUT / f"zone_summary_{annotation}.csv", index=False)

        tests = []
        w = u.pivot_table(index=["unit"] + keys, columns="zone", values="zscore")
        for za, zb in combinations(ZONE_LVLS, 2):
            if za not in w or zb not in w:
                continue
            for (a, b), g in w[[za, zb]].dropna().groupby(level=keys):
                d = g[zb] - g[za]
                p = wilcoxon(d).pvalue if len(d) >= 4 and d.abs().sum() > 0 else np.nan
                tests.append({"index_cell_type": a, "neighbor_cell_type": b, "zone_a": za, "zone_b": zb,
                              "n_units": len(d), "z_a": g[za].mean(), "z_b": g[zb].mean(),
                              "mean_dz": d.mean(), "n_b_higher": int((d > 0).sum()), "wilcoxon_p": p})
        pd.DataFrame(tests).sort_values("wilcoxon_p").to_csv(OUT / f"zone_tests_{annotation}.csv", index=False)
        print("compare:", annotation, "done", flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "compare":
        compare()
    else:
        run_sample(int(sys.argv[1]))

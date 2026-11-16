"""Stage 4 aggregation for 2026-11-13_random_replicates.

1. setting_aggregates.main() (copy of benchmark40's per-setting analysis) on the 64 new settings
   -> results/settings_aggregate.csv, results/settings_summary.json, results/candidates_long.csv,
      results/job_status.csv.
2. The original instance of each (n, M) is taken from ../2026-11-13_benchmark40/results/aggregate.csv
   (read-only; its sha256 goes to aggregate.json).
3. results/aggregate.csv: one row per (n, M) cell over the five instances (4 new + original):
   ratio mean, sd, min, max; outcome counts (+-1 % tie band); modal outcome and its count; best
   published method counts; selected ATLAS backend counts.
   results/instances_long.csv: the 80 per-instance rows used for the cell statistics.
Rule of plan.md (Stopping criterion): published methods >= 1.4x ATLAS in every benchmark40 random
setting were run on M <= 256 only (results/launch_notes.md); best published at M = 1024 is over
RW, GH, LimTDD, QW and VTM, the methods within 1.4x.
"""
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, HERE)
import setting_aggregates as SA  # noqa: E402

E1 = os.path.normpath(os.path.join(ROOT, "..", "2026-11-13_benchmark40", "results", "aggregate.csv"))
KEEP = ["setting_id", "family", "n", "M", "atlas_cnot", "atlas_candidate", "atlas_backend", "best_published",
        "best_published_method", "n_published_available", "ratio", "outcome", "own_cnot", "tree_alone_cnot",
        "ratio_tree", "ratio_own", "pool_min_fid", "atlas_anc_total", "atlas_nc"]


def main():
    A, summ = SA.main()
    new = A[KEEP].copy()
    new["instance"] = new.setting_id.str.split("_s").str[1].map(lambda s: f"seed {s}")
    e1 = pd.read_csv(E1)
    orig = e1[e1.family == "Random"][KEEP].copy()
    orig["instance"] = "original"
    L = pd.concat([orig, new], ignore_index=True).sort_values(["n", "M", "instance"])
    L.to_csv(os.path.join(ROOT, "results", "instances_long.csv"), index=False)

    rows = []
    for (n, M), g in L.groupby(["n", "M"]):
        oc = g.outcome.value_counts()
        mode = oc.idxmax()
        rows.append(dict(
            n=int(n), M=int(M), n_instances=int(len(g)),
            ratio_mean=float(g.ratio.mean()), ratio_sd=float(g.ratio.std(ddof=1)),
            ratio_min=float(g.ratio.min()), ratio_max=float(g.ratio.max()),
            ratio_original=float(g[g.instance == "original"].ratio.iloc[0]),
            wins=int(oc.get("win", 0)), ties=int(oc.get("tie", 0)), losses=int(oc.get("loss", 0)),
            modal_outcome=mode, modal_count=int(oc.max()),
            outcome_original=g[g.instance == "original"].outcome.iloc[0],
            original_agrees_with_mode=bool(g[g.instance == "original"].outcome.iloc[0] == mode),
            best_published_methods=";".join(f"{k}:{v}" for k, v in g.best_published_method.value_counts().items()),
            atlas_backends=";".join(f"{k}:{v}" for k, v in g.atlas_backend.value_counts().items()),
            atlas_cnot_mean=float(g.atlas_cnot.mean()), atlas_cnot_rel_sd=float(g.atlas_cnot.std(ddof=1) / g.atlas_cnot.mean()),
            tree_alone_ratio_mean=float(g.ratio_tree.mean()), own_ratio_mean=float(g.ratio_own.mean()),
            min_fid=float(g.pool_min_fid.min()),
        ))
    C = pd.DataFrame(rows)
    C.to_csv(os.path.join(ROOT, "results", "aggregate.csv"), index=False)

    S = {"e1_aggregate_sha256": hashlib.sha256(open(E1, "rb").read()).hexdigest(),
         "n_cells": int(len(C)), "n_instance_settings": int(len(L)),
         "jobs_new": summ.get("jobs", {}),
         "wtl_all_instances": [int((L.outcome == o).sum()) for o in ("win", "tie", "loss")],
         "wtl_new_instances": [int((new.outcome == o).sum()) for o in ("win", "tie", "loss")],
         "cells_modal_count_ge4": int((C.modal_count >= 4).sum()),
         "cells_all_same": int((C.modal_count == C.n_instances).sum()),
         "cells_with_loss": int((C.losses > 0).sum()),
         "cells_original_agrees": int(C.original_agrees_with_mode.sum()),
         "ratio_min_overall": float(L.ratio.min()), "ratio_min_setting": L.loc[L.ratio.idxmin(), "setting_id"]
         if L.ratio.notna().any() else None,
         "min_fid": float(L.pool_min_fid.min()),
         "by_M": {int(M): dict(wtl=[int((g.outcome == o).sum()) for o in ("win", "tie", "loss")],
                               ratio_gm=SA.gm(g.ratio), ratio_min=float(g.ratio.min()), ratio_max=float(g.ratio.max()))
                  for M, g in L.groupby("M")},
         "ablation_tree_wtl_all": [int((L.ratio_tree.map(SA.outcome) == o).sum()) for o in ("win", "tie", "loss")],
         "ablation_own_wtl_all": [int((L.ratio_own.map(SA.outcome) == o).sum()) for o in ("win", "tie", "loss")],
         "selected_backend_counts": L.atlas_backend.value_counts().to_dict(),
         "hypothesis_supported": bool((C.modal_count >= 4).all())}
    json.dump(S, open(os.path.join(ROOT, "results", "aggregate.json"), "w"), indent=1, default=str)
    viz = {"figures": [
        {"title": "Best published / ATLAS over five random instances", "plot_type": "scatter", "x_axis": "n",
         "y_axis": "ratio", "z_axis": None, "series": "instance", "filters": {}, "log_scale_x": False,
         "log_scale_y": False},
        {"title": "Mean ratio per (n, M) cell", "plot_type": "heatmap", "x_axis": "M", "y_axis": "n",
         "z_axis": "ratio_mean", "series": None, "filters": {}, "log_scale_x": True, "log_scale_y": False},
        {"title": "Ratio spread per cell", "plot_type": "bar", "x_axis": "n", "y_axis": "ratio_sd", "z_axis": None,
         "series": "M", "filters": {}, "log_scale_x": False, "log_scale_y": False}]}
    json.dump(viz, open(os.path.join(ROOT, "results", "viz_schema.json"), "w"), indent=1)
    pd.set_option("display.width", 250)
    print(C[["n", "M", "ratio_mean", "ratio_sd", "ratio_min", "ratio_max", "wins", "ties", "losses",
             "outcome_original", "best_published_methods", "atlas_backends"]].to_string())
    print(json.dumps(S, indent=1, default=str)[:4000])


if __name__ == "__main__":
    main()

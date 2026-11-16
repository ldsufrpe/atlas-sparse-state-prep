"""Stage 4 aggregation for 2026-11-13_gf2_pretransform.

Reads results/raw/*.json (one file per instance; records = loader x pre-transform variant) and writes
  results/aggregate.csv   one row per (instance, loader)
  results/aggregate.json  summary statistics
  results/viz_schema.json dashboard recipe

Variants: none; greedy (Algorithm 1 of the report, weight objective); rank (Chen et al.'s rank
reduction); rank+greedy (greedy started from the rank-reduced support); rref (full column-reduced
echelon form); rref_xref (same after XOR with the best reference configuration); rref_k<k> (partial
echelon, RW only). Every total = loader CNOTs on the transformed support + synthesis CNOTs of the map
(best of PMH s = 1..6 and greedy sum/log/sq, each on A, A^-1, A^T, A^-T).

Break-even of an echelon form against a baseline variant v: the synthesis must cost less than
cost(v) - loader cost on the echelon support. The report quotes it against `none` for RW at d = n.
"""
import glob
import json
import os
import re

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
TIE = 0.0  # exact integer comparison of CNOT totals


def gm(x):
    x = [v for v in x if v and v > 0 and np.isfinite(v)]
    return float(np.exp(np.mean(np.log(x)))) if x else float("nan")


def parse(job):
    m = re.match(r"hub(\d+)_M(\d+)$", job)
    if m:
        return dict(family="Hubbard", n=int(m[1]), M=int(m[2]), seed=None)
    m = re.match(r"rand_n(\d+)_s(\d+)$", job)
    return dict(family="Random d=n", n=int(m[1]), M=int(m[1]), seed=int(m[2]))


def main():
    rows, long = [], []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "raw", "*.json"))):
        j = json.load(open(f))
        if j["status"] != "success":
            continue
        meta = parse(j["job_id"])
        for r in j["records"]:
            long.append(dict(inst_id=j["job_id"], **meta, **{k: v for k, v in r.items() if k != "synth_all"}))
        for loader in ("TQL", "RW"):
            R = {r["variant"]: r for r in j["records"] if r["loader"] == loader}
            if not R:
                continue
            row = dict(inst_id=j["job_id"], loader=loader, **meta)
            for v, col in (("none", "none"), ("greedy", "greedy"), ("rank", "rank"), ("rank+greedy", "rank_greedy"),
                           ("rref", "rref"), ("rref_xref", "rref_xref")):
                if v in R:
                    row[f"cnot_{col}"] = int(R[v]["cnot"])
            row["rank"] = R.get("rank", {}).get("rank")
            row["dependent_cols"] = R.get("rank", {}).get("dependent")
            part = {v: r for v, r in R.items() if v.startswith("rref_k")}
            if part:
                bk = min(part, key=lambda v: part[v]["cnot"])
                row["cnot_rref_partial_best"] = int(part[bk]["cnot"])
                row["rref_partial_best_k"] = int(bk[6:])
                row["n_partial"] = len(part)
            for v in ("rref", "rref_xref"):
                if v in R:
                    row[f"{v}_loader"] = int(R[v]["cnot_loader"])
                    row[f"{v}_synth"] = int(R[v]["transform_cnot"])
                    row[f"{v}_synth_method"] = R[v].get("synth")
                    sa = R[v].get("synth_all") or {}
                    pm = [c for k, c in sa.items() if k.startswith("pmh")]
                    gr = [c for k, c in sa.items() if k.startswith("greedy")]
                    row[f"{v}_synth_best_pmh"] = int(min(pm)) if pm else None
                    row[f"{v}_synth_best_greedy"] = int(min(gr)) if gr else None
            tot = {v: r["cnot"] for v, r in R.items()}
            best = min(tot, key=lambda v: (tot[v], v != "greedy"))
            row["best_variant"] = best
            row["best_cnot"] = int(tot[best])
            row["min_fid"] = float(min(r["fid"] for r in R.values()))
            g = row.get("cnot_greedy")
            row["rank_greedy_over_greedy"] = row["cnot_rank_greedy"] / g
            row["best_over_greedy"] = row["best_cnot"] / g
            row["rank_greedy_beats_greedy"] = bool(row["cnot_rank_greedy"] < g)
            for v in ("rref", "rref_xref"):
                if f"{v}_loader" in row:
                    row[f"{v}_breakeven_none"] = row["cnot_none"] - row[f"{v}_loader"]
                    row[f"{v}_breakeven_greedy"] = g - row[f"{v}_loader"]
                    row[f"{v}_beats_none"] = bool(row[f"cnot_{v}"] < row["cnot_none"])
                    row[f"{v}_beats_greedy"] = bool(row[f"cnot_{v}"] < g)
            row["echelon_any_beats_greedy"] = bool(min(row.get("cnot_rref", 1e18), row.get("cnot_rref_xref", 1e18),
                                                       row.get("cnot_rref_partial_best", 1e18)) < g)
            rows.append(row)
    A = pd.DataFrame(rows).sort_values(["loader", "family", "n", "M", "seed"], na_position="first")
    A.to_csv(os.path.join(ROOT, "results", "aggregate.csv"), index=False)
    pd.DataFrame(long).to_csv(os.path.join(ROOT, "results", "records_long.csv"), index=False)

    S = {"n_instances": int(A.inst_id.nunique()), "min_fid": float(A.min_fid.min())}
    for loader, g in A.groupby("loader"):
        d = {}
        for fam, s in list(g.groupby("family")) + [("All", g)]:
            d[fam] = dict(
                n=int(len(s)),
                rank_greedy_beats_greedy=int(s.rank_greedy_beats_greedy.sum()),
                rank_greedy_over_greedy_min=float(s.rank_greedy_over_greedy.min()),
                rank_greedy_over_greedy_gm=gm(s.rank_greedy_over_greedy),
                rank_greedy_best_inst=s.loc[s.rank_greedy_over_greedy.idxmin(), "inst_id"],
                best_over_greedy_min=float(s.best_over_greedy.min()),
                best_variant_counts=s.best_variant.value_counts().to_dict(),
                rref_beats_none=int(s.get("rref_beats_none", pd.Series(dtype=bool)).sum()),
                rref_beats_greedy=int(s.get("rref_beats_greedy", pd.Series(dtype=bool)).sum()),
                rref_xref_beats_greedy=int(s.get("rref_xref_beats_greedy", pd.Series(dtype=bool)).sum()),
                echelon_any_beats_greedy=int(s.echelon_any_beats_greedy.sum()),
                rank_eq_n=int((s["rank"] == s["n"]).sum()) if "rank" in s else None,
            )
        S[loader] = d
    # n = 60, d = n, seed 42 (the report's break-even case), both loaders
    r60 = A[(A.inst_id == "rand_n60_s42")]
    S["break_even_n60_s42"] = r60[[c for c in r60.columns if c.startswith(("loader", "cnot_", "rref"))]].to_dict(orient="records")
    # synthesis: greedy-log vs best PMH on the echelon maps
    sy = A.dropna(subset=["rref_synth_best_pmh", "rref_synth_best_greedy"])
    S["synth_greedy_le_pmh"] = int((sy.rref_synth_best_greedy <= sy.rref_synth_best_pmh).sum())
    S["synth_n"] = int(len(sy))
    S["synth_greedy_over_pmh_range"] = [float((sy.rref_synth_best_greedy / sy.rref_synth_best_pmh).min()),
                                        float((sy.rref_synth_best_greedy / sy.rref_synth_best_pmh).max())]
    json.dump(S, open(os.path.join(ROOT, "results", "aggregate.json"), "w"), indent=1, default=str)

    viz = {"figures": [
        {"title": "Rank-start greedy vs greedy transform (TQ-L), Hubbard", "plot_type": "bar", "x_axis": "inst_id",
         "y_axis": "rank_greedy_over_greedy", "z_axis": None, "series": None,
         "filters": {"loader": "TQL", "family": "Hubbard"}, "log_scale_x": False, "log_scale_y": False},
        {"title": "Echelon form: synthesis CNOTs vs break-even against no transform (RW, d = n)", "plot_type": "scatter",
         "x_axis": "n", "y_axis": "rref_synth", "z_axis": None, "series": "seed",
         "filters": {"loader": "RW", "family": "Random d=n"}, "log_scale_x": False, "log_scale_y": False},
        {"title": "Break-even of the echelon form against no transform (RW, d = n)", "plot_type": "scatter",
         "x_axis": "n", "y_axis": "rref_breakeven_none", "z_axis": None, "series": "seed",
         "filters": {"loader": "RW", "family": "Random d=n"}, "log_scale_x": False, "log_scale_y": False},
        {"title": "Total CNOTs by pre-transform (TQ-L, random d = n)", "plot_type": "line", "x_axis": "n",
         "y_axis": "best_over_greedy", "z_axis": None, "series": "seed",
         "filters": {"loader": "TQL", "family": "Random d=n"}, "log_scale_x": False, "log_scale_y": False}]}
    json.dump(viz, open(os.path.join(ROOT, "results", "viz_schema.json"), "w"), indent=1)
    print(json.dumps(S, indent=1, default=str)[:6000])


if __name__ == "__main__":
    main()

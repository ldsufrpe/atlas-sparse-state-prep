"""Stage 4 aggregation for 2026-11-13_cost_sensitivity.

Inputs: results/raw/*.json (own pool at each AND cost) and, read-only, the competitor and plug-in
records of 2026-11-13_benchmark40 (results/candidates_long.csv of that experiment; its sha256 is
recorded in aggregate.json).

Two comparison classes. Unitary (c = 8, 6: AND compute and uncompute are unitary): variants of
published methods that rely on mid-circuit measurement (Vilmart-Ty-Mang "adaptive Toffoli") are
excluded, as in 2026-11-13_benchmark40. Measurement-based (c = 5, 4: the AND is uncomputed by an
X-basis measurement): those variants are admitted. Both comparisons are written for every c
(`*_unitary`, `*_mbu`); the primary one (`ratio`, `outcome`) is the class that matches c.

Re-costing (report rule, most favourable to the competitors): every reported Toffoli of a published
method or plug-in candidate is treated as a member of an AND pair and lowered by (8 - c) CNOTs,
per variant, then the min over variants is taken. ATLAS at cost c = min over the own pool re-run
at c and the plug-in candidates re-costed the same way.

Writes results/aggregate.csv (one row per setting x c), results/aggregate.json, results/viz_schema.json.
"""
import glob
import hashlib
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
E1 = os.path.normpath(os.path.join(ROOT, "..", "2026-11-13_benchmark40", "results", "candidates_long.csv"))
TIE = 0.01


def gm(x):
    x = [v for v in x if v > 0 and np.isfinite(v)]
    return float(np.exp(np.mean(np.log(x)))) if x else float("nan")


def oc(r):
    return "win" if r > 1 + TIE else ("loss" if r < 1 - TIE else "tie")


def main():
    E = pd.read_csv(E1)
    rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "raw", "*.json"))):
        j = json.load(open(f))
        if j["status"] != "success":
            continue
        for r in j["records"]:
            rows.append(dict(setting_id=j["setting_id"], family=j["family"], n=j["n"], M=j["M"], c=j["and_pair"],
                             candidate=r["candidate"], cnot=r["cnot"], toffoli=r["toffoli"], fid=r["fid"],
                             mbu_min_fid=r.get("mbu_min_fid")))
    O = pd.DataFrame(rows)
    out = []
    for (sid, M, c), g in O.groupby(["setting_id", "M", "c"]):
        e = E[(E.setting_id == sid) & (E.M == M)]
        pub = e[e.group == "published"].copy()
        pub["cnot_c"] = pub.cnot - (8 - c) * pub.toffoli.fillna(0)
        plug = e[e.group == "plugin"].copy()
        plug["cnot_c"] = plug.cnot - (8 - c) * plug.toffoli.fillna(0)
        adaptive = pub.variant.astype(str).str.contains("adaptive", case=False)
        best_pub_u = pub[~adaptive].groupby("key").cnot_c.min()
        best_pub_m = pub.groupby("key").cnot_c.min()
        best_pub = best_pub_m if c <= 5 else best_pub_u
        own_min = g.cnot.min()
        atlas = min(own_min, plug.cnot_c.min()) if len(plug) else own_min
        row = dict(setting_id=sid, family=g.family.iloc[0], n=int(g.n.iloc[0]), M=int(M), c=int(c),
                   own_cnot=int(own_min), own_candidate=g.sort_values("cnot").iloc[0].candidate,
                   atlas_cnot=int(atlas), best_published=float(best_pub.min()) if len(best_pub) else np.nan,
                   best_published_method=best_pub.idxmin() if len(best_pub) else "",
                   n_published=int(len(best_pub)), min_fid=float(g.fid.min()),
                   mbu_min_fid=float(g.mbu_min_fid.dropna().min()) if g.mbu_min_fid.notna().any() else np.nan)
        row["comparison_class"] = "measurement-based" if c <= 5 else "unitary"
        for tag, bp in (("unitary", best_pub_u), ("mbu", best_pub_m)):
            row[f"best_published_{tag}"] = float(bp.min()) if len(bp) else np.nan
            row[f"best_published_method_{tag}"] = bp.idxmin() if len(bp) else ""
            row[f"ratio_{tag}"] = row[f"best_published_{tag}"] / row["atlas_cnot"]
            row[f"outcome_{tag}"] = oc(row[f"ratio_{tag}"])
        row["ratio"] = row["best_published"] / row["atlas_cnot"]
        row["outcome"] = oc(row["ratio"])
        out.append(row)
    A = pd.DataFrame(out).sort_values(["c", "family", "n", "M"], ascending=[False, True, True, True])
    A.to_csv(os.path.join(ROOT, "results", "aggregate.csv"), index=False)
    S = {"e1_candidates_sha256": hashlib.sha256(open(E1, "rb").read()).hexdigest()}
    for c, g in A.groupby("c"):
        d = {}
        for fam, s in list(g.groupby("family")) + [("All", g)]:
            d[fam] = dict(wtl=[int((s.outcome == o).sum()) for o in ("win", "tie", "loss")], gm=gm(s.ratio),
                          max=float(s.ratio.max()), min=float(s.ratio.min()), n=int(len(s)),
                          comparison_class=s.comparison_class.iloc[0])
            for tag in ("unitary", "mbu"):
                d[fam][f"wtl_{tag}"] = [int((s[f"outcome_{tag}"] == o).sum()) for o in ("win", "tie", "loss")]
                d[fam][f"gm_{tag}"] = gm(s[f"ratio_{tag}"])
                d[fam][f"min_{tag}"] = float(s[f"ratio_{tag}"].min())
        d["mbu_min_fid"] = float(g.mbu_min_fid.min()) if g.mbu_min_fid.notna().any() else None
        S[f"c={c}"] = d
    json.dump(S, open(os.path.join(ROOT, "results", "aggregate.json"), "w"), indent=1, default=str)
    viz = {"figures": [{"title": "Best published / ATLAS vs AND-pair cost", "plot_type": "line", "x_axis": "c",
                        "y_axis": "ratio", "z_axis": None, "series": "setting_id", "filters": {}, "log_scale_x": False,
                        "log_scale_y": False}]}
    json.dump(viz, open(os.path.join(ROOT, "results", "viz_schema.json"), "w"), indent=1)
    print(json.dumps(S, indent=1, default=str))


if __name__ == "__main__":
    main()

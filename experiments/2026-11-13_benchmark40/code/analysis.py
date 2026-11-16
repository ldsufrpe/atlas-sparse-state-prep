"""Stage 4 aggregation for 2026-11-13_benchmark40.

Reads results/raw/*.json and writes
  results/candidates_long.csv   every record (own candidates, published variants, plug-in runs)
  results/aggregate.csv         one row per setting (40 rows): ATLAS vs best published, per-method minima
  results/aggregate.json        summary statistics (W/T/L, geometric means, ablation, plug-in effect,
                                frontier, budgets, backend selection, breakdown, report comparison)
  results/viz_schema.json       dashboard recipe
Figures are produced by figures.py from these files.
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "atlaslib"))
from settings import DATASETS, MS, load_support  # noqa: E402

REPO = os.path.normpath(os.path.join(ROOT, "..", ".."))
REPORT_CSV = os.path.join(REPO, "reference", "ATLAS_final_completo", "dados", "atlas_results_40_settings.csv")

TIE = 0.01
REPORT12 = ["cvoqram", "be", "lt", "rw", "gh", "limtdd", "qw", "vtm", "mozafari", "lilu", "lll", "luoli"]
GRFAM = ["sgr", "mgr", "pgr"]
NAMES = {"cvoqram": "CVO-QRAM", "be": "BE-QRAM", "lt": "LT-QRAM", "rw": "Rupprecht-Wolk",
         "gh": "Gleinig-Hoefler", "limtdd": "LimTDD", "qw": "Quantum walks", "vtm": "Vilmart-Ty-Mang",
         "mozafari": "Mozafari DD", "lilu": "Li-Luo", "lll": "Luo-Li-Li", "luoli": "Luo-Li (T)",
         "sgr": "Sparse GR", "mgr": "Merged GR (exact)", "pgr": "Permutation GR"}
REPORT_COL = {"cvoqram": "CVO-QRAM (original)", "be": "BE-QRAM (original)", "lt": "LT-QRAM (original)",
              "rw": "Rupprecht-Wolk (original)", "gh": "Gleinig-Hoefler (original)", "limtdd": "LimTDD (original)",
              "qw": "Quantum walks (original)", "vtm": "Vilmart-Ty-Mang (original)",
              "mozafari": "Mozafari DD (original)", "lilu": "Li-Luo (original)", "lll": "Luo-Li-Li (original)",
              "luoli": "Luo-Li (T-count) (original)"}
PLUGINS = ["rw", "gh", "limtdd", "qw", "vtm", "sgr", "mgr", "pgr"]
BUDGETS = [0, 2, 4, 8, 9, 40]


def gm(x):
    x = [v for v in x if v and v > 0 and np.isfinite(v)]
    return float(np.exp(np.mean(np.log(x)))) if x else float("nan")


def outcome(r):
    return "win" if r > 1 + TIE else ("loss" if r < 1 - TIE else "tie")


def load_raw():
    rows = []
    status = []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "raw", "*.json"))):
        j = json.load(open(f))
        status.append(dict(job_id=j["job_id"], setting_id=j["setting_id"], M=j["M"], method=j["method"],
                           status=j["status"], wall=j["wallclock_seconds"], mem=j["peak_memory_mb"]))
        if j["status"] != "success":
            continue
        meth = j["method"]
        for r in j["records"]:
            d = dict(setting_id=j["setting_id"], family=j["family"], n=j["n"], M=j["M"], job=meth)
            if meth == "own":
                d.update(group="own", key=r["candidate"], variant=r["candidate"], backend=r["backend"])
            elif meth.startswith("pub:"):
                key = meth[4:]
                if key == "mts":
                    key = "be" if r["variant"].startswith("BE") else "lt"
                d.update(group="published", key=key, variant=r["variant"], backend=key)
            else:
                key = meth[5:]
                d.update(group="plugin", key=r["candidate"], variant=r["variant"], backend=key)
            for k in ("cnot", "toffoli", "rot", "nc", "anc", "anc_total", "T", "fid", "simulated",
                      "search_capped", "search_evals", "cnot_loader", "wall_s"):
                d[k] = r.get(k)
            # TQ-L never uses the depth-1 AND ancilla a_1 (its root selectors are always literals;
            # verified on 60 runs and shown in theory/atlas_guarantees.md), but Cost.anc reports the
            # largest ancilla index. Ancillas actually used = anc - 1. TQ (no literals) does use a_1.
            if d.get("backend") == "TQL" and (d.get("anc") or 0) >= 1:
                d["anc_reported"] = d["anc"]
                d["anc_total"] = d["anc"] - 1
            rows.append(d)
    return pd.DataFrame(rows), pd.DataFrame(status)


def pareto(df, cols=("cnot", "nc", "anc_total")):
    pts = df[list(cols)].to_numpy(dtype=float)
    keep = []
    for i, p in enumerate(pts):
        dom = np.all(pts <= p, axis=1) & np.any(pts < p, axis=1)
        keep.append(not dom.any())
    return df[np.array(keep)]


def main():
    L, S = load_raw()
    L.to_csv(os.path.join(ROOT, "results", "candidates_long.csv"), index=False)
    report = pd.read_csv(REPORT_CSV) if os.path.exists(REPORT_CSV) else None
    out_rows = []
    pools = {}
    for sid, fam, n, *_ in DATASETS:
        for M in MS:
            g = L[(L.setting_id == sid) & (L.M == M)]
            row = dict(setting_id=sid, family=fam, n=n, M=M)
            pub = g[g.group == "published"]
            # Unitary cost model: variants that rely on mid-circuit measurement (VTM "adaptive
            # Toffoli", CCX -> H + measurement + classically controlled CZ, counted 1 CNOT) belong to
            # the measurement-based comparison of 2026-11-13_cost_sensitivity, not to this one.
            pub = pub[~pub.variant.astype(str).str.contains("adaptive", case=False)]
            for key in REPORT12 + GRFAM:
                pk = pub[pub.key == key]
                if len(pk):
                    b = pk.sort_values(["cnot", "toffoli"]).iloc[0]
                    row[f"pub_{key}"] = int(b.cnot)
                    row[f"pub_{key}_variant"] = b.variant
                else:
                    row[f"pub_{key}"] = np.nan
            have12 = [k for k in REPORT12 if np.isfinite(row.get(f"pub_{k}", np.nan))]
            have15 = [k for k in REPORT12 + GRFAM if np.isfinite(row.get(f"pub_{k}", np.nan))]
            row["n_published_available"] = len(have15)
            if have15:
                kb = min(have15, key=lambda k: row[f"pub_{k}"])
                row["best_published"] = row[f"pub_{kb}"]
                row["best_published_method"] = NAMES[kb]
            if have12:
                kb12 = min(have12, key=lambda k: row[f"pub_{k}"])
                row["best_published12"] = row[f"pub_{kb12}"]
                row["best_published12_method"] = NAMES[kb12]
            # ATLAS pool: own candidates + plug-in base and transformed runs
            own = g[g.group == "own"]
            plug = g[g.group == "plugin"]
            pool = pd.concat([own, plug])
            pools[(sid, M)] = pool
            if len(pool):
                pool_sorted = pool.assign(own_first=(pool.group != "own").astype(int)).sort_values(["cnot", "own_first"])
                a = pool_sorted.iloc[0]
                row.update(atlas_cnot=int(a.cnot), atlas_candidate=a.key, atlas_backend=a.backend,
                           atlas_nc=int(a.nc), atlas_anc=int(a.anc), atlas_anc_total=int(a.anc_total),
                           atlas_toffoli=int(a.toffoli), atlas_rot=int(a.rot), atlas_T=int(a["T"] or 0),
                           pool_size=len(pool), pool_min_fid=float(pool.fid.dropna().min()) if pool.fid.notna().any() else np.nan)
            if len(own):
                tree0 = own[own.key.isin(["TQL0/bal", "TQL0/coh", "TQ0/bal", "TQ0/coh"])]
                row["tree_alone_cnot"] = int(tree0.cnot.min())
                row["own_cnot"] = int(own.cnot.min())
                row["own_best_candidate"] = own.sort_values("cnot").iloc[0].key
                tqlw = own[own.key == "TQL+w"]
                tql0 = own[own.key.isin(["TQL0/bal", "TQL0/coh"])]
                if len(tqlw) and len(tql0):
                    row["tql_transform_gain"] = float(tql0.cnot.min() / min(tqlw.cnot.min(), own[own.key.isin(['TQL+w','TQL+f'])].cnot.min()))
            for pk in PLUGINS:
                b0 = plug[plug.key == f"{pk}0"]
                bt = plug[plug.key == f"{pk}+w"]
                if len(b0) and len(bt):
                    row[f"plug_{pk}_base"] = int(b0.cnot.iloc[0])
                    row[f"plug_{pk}_affine"] = int(min(bt.cnot.iloc[0], b0.cnot.iloc[0]))
                    row[f"plug_{pk}_capped"] = bool(bt.search_capped.iloc[0])
            if "atlas_cnot" in row and "best_published" in row:
                row["ratio"] = row["best_published"] / row["atlas_cnot"]
                row["outcome"] = outcome(row["ratio"])
            if "atlas_cnot" in row and "best_published12" in row:
                row["ratio12"] = row["best_published12"] / row["atlas_cnot"]
                row["outcome12"] = outcome(row["ratio12"])
            for stage, col in (("tree", "tree_alone_cnot"), ("own", "own_cnot")):
                if col in row and "best_published" in row:
                    row[f"ratio_{stage}"] = row["best_published"] / row[col]
            # budgets and non-Clifford criterion over the ATLAS pool (anc_total)
            if len(pool):
                c0 = row["atlas_cnot"]
                for B in BUDGETS:
                    f = pool[pool.anc_total <= B]
                    row[f"budget{B}_cnot"] = int(f.cnot.min()) if len(f) else np.nan
                    row[f"budget{B}_backend"] = f.sort_values("cnot").iloc[0].key if len(f) else ""
                    row[f"budget{B}_penalty"] = (f.cnot.min() / c0 - 1) if len(f) else np.nan
                nc_best = pool.sort_values(["nc", "cnot"]).iloc[0]
                row.update(ncopt_candidate=nc_best.key, ncopt_nc=int(nc_best.nc), ncopt_cnot=int(nc_best.cnot),
                           ncopt_anc_total=int(nc_best.anc_total),
                           ncopt_dnc=nc_best.nc / row["atlas_nc"] - 1, ncopt_dcnot=nc_best.cnot / c0 - 1)
                fr = pareto(pool)
                row["frontier_size"] = len(fr)
                row["frontier_candidates"] = ";".join(sorted(set(fr.key)))
            # report comparison
            if report is not None:
                rr = report[(report.n == n) & (report.M == M) & (report.type == fam)]
                if len(rr):
                    rr = rr.iloc[0]
                    row["report_atlas"] = int(rr["ATLAS"])
                    row["report_best_original"] = int(rr["best original"])
                    row["report_outcome"] = rr["outcome (+-1% tie band)"]
                    for key, col in REPORT_COL.items():
                        row[f"report_{key}"] = rr[col]
            out_rows.append(row)
    A = pd.DataFrame(out_rows)
    A.to_csv(os.path.join(ROOT, "results", "aggregate.csv"), index=False)

    # ---------------- summary
    summ = dict(n_settings=len(A), complete=int(A["outcome"].notna().sum()) if "outcome" in A else 0)
    fams = {"Hubbard": A[A.family == "Hubbard"], "Random": A[A.family == "Random"]}
    if "outcome" in A:
        for nm, sub in list(fams.items()) + [("All", A)]:
            sub = sub[sub.outcome.notna()]
            summ[f"wtl_{nm}"] = [int((sub.outcome == o).sum()) for o in ("win", "tie", "loss")]
            summ[f"gm_{nm}"] = gm(sub.ratio)
            summ[f"max_{nm}"] = float(sub.ratio.max()) if len(sub) else float("nan")
            summ[f"min_{nm}"] = float(sub.ratio.min()) if len(sub) else float("nan")
            if "outcome12" in sub:
                summ[f"wtl12_{nm}"] = [int((sub.outcome12 == o).sum()) for o in ("win", "tie", "loss")]
                summ[f"gm12_{nm}"] = gm(sub.ratio12)
            for stage in ("tree", "own"):
                if f"ratio_{stage}" in sub:
                    oc = sub[f"ratio_{stage}"].map(outcome)
                    summ[f"ablation_{stage}_{nm}"] = [int((oc == o).sum()) for o in ("win", "tie", "loss")]
                    summ[f"ablation_{stage}_gm_{nm}"] = gm(sub[f"ratio_{stage}"])
            per = {}
            for key in REPORT12 + GRFAM:
                c = f"pub_{key}"
                if c in sub and sub[c].notna().any():
                    per[key] = gm(sub[c] / sub.atlas_cnot)
            summ[f"per_method_gm_{nm}"] = per
            pe = {}
            for pk in PLUGINS:
                if f"plug_{pk}_base" in sub and sub[f"plug_{pk}_base"].notna().any():
                    r = (sub[f"plug_{pk}_base"] / sub[f"plug_{pk}_affine"]).dropna()
                    pe[pk] = dict(gm=gm(r), max=float(r.max()), n_improved=int((r > 1).sum()), n=int(len(r)),
                                  n_capped=int(sub[f"plug_{pk}_capped"].fillna(False).sum()))
            summ[f"plugin_effect_{nm}"] = pe
        summ["selected_backend_counts"] = A.atlas_backend.value_counts().to_dict() if "atlas_backend" in A else {}
        summ["selected_candidate_counts"] = A.atlas_candidate.value_counts().to_dict() if "atlas_candidate" in A else {}
    # breakdown (Table 4 settings)
    bd = []
    from breakdown import tree_breakdown
    for sid, M in (("hub20", 64), ("hub20", 1024), ("hub60", 64), ("hub60", 1024), ("rand60", 64), ("rand60", 1024)):
        P, _, n = load_support(sid, M)
        d = tree_breakdown(P, n, "TQ", "cohesive")
        bd.append(dict(setting_id=sid, M=M, **d))
    pd.DataFrame(bd).to_csv(os.path.join(ROOT, "results", "breakdown.csv"), index=False)
    summ["breakdown"] = bd
    S.to_csv(os.path.join(ROOT, "results", "job_status.csv"), index=False)
    summ["jobs"] = S.status.value_counts().to_dict()
    json.dump(summ, open(os.path.join(ROOT, "results", "aggregate.json"), "w"), indent=1, default=str)
    print(json.dumps({k: v for k, v in summ.items() if k != "breakdown"}, indent=1, default=str)[:6000])


if __name__ == "__main__":
    main()

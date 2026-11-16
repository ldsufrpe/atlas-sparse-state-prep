"""Stage 4 aggregation for 2026-11-13_chen_instances.

ATLAS(CNOT) per instance = min CNOT over the own pool and the plug-in runs (as in
2026-11-13_benchmark40). ATLAS(budget) = same with anc_total <= the ancilla count of Chen et al.'s
binary-encoding method (sparse logical qubits - n), reported where some candidate meets it.
Published counts (data/published/*.json) are totals sparse + dense per method; Chen et al.'s
QDK estimator reports two rotations per real R_y (the report's Sec. on conventions), so their
rotation counts are also given halved (`*_rot_half`).

Writes results/aggregate.csv (one row per instance), results/candidates_long.csv,
results/aggregate.json, results/viz_schema.json.
"""
import glob
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
PUB = {"gf2x": "chen_gf2x", "gf2x_binary_encoding": "chen_be", "Rupprecht2026": "rwq", "Ramacciotti2024": "pgrq"}


def published():
    out = {}
    R = json.load(open(os.path.join(ROOT, "data", "published", "random_matrix_results.json")))["data"]
    for x in R:
        if x["source"] == "random":
            key = f"rand_n{x['num_qubits']:02d}_s42"
        else:
            key = f"chem_{x['molecule']}"
        out.setdefault(key, {})[PUB[x["method"]]] = x
    F = json.load(open(os.path.join(ROOT, "data", "published", "f2_matrix_results.json")))["data"]
    for meth, lst in F.items():
        for x in lst:
            out.setdefault(f"F2_d{x['num_dets']:02d}", {})[PUB[meth]] = x
    return out


def tot(x, k):
    return int(x["sparse"][k] + x["dense"][k])


def main():
    I = {x["inst_id"]: x for x in json.load(open(os.path.join(ROOT, "data", "instances.json")))}
    rows = []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "raw", "*.json"))):
        j = json.load(open(f))
        if j["status"] != "success":
            continue
        for r in j["records"]:
            d = dict(inst_id=j["inst_id"], source=j["source"], n=j["n"], d=j["d"], seed=j["seed"], job=j["method"])
            if j["method"] == "own":
                d.update(group="own", key=r["candidate"], backend=r["backend"])
            elif j["method"].startswith("plug:"):
                d.update(group="plugin", key=r["candidate"], backend=j["method"][5:])
            else:
                d.update(group="published", key=j["method"][4:], backend=j["method"][4:])
            for k in ("cnot", "toffoli", "rot", "nc", "anc", "anc_total", "T", "fid", "simulated", "variant"):
                d[k] = r.get(k)
            # TQ-L never uses ancilla a_1 (see 2026-11-13_benchmark40/code/analysis.py): used = anc - 1
            if d.get("backend") == "TQL" and (d.get("anc") or 0) >= 1:
                d["anc_reported"] = d["anc"]
                d["anc_total"] = d["anc"] - 1
            rows.append(d)
    L = pd.DataFrame(rows)
    L.to_csv(os.path.join(ROOT, "results", "candidates_long.csv"), index=False)
    pub = published()
    out = []
    for iid, inst in I.items():
        g = L[(L.inst_id == iid) & L.group.isin(["own", "plugin"])]
        if not len(g):
            continue
        row = dict(inst_id=iid, source=inst["source"], molecule=inst["molecule"], n=inst["n"], d=inst["d"], seed=inst["seed"])
        a = g.assign(o=(g.group != "own").astype(int)).sort_values(["cnot", "o"]).iloc[0]
        row.update(atlas_cnot=int(a.cnot), atlas_rot=int(a.rot), atlas_tof=int(a.toffoli), atlas_anc=int(a.anc_total),
                   atlas_nc=int(a.nc), atlas_backend=a.key, pool_min_fid=float(g.fid.dropna().min()))
        rwg = g[g.key.isin(["rw0", "rw+w"])]
        if len(rwg):
            b = rwg.sort_values("cnot").iloc[0]
            row.update(ourRW_cnot=int(b.cnot), ourRW_tof=int(b.toffoli), ourRW_rot=int(b.rot), ourRW_anc=int(b.anc_total))
        pg = L[(L.inst_id == iid) & (L.key == "pgr")]
        if len(pg):
            row.update(ourPGR_cnot=int(pg.cnot.iloc[0]), ourPGR_tof=int(pg.toffoli.iloc[0]))
        p = pub.get(iid, {})
        for k, x in p.items():
            row[f"{k}_tof"] = tot(x, "toffoli_count")
            row[f"{k}_rot"] = tot(x, "rotation_count")
            row[f"{k}_rot_half"] = tot(x, "rotation_count") / 2
            row[f"{k}_clif"] = tot(x, "clifford_count")
            row[f"{k}_anc"] = int(max(x["sparse"]["logical_qubits"], x["dense"]["logical_qubits"]) - inst["n"])
        if "chen_be_anc" in row:
            B = row["chen_be_anc"]
            f = g[g.anc_total <= B]
            if len(f):
                bb = f.sort_values("cnot").iloc[0]
                row.update(budget_cnot=int(bb.cnot), budget_rot=int(bb.rot), budget_tof=int(bb.toffoli),
                           budget_anc=int(bb.anc_total), budget_backend=bb.key)
            row["atlas_over_chen_clif"] = row["atlas_cnot"] / row["chen_be_clif"]
            row["atlas_tof_le_chen"] = bool(row["atlas_tof"] <= row["chen_be_tof"])
            row["atlas_rot_le_chen_half"] = bool(row["atlas_rot"] <= row["chen_be_rot_half"])
        out.append(row)
    A = pd.DataFrame(out)
    A.to_csv(os.path.join(ROOT, "results", "aggregate.csv"), index=False)
    S = {}
    pubd = A[A.chen_be_tof.notna()] if "chen_be_tof" in A else A.iloc[0:0]
    S["n_published_instances"] = int(len(pubd))
    if len(pubd):
        S["tof_le_chen"] = int(pubd.atlas_tof_le_chen.sum())
        S["rot_le_chen_half"] = int(pubd.atlas_rot_le_chen_half.sum())
        for src in ("chemical", "F2", "random"):
            s = pubd[pubd.source == src]
            if len(s):
                S[f"{src}_cnot_over_clif_range"] = [float(s.atlas_over_chen_clif.min()), float(s.atlas_over_chen_clif.max())]
                S[f"{src}_atlas_anc_range"] = [int(s.atlas_anc.min()), int(s.atlas_anc.max())]
                S[f"{src}_tof_le"] = int(s.atlas_tof_le_chen.sum())
                S[f"{src}_n"] = int(len(s))
    rnd = A[A.source == "random"]
    if len(rnd):
        sp = rnd.groupby("n").atlas_cnot.agg(["mean", "std", "min", "max", "count"])
        sp["rel_spread"] = (sp["max"] - sp["min"]) / (2 * sp["mean"])
        S["random_seed_spread"] = sp.reset_index().to_dict(orient="records")
        bk = rnd.groupby("n").atlas_backend.agg(lambda s: ",".join(sorted(set(s))))
        S["random_backends_by_n"] = bk.to_dict()
    if "ourPGR_tof" in A and "pgrq_tof" in A:
        c = A[A.pgrq_tof.notna() & A.ourPGR_tof.notna()]
        S["pgr_reconstruction_vs_qualtran_tof_ratio"] = [float((c.ourPGR_tof / c.pgrq_tof.replace(0, np.nan)).min()),
                                                        float((c.ourPGR_tof / c.pgrq_tof.replace(0, np.nan)).max())]
    if "ourRW_tof" in A and "rwq_tof" in A:
        c = A[A.rwq_tof.notna() & A.ourRW_tof.notna()]
        S["rw_tof_diff_vs_qualtran"] = [int((c.ourRW_tof - c.rwq_tof).min()), int((c.ourRW_tof - c.rwq_tof).max())]
    json.dump(S, open(os.path.join(ROOT, "results", "aggregate.json"), "w"), indent=1, default=str)
    viz = {"figures": [
        {"title": "ATLAS CNOT vs Chen et al. Clifford count (random d=n, seed 42)", "plot_type": "line", "x_axis": "n",
         "y_axis": "atlas_over_chen_clif", "z_axis": None, "series": "source", "filters": {"seed": 42}, "log_scale_x": False, "log_scale_y": False},
        {"title": "Toffoli count, ATLAS (F2)", "plot_type": "bar", "x_axis": "d", "y_axis": "atlas_tof", "z_axis": None,
         "series": None, "filters": {"source": "F2"}, "log_scale_x": False, "log_scale_y": False},
        {"title": "ATLAS CNOT count across seeds (random d=n)", "plot_type": "scatter", "x_axis": "n", "y_axis": "atlas_cnot",
         "z_axis": None, "series": "seed", "filters": {"source": "random"}, "log_scale_x": False, "log_scale_y": True}]}
    json.dump(viz, open(os.path.join(ROOT, "results", "viz_schema.json"), "w"), indent=1)
    print(json.dumps(S, indent=1, default=str)[:3000])


if __name__ == "__main__":
    main()

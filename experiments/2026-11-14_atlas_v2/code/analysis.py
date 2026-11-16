"""Stage 4 aggregation for 2026-11-14_atlas_v2.

Inputs
  results/raw/<set>_<instance>_<M>.json      new TQ-L candidates (guard off/on, flip off/on)
  read-only, from the closed experiments (sha256 recorded in aggregate.json):
    bench: 2026-11-13_benchmark40/results/{candidates_long.csv, aggregate.csv}
    chen : 2026-11-13_chen_instances/results/{candidates_long.csv, aggregate.csv}
    rep  : 2026-11-13_random_replicates/results/{candidates_long.csv, instances_long.csv}
    c4, c5, c6: 2026-11-13_cost_sensitivity/results/{raw/*_and31|32|33.json, aggregate.csv} and
           benchmark40's candidates_long.csv (published and plug-in records re-costed by (8 - c) CNOTs
           per Toffoli, the closed experiment's rule). Primary comparison class as in that experiment:
           measurement-based (VTM adaptive variant admitted) at c <= 5, unitary at c = 6; both written.

Configurations: the 2^3 combinations of G (guarded rule), P (extended pool), F (mask flip); "none" is
the closed ATLAS and must reproduce its count in every instance-setting (asserted), "GPF" is the three
changes together without the closed pool (kept as the ablation "v2-unsafe": it can exceed the closed
ATLAS through the guarded rule's search-path effect). ATLAS(config) = min over the config's TQ-L
candidates, the unchanged non-TQ-L own records and the unchanged plug-in records; ties: TQ-L
candidates first (pool order), then the other own candidates, then plug-ins.
"safe" is ATLAS v2: the TQ-L candidates of "none" (the closed pool, listed first and tagged @closed)
together with those of "GPF", plus the same non-TQ-L own and plug-in records. Hence
atlas_cnot_safe = min(atlas_cnot_none, atlas_cnot_GPF) by construction (asserted), and a v2 circuit
replaces the closed one only when it is strictly cheaper in CNOT.
Ratio = best published / ATLAS; tie band +-0.01.

Outputs: results/aggregate.csv (one row per set x instance-setting), results/aggregate.json (summary),
results/candidates_long.csv (every new TQ-L record), results/viz_schema.json, results/job_status.csv.
"""
from __future__ import annotations

import glob
import hashlib
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
EXP = os.path.normpath(os.path.join(ROOT, ".."))
B40 = os.path.join(EXP, "2026-11-13_benchmark40", "results")
CHEN = os.path.join(EXP, "2026-11-13_chen_instances", "results")
REP = os.path.join(EXP, "2026-11-13_random_replicates", "results")
CS = os.path.join(EXP, "2026-11-13_cost_sensitivity", "results")

OLD_POOL = ("TQL0/bal", "TQL0/coh", "TQL+w", "TQL+f")
NEW_POOL = ("TQL+rg", "TQL+rx")
CONFIGS = ["none", "G", "P", "F", "GP", "GF", "PF", "GPF", "safe"]
REPORT = ("none", "GPF", "safe")      # configs with full resource columns
TIE = 0.01
RES = ("cnot", "toffoli", "rot", "nc", "anc_total")
READ = []          # closed files read (path, sha256)


def _read_csv(p):
    READ.append((os.path.relpath(p, EXP), hashlib.sha256(open(p, "rb").read()).hexdigest()))
    return pd.read_csv(p)


def gm(x):
    x = [v for v in x if v and v > 0 and np.isfinite(v)]
    return float(np.exp(np.mean(np.log(x)))) if x else float("nan")


def outcome(r):
    return "win" if r > 1 + TIE else ("loss" if r < 1 - TIE else "tie")


def wtl(s):
    return [int((s == o).sum()) for o in ("win", "tie", "loss")]


# ----------------------------------------------------------------------------- new records
def load_new():
    jobs, status = {}, []
    for f in sorted(glob.glob(os.path.join(ROOT, "results", "raw", "*.json"))):
        j = json.load(open(f))
        status.append(dict(job_id=j["job_id"], set=j["set"], instance_id=j["instance_id"], M=j["M"],
                           status=j["status"], wall=j["wallclock_seconds"], mem=j["peak_memory_mb"]))
        if j["status"] == "success":
            jobs[(j["set"], j["instance_id"], int(j["M"]))] = j
    return jobs, pd.DataFrame(status)


# ----------------------------------------------------------------------------- closed records
def _pool_rows(df, own_key="key"):
    """Non-TQ-L own records and plug-in records as plain dicts."""
    out = []
    for r in df.itertuples(index=False):
        d = r._asdict()
        if d["group"] == "own" and d["key"] in OLD_POOL:
            continue
        if d["group"] not in ("own", "plugin"):
            continue
        out.append(dict(key=d["key"], group=d["group"], cnot=int(d["cnot"]), toffoli=int(d["toffoli"]),
                        rot=int(d["rot"]), nc=int(d["nc"]), anc_total=int(d["anc_total"]),
                        T=int(d["T"]) if pd.notna(d.get("T")) else 0))
    return out


def closed_bench():
    L = _read_csv(os.path.join(B40, "candidates_long.csv"))
    A = _read_csv(os.path.join(B40, "aggregate.csv"))
    out = {}
    for a in A.itertuples(index=False):
        g = L[(L.setting_id == a.setting_id) & (L.M == a.M)]
        out[(a.setting_id, int(a.M))] = dict(
            family=a.family, pool=_pool_rows(g),
            tql={r.key: int(r.cnot) for r in g[(g.group == "own") & g.key.isin(OLD_POOL)].itertuples()},
            tql_wall=float(g[(g.group == "own") & g.key.isin(OLD_POOL)].wall_s.sum()),
            atlas_closed=int(a.atlas_cnot), atlas_closed_candidate=a.atlas_candidate,
            best_published=float(a.best_published), best_published_method=a.best_published_method)
    return out


def closed_rep():
    L = _read_csv(os.path.join(REP, "candidates_long.csv"))
    I = _read_csv(os.path.join(REP, "instances_long.csv"))
    I = I[I.instance != "original"]
    out = {}
    for a in I.itertuples(index=False):
        g = L[(L.setting_id == a.setting_id) & (L.M == a.M)]
        out[(a.setting_id, int(a.M))] = dict(
            family=a.family, pool=_pool_rows(g),
            tql={r.key: int(r.cnot) for r in g[(g.group == "own") & g.key.isin(OLD_POOL)].itertuples()},
            tql_wall=float(g[(g.group == "own") & g.key.isin(OLD_POOL)].wall_s.sum()),
            atlas_closed=int(a.atlas_cnot), atlas_closed_candidate=a.atlas_candidate,
            best_published=float(a.best_published), best_published_method=a.best_published_method)
    return out


def closed_chen():
    L = _read_csv(os.path.join(CHEN, "candidates_long.csv"))
    A = _read_csv(os.path.join(CHEN, "aggregate.csv"))
    out = {}
    for a in A.itertuples(index=False):
        g = L[L.inst_id == a.inst_id]
        d = dict(family=a.source, pool=_pool_rows(g),
                 tql={r.key: int(r.cnot) for r in g[(g.group == "own") & g.key.isin(OLD_POOL)].itertuples()},
                 tql_wall=np.nan, atlas_closed=int(a.atlas_cnot), atlas_closed_candidate=a.atlas_backend,
                 best_published=np.nan, best_published_method="")
        for k in ("chen_be_tof", "chen_be_clif", "chen_be_anc", "chen_be_rot_half", "molecule", "seed"):
            d[k] = getattr(a, k)
        out[(a.inst_id, int(a.d))] = d
    return out


AND_PAIR = {4: (3, 1), 5: (3, 2), 6: (3, 3)}
C_SETS = {"c4": 4, "c5": 5, "c6": 6}


def closed_c4(c=4):
    E = _read_csv(os.path.join(B40, "candidates_long.csv"))
    A = _read_csv(os.path.join(CS, "aggregate.csv"))
    A = A[A.c == c]
    out = {}
    for a in A.itertuples(index=False):
        ac, au = AND_PAIR[c]
        f = os.path.join(CS, "raw", f"{a.setting_id}_M{a.M}_and{ac}{au}.json")
        READ.append((os.path.relpath(f, EXP), hashlib.sha256(open(f, "rb").read()).hexdigest()))
        j = json.load(open(f))
        pool = []
        for r in j["records"]:
            if r["candidate"] in OLD_POOL:
                continue
            anc_total = int(r.get("anc_total", r["anc"]))
            pool.append(dict(key=r["candidate"], group="own", cnot=int(r["cnot"]), toffoli=int(r["toffoli"]),
                             rot=int(r["rot"]), nc=int(r["rot"]) + int(r["toffoli"]), anc_total=anc_total,
                             T=int(r.get("T", 0))))
        e = E[(E.setting_id == a.setting_id) & (E.M == a.M)]
        plug = e[e.group == "plugin"]
        for r in plug.itertuples(index=False):
            pool.append(dict(key=r.key, group="plugin", cnot=int(r.cnot - (8 - c) * (r.toffoli if pd.notna(r.toffoli) else 0)),
                             toffoli=int(r.toffoli), rot=int(r.rot), nc=int(r.nc), anc_total=int(r.anc_total),
                             T=int(r.T) if pd.notna(r.T) else 0))
        out[(a.setting_id, int(a.M))] = dict(
            family=a.family, pool=pool,
            tql={r["candidate"]: int(r["cnot"]) for r in j["records"] if r["candidate"] in OLD_POOL},
            tql_wall=float(sum(r.get("wall_s", 0) for r in j["records"] if r["candidate"] in OLD_POOL)),
            atlas_closed=int(a.atlas_cnot), atlas_closed_candidate=a.own_candidate,
            best_published=float(a.best_published_mbu if c <= 5 else a.best_published_unitary),
            best_published_method=a.best_published_method_mbu if c <= 5 else a.best_published_method_unitary,
            best_published_unitary=float(a.best_published_unitary),
            best_published_method_unitary=a.best_published_method_unitary,
            best_published_mbu=float(a.best_published_mbu), best_published_method_mbu=a.best_published_method_mbu)
    return out


CLOSED = {"bench": closed_bench, "rep": closed_rep, "chen": closed_chen, "c4": lambda: closed_c4(4),
          "c5": lambda: closed_c4(5), "c6": lambda: closed_c4(6)}


# ----------------------------------------------------------------------------- configurations
def tql_options(recs, cfg):
    if cfg == "safe":
        closed = [dict(o, key=o["key"] + "@closed") for o in tql_options(recs, "none")]
        return closed + tql_options(recs, "GPF")
    g = "G" in cfg
    pool = OLD_POOL + (NEW_POOL if "P" in cfg else ())
    fl = "F" in cfg
    out = []
    for name in pool:
        r = next(x for x in recs if x["guard"] == g and x["candidate"] == name)
        v = r["flip"] if (fl and r["flip_used"]) else r["noflip"]
        out.append(dict(key=name + ("/flip" if (fl and r["flip_used"]) else ""), group="own", backend="TQL",
                        T=int(r["T"]), **{k: int(v[k]) for k in RES}))
    return out


def select(options):
    order = {"own": 0, "plugin": 1}
    best = None
    for i, o in enumerate(options):
        k = (o["cnot"], order.get(o["group"], 2), i)
        if best is None or k < best[0]:
            best = (k, o)
    return best[1]


def analyse_instance(set_, key, j, cl):
    recs = j["records"]
    row = dict(set=set_, instance_id=key[0], family=cl["family"], n=int(j["n"]), M=int(j["M"]),
               best_published=cl["best_published"], best_published_method=cl["best_published_method"],
               atlas_closed=cl["atlas_closed"], atlas_closed_candidate=cl["atlas_closed_candidate"])
    # baseline reproduction: unguarded, unflipped old candidates == closed records
    rep_ok = all(next(x for x in recs if not x["guard"] and x["candidate"] == k)["cnot_noflip"] == v
                 for k, v in cl["tql"].items()) and len(cl["tql"]) == 4
    row["baseline_reproduced"] = bool(rep_ok)
    for cfg in CONFIGS:
        opts = tql_options(recs, cfg)
        tb = select(opts)
        a = select(opts + cl["pool"])
        row[f"tql_best_{cfg}"] = tb["cnot"]
        row[f"tql_best_candidate_{cfg}"] = tb["key"]
        row[f"atlas_cnot_{cfg}"] = a["cnot"]
        row[f"atlas_candidate_{cfg}"] = a["key"]
        if cfg in REPORT:
            for k in ("toffoli", "rot", "nc", "anc_total", "T"):
                row[f"atlas_{k}_{cfg}"] = a[k]
        if np.isfinite(row["best_published"]):
            row[f"ratio_{cfg}"] = row["best_published"] / a["cnot"]
            row[f"outcome_{cfg}"] = outcome(row[f"ratio_{cfg}"])
    row["closed_reproduced"] = bool(row["atlas_cnot_none"] == cl["atlas_closed"])
    assert row["atlas_cnot_safe"] == min(row["atlas_cnot_none"], row["atlas_cnot_GPF"]), key
    row["safe_differs_from_GPF"] = bool(row["atlas_cnot_safe"] != row["atlas_cnot_GPF"])
    for cfg in ("GPF", "safe"):
        row[f"reduction_{cfg}"] = row["atlas_cnot_none"] / row[f"atlas_cnot_{cfg}"]
        row[f"tql_reduction_{cfg}"] = row["tql_best_none"] / row[f"tql_best_{cfg}"]
    for cfg in CONFIGS[1:]:
        row[f"gain_{cfg}"] = 1 - row[f"atlas_cnot_{cfg}"] / row["atlas_cnot_none"]
    if set_ in C_SETS:
        row["c"] = C_SETS[set_]
        row["comparison_class"] = "measurement-based" if C_SETS[set_] <= 5 else "unitary"
        for tag in ("unitary", "mbu"):
            row[f"best_published_{tag}"] = cl[f"best_published_{tag}"]
            for cfg in REPORT:
                row[f"ratio_{tag}_{cfg}"] = cl[f"best_published_{tag}"] / row[f"atlas_cnot_{cfg}"]
                row[f"outcome_{tag}_{cfg}"] = outcome(row[f"ratio_{tag}_{cfg}"])
        mb = j.get("mbu", [])
        row["mbu_min_fid"] = min((m["mbu_min_fid"] for m in mb), default=np.nan)
        row["mbu_circuits"] = len(mb)
    if set_ == "chen":
        for k in ("chen_be_tof", "chen_be_clif", "chen_be_anc", "chen_be_rot_half", "molecule", "seed"):
            row[k] = cl[k]
        if pd.notna(cl["chen_be_tof"]):
            for cfg in REPORT:
                row[f"atlas_tof_le_chen_{cfg}"] = bool(row[f"atlas_toffoli_{cfg}"] <= cl["chen_be_tof"])
                row[f"atlas_over_chen_clif_{cfg}"] = row[f"atlas_cnot_{cfg}"] / cl["chen_be_clif"]
                row[f"atlas_rot_le_chen_half_{cfg}"] = bool(row[f"atlas_rot_{cfg}"] <= cl["chen_be_rot_half"])
    # guarded rule bookkeeping
    g1 = [x for x in recs if x["guard"]]
    g0 = [x for x in recs if not x["guard"]]
    row["n_tau_max_guarded"] = max(x["noflip"]["n_tau"] for x in g1)
    row["tof_and_max_unguarded"] = max(x["noflip"]["tof_and"] for x in g0)
    diag = j.get("diag_guarded_on_unguarded_supports", {})
    worse = [k for k, v in diag.items()
             if next(x for x in g1 if x["candidate"] == k)["cnot_noflip"] > v]
    row["guarded_search_worse_than_guarded_old_endpoint"] = ";".join(worse)
    row["min_fid"] = float(min(min(x["fid_noflip"], x["fid_flip"]) for x in recs))
    row["synth"] = j.get("echelon", {}).get("synth")
    row["synth_cnots"] = j.get("echelon", {}).get("synth_cnots")
    row["rank"] = j.get("rank", {}).get("rank")
    row["wall_job_s"] = j["wallclock_seconds"]
    row["wall_tql_new_s"] = float(sum(x["wall_s"] for x in g1))
    row["wall_tql_closed_s"] = cl["tql_wall"]
    return row


def long_records(jobs):
    rows = []
    for (s, inst, M), j in jobs.items():
        for r in j["records"]:
            d = dict(set=s, instance_id=inst, M=M, n=j["n"])
            for k, v in r.items():
                if k in ("noflip", "flip", "synth_all", "transform"):
                    continue
                d[k] = v
            for k in ("toffoli", "anc_total", "n_tau", "tof_and", "tof_none"):
                d[f"{k}_noflip"] = r["noflip"][k]
                d[f"{k}_flip"] = r["flip"][k]
            d["transform_len"] = len(r["transform"])
            rows.append(d)
    return pd.DataFrame(rows)


def summarise(A):
    S = {}
    for s, g in A.groupby("set"):
        d = dict(n=int(len(g)), baseline_reproduced=int(g.baseline_reproduced.sum()),
                 closed_reproduced=int(g.closed_reproduced.sum()), min_fid=float(g.min_fid.min()))
        fams = [("All", g)] + list(g.groupby("family"))
        for fam, sub in fams:
            e = {}
            for cfg in CONFIGS:
                c = sub[f"atlas_cnot_{cfg}"] / sub["atlas_cnot_none"]
                e[cfg] = dict(atlas_over_old_gm=gm(c), atlas_over_old_min=float(c.min()),
                              n_lower=int((c < 1).sum()), n_higher=int((c > 1).sum()),
                              tql_over_old_gm=gm(sub[f"tql_best_{cfg}"] / sub["tql_best_none"]),
                              tql_over_old_min=float((sub[f"tql_best_{cfg}"] / sub["tql_best_none"]).min()))
                if f"outcome_{cfg}" in sub and sub[f"outcome_{cfg}"].notna().any():
                    e[cfg]["wtl"] = wtl(sub[f"outcome_{cfg}"])
                    e[cfg]["ratio_gm"] = gm(sub[f"ratio_{cfg}"])
                    e[cfg]["ratio_min"] = float(sub[f"ratio_{cfg}"].min())
                    e[cfg]["ratio_max"] = float(sub[f"ratio_{cfg}"].max())
            for cfg in ("GPF", "safe"):
                e[f"outcome_changes_none_to_{cfg}"] = (
                    [f"{r.instance_id}/M{r.M}: {r.outcome_none}->{getattr(r, 'outcome_' + cfg)}"
                     for r in sub.itertuples()
                     if isinstance(getattr(r, "outcome_none", None), str)
                     and getattr(r, "outcome_none", None) != getattr(r, f"outcome_{cfg}", None)]
                    if "outcome_none" in sub else [])
                e[f"selected_{cfg}"] = sub[f"atlas_candidate_{cfg}"].value_counts().to_dict()
                e[f"tql_selected_{cfg}"] = sub[f"tql_best_candidate_{cfg}"].value_counts().to_dict()
            e["selected_none"] = sub.atlas_candidate_none.value_counts().to_dict()
            e["GPF_above_closed"] = [f"{r.instance_id}/M{r.M}: {r.atlas_cnot_none}->{r.atlas_cnot_GPF}"
                                     for r in sub.itertuples() if r.atlas_cnot_GPF > r.atlas_cnot_none]
            d[fam] = e
        d["n_tau_max"] = int(g.n_tau_max_guarded.max())
        d["guarded_search_worse"] = [f"{r.instance_id}/M{r.M}:{r.guarded_search_worse_than_guarded_old_endpoint}"
                                     for r in g.itertuples() if r.guarded_search_worse_than_guarded_old_endpoint]
        d["wall_tql_new_h"] = float(g.wall_tql_new_s.sum() / 3600)
        d["wall_tql_closed_h"] = float(np.nansum(g.wall_tql_closed_s) / 3600)
        d["wall_jobs_h"] = float(g.wall_job_s.sum() / 3600)
        if s == "chen" and "atlas_tof_le_chen_none" in g:
            p = g[g.chen_be_tof.notna()]
            for cfg in REPORT:
                d[f"chen_{cfg}"] = dict(n=int(len(p)), tof_le=int(p[f"atlas_tof_le_chen_{cfg}"].sum()),
                                        cnot_over_clif=[float(p[f"atlas_over_chen_clif_{cfg}"].min()),
                                                        float(p[f"atlas_over_chen_clif_{cfg}"].max())],
                                        rot_le_half=int(p[f"atlas_rot_le_chen_half_{cfg}"].sum()),
                                        anc=[int(p[f"atlas_anc_total_{cfg}"].min()), int(p[f"atlas_anc_total_{cfg}"].max())])
        if s in C_SETS:
            for tag in ("unitary", "mbu"):
                for cfg in REPORT:
                    d[f"wtl_{tag}_{cfg}"] = wtl(g[f"outcome_{tag}_{cfg}"])
                    d[f"ratio_gm_{tag}_{cfg}"] = gm(g[f"ratio_{tag}_{cfg}"])
                    for fam, sub in g.groupby("family"):
                        d[f"wtl_{tag}_{cfg}_{fam}"] = wtl(sub[f"outcome_{tag}_{cfg}"])
                        d[f"ratio_gm_{tag}_{cfg}_{fam}"] = gm(sub[f"ratio_{tag}_{cfg}"])
            d["mbu_min_fid"] = float(g.mbu_min_fid.min()) if g.mbu_min_fid.notna().any() else None
        S[s] = d
    return S


def main():
    jobs, status = load_new()
    status.to_csv(os.path.join(ROOT, "results", "job_status.csv"), index=False)
    rows = []
    for s in ("bench", "chen", "rep", "c4", "c5", "c6"):
        keys = [k for k in jobs if k[0] == s]
        if not keys:
            continue
        cl = CLOSED[s]()
        for (_, inst, M) in sorted(keys):
            rows.append(analyse_instance(s, (inst, M), jobs[(s, inst, M)], cl[(inst, M)]))
    A = pd.DataFrame(rows)
    A.to_csv(os.path.join(ROOT, "results", "aggregate.csv"), index=False)
    long_records(jobs).to_csv(os.path.join(ROOT, "results", "candidates_long.csv"), index=False)
    S = summarise(A)
    S["jobs"] = status.status.value_counts().to_dict()
    S["closed_files_read"] = dict(READ)
    json.dump(S, open(os.path.join(ROOT, "results", "aggregate.json"), "w"), indent=1, default=str)
    bad = A[~A.baseline_reproduced | ~A.closed_reproduced]
    viz = {"figures": [
        {"title": "ATLAS CNOT, closed / v2 (benchmark settings)", "plot_type": "bar", "x_axis": "instance_id",
         "y_axis": "reduction_safe", "z_axis": None, "series": "M", "filters": {"set": "bench"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "Best published / ATLAS v2 (benchmark settings)", "plot_type": "bar", "x_axis": "instance_id",
         "y_axis": "ratio_safe", "z_axis": None, "series": "M", "filters": {"set": "bench"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "Best published / closed ATLAS (benchmark settings)", "plot_type": "bar", "x_axis": "instance_id",
         "y_axis": "ratio_none", "z_axis": None, "series": "M", "filters": {"set": "bench"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "Gain of the extended pool alone vs M", "plot_type": "scatter", "x_axis": "M", "y_axis": "gain_P",
         "z_axis": None, "series": "family", "filters": {"set": "bench"}, "log_scale_x": True, "log_scale_y": False},
        {"title": "Gain of the guarded rule alone vs M", "plot_type": "scatter", "x_axis": "M", "y_axis": "gain_G",
         "z_axis": None, "series": "family", "filters": {"set": "bench"}, "log_scale_x": True, "log_scale_y": False},
        {"title": "Gain of the mask flip alone vs M", "plot_type": "scatter", "x_axis": "M", "y_axis": "gain_F",
         "z_axis": None, "series": "family", "filters": {"set": "bench"}, "log_scale_x": True, "log_scale_y": False},
        {"title": "ATLAS CNOT, closed / v2 (Chen et al. instances)", "plot_type": "scatter", "x_axis": "n",
         "y_axis": "reduction_safe", "z_axis": None, "series": "family", "filters": {"set": "chen"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "ATLAS CNOT, closed / v2 (random replicates)", "plot_type": "scatter", "x_axis": "M",
         "y_axis": "reduction_safe", "z_axis": None, "series": "n", "filters": {"set": "rep"},
         "log_scale_x": True, "log_scale_y": False},
        {"title": "Best published / closed ATLAS at AND cost 4 (measurement-based class)", "plot_type": "bar",
         "x_axis": "instance_id", "y_axis": "ratio_none", "z_axis": None, "series": "M", "filters": {"set": "c4"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "Best published / ATLAS v2 at AND cost 4 (measurement-based class)", "plot_type": "bar",
         "x_axis": "instance_id", "y_axis": "ratio_safe", "z_axis": None, "series": "M", "filters": {"set": "c4"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "Best published / ATLAS v2 at AND cost 5 (measurement-based class)", "plot_type": "bar",
         "x_axis": "instance_id", "y_axis": "ratio_safe", "z_axis": None, "series": "M", "filters": {"set": "c5"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "Best published / ATLAS v2 at AND cost 6 (unitary class)", "plot_type": "bar",
         "x_axis": "instance_id", "y_axis": "ratio_safe", "z_axis": None, "series": "M", "filters": {"set": "c6"},
         "log_scale_x": False, "log_scale_y": False},
        {"title": "ATLAS CNOT, closed / v2-unsafe (three changes without the closed pool, AND cost 4)",
         "plot_type": "bar", "x_axis": "instance_id", "y_axis": "reduction_GPF", "z_axis": None, "series": "M",
         "filters": {"set": "c4"}, "log_scale_x": False, "log_scale_y": False},
    ]}
    sets = set(A.set)
    viz["figures"] = [f for f in viz["figures"] if f["filters"].get("set") in sets]
    json.dump(viz, open(os.path.join(ROOT, "results", "viz_schema.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in S.items() if k != "closed_files_read"}, indent=1, default=str)[:12000])
    if len(bad):
        print("REPRODUCTION FAILURES:\n", bad[["set", "instance_id", "M", "atlas_cnot_none", "atlas_closed",
                                              "baseline_reproduced"]].to_string())
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

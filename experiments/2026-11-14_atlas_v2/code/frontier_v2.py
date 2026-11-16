"""Frontier, ancilla budgets and non-Clifford criterion for ATLAS v2 (analysis only, no new jobs).

Same definitions as 2026-11-13_benchmark40/code/analysis.py (lines 90-184) and, for the Chen budget,
2026-11-13_chen_instances/code/analysis.py (lines 93-99):
  pool        = own candidates + plug-in candidates (published methods are not ATLAS candidates);
                anc_total = qubits beyond the n data qubits, flag qubit counted, TQ-L counted as anc - 1
  Pareto set  = non-dominated candidates in (cnot, nc, anc_total)
  budget B    = cheapest candidate with anc_total <= B; penalty = its CNOT / unconstrained optimum - 1;
                B in {0, 2, 4, 8, 9, 40}; mean over the feasible settings, feasible counts reported
  nC criterion= candidate with the fewest non-Clifford gates (ties: fewer CNOTs) against the
                CNOT-optimal one: differs?, relative nC saving, relative CNOT cost
  Chen budget = B = ancilla count of Chen et al.'s binary-encoding method, per published instance
Closed pool: the closed experiment's candidates_long.csv rows (group own or plugin).
v2 pool    : the closed pool plus the six TQ-L candidates of the G+P+F configuration (guarded rule,
             extended pool, mask flip where it is cheaper) from results/raw/, i.e. exactly the TQ-L
             options the safe ATLAS v2 selection draws from (analysis.py, config "safe"). Its CNOT
             optimum equals atlas_cnot_safe (asserted).

Writes results/frontier_v2.csv (one row per benchmark setting x pool), results/chen_budget_v2.csv,
results/frontier_v2.json (summary), figures/2026-11-14_atlas_v2_frontier.pdf/png and its entry in
figures/figure_manifest.json.
"""
from __future__ import annotations

import json
import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scienceplots  # noqa: F401
from cycler import cycler
from matplotlib.ticker import NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analysis as AN  # noqa: E402

ROOT = AN.ROOT
EID = "2026-11-14_atlas_v2"
BUDGETS = [0, 2, 4, 8, 9, 40]
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]
MARK = ["o", "s", "^", "D", "v", "P", "*", "X"]
COLS = ["key", "group", "cnot", "toffoli", "rot", "nc", "anc_total"]


def pareto(df, cols=("cnot", "nc", "anc_total")):          # = benchmark40 analysis.pareto
    pts = df[list(cols)].to_numpy(dtype=float)
    keep = []
    for p in pts:
        dom = np.all(pts <= p, axis=1) & np.any(pts < p, axis=1)
        keep.append(not dom.any())
    return df[np.array(keep)]


def closed_long(path):
    L = AN._read_csv(path)
    L = L[L.group.isin(["own", "plugin"])].copy()
    return L


def v2_rows(j):
    """The six G+P+F TQ-L options of one raw record, tagged /v2."""
    out = []
    for o in AN.tql_options(j["records"], "GPF"):
        out.append(dict(key=o["key"] + "/v2", group="own", cnot=o["cnot"], toffoli=o["toffoli"], rot=o["rot"],
                        nc=o["nc"], anc_total=o["anc_total"]))
    return pd.DataFrame(out)


def pool_stats(pool, tag):
    pool = pool.reset_index(drop=True)
    srt = pool.assign(o=(pool.group != "own").astype(int)).sort_values(["cnot", "o"], kind="stable")
    a = srt.iloc[0]
    c0 = int(a.cnot)
    row = {f"{tag}_cnot": c0, f"{tag}_candidate": a.key, f"{tag}_nc": int(a.nc), f"{tag}_anc_total": int(a.anc_total),
           f"{tag}_pool_size": int(len(pool))}
    for B in BUDGETS:
        f = pool[pool.anc_total <= B]
        row[f"{tag}_budget{B}_cnot"] = int(f.cnot.min()) if len(f) else np.nan
        row[f"{tag}_budget{B}_backend"] = f.sort_values("cnot", kind="stable").iloc[0].key if len(f) else ""
        row[f"{tag}_budget{B}_penalty"] = (f.cnot.min() / c0 - 1) if len(f) else np.nan
    nb = pool.sort_values(["nc", "cnot"], kind="stable").iloc[0]
    row.update({f"{tag}_ncopt_candidate": nb.key, f"{tag}_ncopt_nc": int(nb.nc), f"{tag}_ncopt_cnot": int(nb.cnot),
                f"{tag}_ncopt_anc_total": int(nb.anc_total), f"{tag}_ncopt_dnc": nb.nc / a.nc - 1,
                f"{tag}_ncopt_dcnot": nb.cnot / c0 - 1, f"{tag}_ncopt_differs": bool(nb.key != a.key)})
    fr = pareto(pool)
    row[f"{tag}_frontier_size"] = int(len(fr))
    row[f"{tag}_frontier_candidates"] = ";".join(sorted(set(fr.key)))
    row[f"{tag}_frontier_v2_members"] = int(fr.key.str.endswith("/v2").sum())
    return row


def summary(F, tag, fam):
    s = F if fam == "All" else F[F.family == fam]
    d = dict(n=int(len(s)))
    for B in BUDGETS:
        col = s[f"{tag}_budget{B}_penalty"]
        d[f"budget{B}"] = dict(feasible=int(col.notna().sum()), mean_penalty=float(col.mean()) if col.notna().any() else None,
                               max_penalty=float(col.max()) if col.notna().any() else None,
                               mean_cnot_feasible=float(s.loc[col.notna(), f"{tag}_budget{B}_cnot"].mean()) if col.notna().any() else None)
    dif = s[s[f"{tag}_ncopt_differs"]]
    # means over all settings of the family (0 where the two candidates coincide), as in benchmark40
    d["ncopt"] = dict(differs=int(len(dif)),
                      mean_nc_saving=float(-s[f"{tag}_ncopt_dnc"].mean()),
                      max_nc_saving=float(-s[f"{tag}_ncopt_dnc"].min()),
                      mean_cnot_cost=float(s[f"{tag}_ncopt_dcnot"].mean()),
                      max_cnot_cost=float(s[f"{tag}_ncopt_dcnot"].max()),
                      mean_nc_saving_where_differs=float(-dif[f"{tag}_ncopt_dnc"].mean()) if len(dif) else 0.0,
                      mean_cnot_cost_where_differs=float(dif[f"{tag}_ncopt_dcnot"].mean()) if len(dif) else 0.0)
    fs = s[f"{tag}_frontier_size"]
    d["frontier"] = dict(min=int(fs.min()), max=int(fs.max()), mean=float(fs.mean()))
    d["unconstrained_anc_total"] = [int(s[f"{tag}_anc_total"].min()), int(s[f"{tag}_anc_total"].max())]
    return d


def bench():
    L = closed_long(os.path.join(AN.B40, "candidates_long.csv"))
    B40A = AN._read_csv(os.path.join(AN.B40, "aggregate.csv"))
    A = pd.read_csv(os.path.join(ROOT, "results", "aggregate.csv"))
    A = A[A.set == "bench"]
    jobs, _ = AN.load_new()
    rows, pools = [], {}
    for r in A.itertuples(index=False):
        sid, M = r.instance_id, int(r.M)
        closed = L[(L.setting_id == sid) & (L.M == M)][COLS]
        v2 = pd.concat([closed, v2_rows(jobs[("bench", sid, M)])], ignore_index=True)
        row = dict(setting_id=sid, family=r.family, n=int(r.n), M=M)
        row.update(pool_stats(closed, "closed"))
        row.update(pool_stats(v2, "v2"))
        assert row["closed_cnot"] == r.atlas_cnot_none, (sid, M)
        assert row["v2_cnot"] == r.atlas_cnot_safe, (sid, M, row["v2_cnot"], r.atlas_cnot_safe)
        b = B40A[(B40A.setting_id == sid) & (B40A.M == M)].iloc[0]           # closed definitions reproduce benchmark40
        assert row["closed_frontier_size"] == b.frontier_size, (sid, M)
        for Bd in BUDGETS:
            x, y = row[f"closed_budget{Bd}_cnot"], b[f"budget{Bd}_cnot"]
            assert (pd.isna(x) and pd.isna(y)) or x == y, (sid, M, Bd)
        assert row["closed_ncopt_cnot"] == b.ncopt_cnot and row["closed_ncopt_nc"] == b.ncopt_nc, (sid, M)
        rows.append(row)
        pools[(sid, M)] = (closed, v2)
    F = pd.DataFrame(rows)
    return F, pools


def chen():
    L = closed_long(os.path.join(AN.CHEN, "candidates_long.csv"))
    CA = AN._read_csv(os.path.join(AN.CHEN, "aggregate.csv"))
    jobs, _ = AN.load_new()
    rows = []
    for a in CA[CA.chen_be_anc.notna()].itertuples(index=False):
        closed = L[L.inst_id == a.inst_id][COLS]
        v2 = pd.concat([closed, v2_rows(jobs[("chen", a.inst_id, int(a.d))])], ignore_index=True)
        B = int(a.chen_be_anc)
        row = dict(inst_id=a.inst_id, source=a.source, n=int(a.n), d=int(a.d), chen_be_anc=B)
        for tag, pool in (("closed", closed), ("v2", v2)):
            srt = pool.assign(o=(pool.group != "own").astype(int)).sort_values(["cnot", "o"], kind="stable")
            c0 = int(srt.iloc[0].cnot)
            f = pool[pool.anc_total <= B]
            bb = f.sort_values("cnot", kind="stable").iloc[0] if len(f) else None
            row.update({f"{tag}_cnot": c0,
                        f"{tag}_budget_cnot": int(bb.cnot) if bb is not None else np.nan,
                        f"{tag}_budget_backend": bb.key if bb is not None else "",
                        f"{tag}_budget_anc": int(bb.anc_total) if bb is not None else np.nan,
                        f"{tag}_budget_factor": (bb.cnot / c0) if bb is not None else np.nan})
        assert row["closed_cnot"] == a.atlas_cnot, a.inst_id
        if pd.notna(a.budget_cnot):
            assert row["closed_budget_cnot"] == a.budget_cnot, a.inst_id
        rows.append(row)
    C = pd.DataFrame(rows)
    d = {}
    for tag in ("closed", "v2"):
        fct = C[f"{tag}_budget_factor"]
        d[tag] = dict(n=int(len(C)), feasible=int(fct.notna().sum()), equal_unconstrained=int((fct == 1).sum()),
                      mean_factor=float(fct.mean()), max_factor=float(fct.max()),
                      max_at=C.loc[fct.idxmax(), "inst_id"])
    d["v2_budget_cnot_below_closed_budget"] = int((C.v2_budget_cnot < C.closed_budget_cnot).sum())
    d["v2_budget_cnot_min_ratio_to_closed"] = float((C.v2_budget_cnot / C.closed_budget_cnot).min())
    return C, d


# ----------------------------------------------------------------------------- figure
plt.style.use(["science", "no-latex"])
matplotlib.rcParams.update({
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
    "axes.prop_cycle": cycler(color=OKABE), "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
})
SHORT = {"TQL": "tree", "TQ": "tree", "CVOP": "CVO-P", "CVOXOR": "CVO", "rw": "RW", "gh": "GH", "qw": "QW",
         "vtm": "VTM", "limtdd": "LimTDD", "sgr": "SGR", "mgr": "MGR", "pgr": "PGR"}


def fam_of(k):                                   # = benchmark40 figures.FAMILY_OF_CAND, plus "tree v2"
    if k.endswith("/v2"):
        return "tree v2"
    return ("tree" if k.startswith(("TQL", "TQ")) else "CVO-P" if k.startswith("CVOP") else
            "CVO+XOR" if k.startswith("CVOXOR") else SHORT.get(k.rstrip("0").replace("+w", ""), k))


def figure(F, pools):
    sel = [("hub20", 256), ("hub60", 1024), ("rand32", 64), ("rand60", 1024)]   # benchmark40's panels
    fams = ["tree v2", "tree", "CVO-P", "CVO+XOR", "RW", "GH", "QW", "VTM", "LimTDD", "SGR", "MGR", "PGR"]
    colors = {"tree v2": "#000000", "tree": "#777777", "CVO-P": OKABE[1], "CVO+XOR": OKABE[2], "RW": OKABE[3],
              "GH": OKABE[4], "QW": OKABE[5], "VTM": OKABE[6], "LimTDD": OKABE[7],
              "SGR": "#BBBBBB", "MGR": "#BBBBBB", "PGR": "#BBBBBB"}
    marks = dict(zip(fams, ["D", "o", "s", "^", "D", "v", "P", "*", "X", "<", ">", "h"]))
    fig = plt.figure(figsize=(7.06, 4.6))
    gs = fig.add_gridspec(2, 4, hspace=0.75, wspace=0.55)
    for i, (sid, M) in enumerate(sel):
        ax = fig.add_subplot(gs[0, i])
        g = pools[(sid, M)][1].copy()
        g["fam"] = g.key.map(fam_of)
        fr = pareto(g)
        for f in fams:
            gg = g[g.fam == f]
            if not len(gg):
                continue
            onf = gg.index.isin(fr.index)
            ax.scatter(gg.cnot[onf], gg.nc[onf], marker=marks[f], color=colors[f], s=14, zorder=3)
            ax.scatter(gg.cnot[~onf], gg.nc[~onf], marker=marks[f], facecolors="none", edgecolors=colors[f], s=14,
                       zorder=2, linewidths=0.7)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("CNOT")
        ax.set_ylabel("non-Clifford")
        ax.set_title(f"({'abcd'[i]}) {sid.replace('hub', 'Hubbard n=').replace('rand', 'random n=')}, M={M}",
                     fontsize=7, loc="left")
    h = [plt.Line2D([], [], marker=marks[f], color=colors[f], linestyle="none", markersize=4) for f in fams]
    fig.legend(h, fams, loc="center", bbox_to_anchor=(0.5, 0.49), ncol=12, frameon=False, fontsize=6,
               handletextpad=0.2, columnspacing=0.8)
    budgets = [0, 2, 4, 8, 9]
    for j, fam in enumerate(("Hubbard", "Random")):
        ax = fig.add_subplot(gs[1, 2 * j:2 * j + 2])
        sub = F[F.family == fam]
        for k, M in enumerate(sorted(sub.M.unique())):
            s = sub[sub.M == M]
            for tag, ls, mfc in (("v2", "-", None), ("closed", ":", "none")):
                ys = [100 * s[f"{tag}_budget{B}_penalty"].mean() if s[f"{tag}_budget{B}_penalty"].notna().all() else np.nan
                      for B in budgets]
                ax.plot(budgets, ys, ls=ls, marker=MARK[k], color=OKABE[k + 1], mfc=mfc, ms=3.5,
                        label=f"M={M}" if tag == "v2" else None)
        ax.plot([], [], ls="-", color="0.3", label="ATLAS v2")
        ax.plot([], [], ls=":", color="0.3", label="closed ATLAS")
        ax.set_xlabel(r"ancilla budget $a_{\max}$")
        ax.set_ylabel("mean CNOT penalty (%)")
        ax.set_title(f"({'ef'[j]}) {fam}", fontsize=8, loc="left")
        ax.legend(frameon=False, fontsize=6, ncol=2)
    out = os.path.join(ROOT, "figures", f"{EID}_frontier")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=200)
    plt.close(fig)
    mpath = os.path.join(ROOT, "figures", "figure_manifest.json")
    man = json.load(open(mpath)) if os.path.exists(mpath) else {}
    man["frontier"] = {
        "file": f"figures/{EID}_frontier.pdf",
        "panels": [f"({'abcd'[i]}) ATLAS v2 pool of setting {s} M={m}" for i, (s, m) in enumerate(sel)] +
                  ["(e) Hubbard: mean CNOT penalty vs ancilla budget, ATLAS v2 and closed ATLAS", "(f) random: same"],
        "elements": [
            {"artist": "scatter, filled markers", "encodes": "candidates of the ATLAS v2 pool on the CNOT x non-Clifford x ancilla Pareto frontier (ancilla = qubits beyond the n data qubits, anc_total)", "visual": "colour + marker per backend family", "panel": "(a)-(d)"},
            {"artist": "scatter, open markers", "encodes": "dominated candidates", "visual": "same colour/marker, unfilled", "panel": "(a)-(d)"},
            {"artist": "shared legend row", "encodes": "backend family: tree v2 = the six TQ-L candidates with the three changes (guarded rule, extended pre-transform pool, mask flip); tree = the closed TQ-L and TQ candidates; CVO-P, CVO+XOR; plug-ins RW, GH, QW, VTM, LimTDD, SGR, MGR, PGR with their untransformed and transformed runs", "visual": "tree v2 black diamond, tree grey circle, CVO-P orange square, CVO+XOR sky-blue triangle, RW green diamond, GH yellow triangle-down, QW blue plus, VTM vermillion star, LimTDD pink x; SGR, MGR, PGR light grey < > h", "panel": "(a)-(d)"},
            {"artist": "solid lines with filled markers, one per M", "encodes": "ATLAS v2: mean over the settings of a family of (cheapest v2-pool candidate with anc_total <= a_max) / (unconstrained v2 optimum) - 1; point omitted if some setting has no feasible candidate", "visual": "orange/sky/green/yellow per M = 16/64/256/1024, markers o s ^ D", "panel": "(e),(f)"},
            {"artist": "dotted lines with open markers, one per M", "encodes": "same quantity for the closed ATLAS pool and its own optimum (benchmark40's curve)", "visual": "same colours and markers, unfilled", "panel": "(e),(f)"}],
        "colorbars": [],
        "axes": {"x": "(a-d) CNOT count, log; (e,f) a_max", "y": "(a-d) non-Clifford count (rotations + ANDs), log; (e,f) penalty in percent"},
        "params": {"budgets": budgets, "ancilla_convention": "anc_total (flag qubit counted, TQ-L anc - 1)",
                   "settings": [f"{s}/M{m}" for s, m in sel]},
    }
    json.dump(man, open(mpath, "w"), indent=1)


def main():
    F, pools = bench()
    F.to_csv(os.path.join(ROOT, "results", "frontier_v2.csv"), index=False)
    C, dchen = chen()
    C.to_csv(os.path.join(ROOT, "results", "chen_budget_v2.csv"), index=False)
    S = {"bench": {fam: {tag: summary(F, tag, fam) for tag in ("closed", "v2")} for fam in ("Hubbard", "Random", "All")},
         "chen_budget": dchen, "closed_files_read": dict(AN.READ)}
    S["bench"]["v2_frontier_contains_v2_tree"] = int((F.v2_frontier_v2_members > 0).sum())
    for B in BUDGETS:
        m = F[f"closed_budget{B}_cnot"].notna()
        S["bench"][f"budget{B}_v2_cnot_below_closed"] = int((F.loc[m, f"v2_budget{B}_cnot"] < F.loc[m, f"closed_budget{B}_cnot"]).sum())
        S["bench"][f"budget{B}_newly_feasible"] = int((F[f"v2_budget{B}_cnot"].notna() & ~m).sum())
    json.dump(S, open(os.path.join(ROOT, "results", "frontier_v2.json"), "w"), indent=1, default=str)
    figure(F, pools)
    print(json.dumps({k: v for k, v in S.items() if k != "closed_files_read"}, indent=1, default=str))


if __name__ == "__main__":
    main()

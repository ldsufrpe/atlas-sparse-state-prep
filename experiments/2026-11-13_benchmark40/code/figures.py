"""Manuscript figures for 2026-11-13_benchmark40 (APS two-column sizes, Okabe-Ito palette).

  figures/2026-11-13_benchmark40_ratio_map.pdf   (a,b) ratio best published / ATLAS per (n, M),
                                                  (c) W/T/L per ablation stage, (d) selected backend
  figures/2026-11-13_benchmark40_frontier.pdf    (a-d) candidates in the CNOT x nC plane for four
                                                  settings, (e,f) mean CNOT penalty under a_max
Writes figures/figure_manifest.json and results/viz_schema.json.
"""
from __future__ import annotations

import json
import os

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scienceplots  # noqa: F401
from cycler import cycler
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.ticker import NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
EID = "2026-11-13_benchmark40"
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]
MARK = ["o", "s", "^", "D", "v", "P", "*", "X"]

plt.style.use(["science", "no-latex"])
matplotlib.rcParams.update({
    "figure.figsize": (7.06, 5.29), "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
    "axes.prop_cycle": cycler(color=OKABE), "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "lines.linewidth": 1.0,
})

SHORT = {"TQL": "tree", "TQ": "tree", "CVOP": "CVO-P", "CVOXOR": "CVO", "rw": "RW", "gh": "GH", "qw": "QW",
         "vtm": "VTM", "limtdd": "LimTDD", "sgr": "SGR", "mgr": "MGR", "pgr": "PGR"}
FAMILY_OF_CAND = lambda k: ("tree" if k.startswith(("TQL", "TQ")) else  # noqa: E731
                            "CVO-P" if k.startswith("CVOP") else "CVO+XOR" if k.startswith("CVOXOR") else
                            SHORT.get(k.rstrip("0").replace("+w", ""), k))


def label_of(row):
    k = row["atlas_candidate"]
    fam = FAMILY_OF_CAND(k)
    if k.endswith("+w") and fam not in ("tree", "CVO-P", "CVO+XOR"):
        return fam + "+af"
    return fam


def ratio_map(A, manifest):
    fig = plt.figure(figsize=(7.06, 4.2))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1.0, 1.0], hspace=0.55, wspace=0.45)
    norm = TwoSlopeNorm(vcenter=1.0, vmin=min(0.9, A.ratio.min()), vmax=max(1.8, A.ratio.max()))
    for i, fam in enumerate(("Hubbard", "Random")):
        ax = fig.add_subplot(gs[i, 0])
        sub = A[A.family == fam]
        ns = sorted(sub.n.unique())
        Ms = sorted(sub.M.unique())
        Z = np.full((len(ns), len(Ms)), np.nan)
        for _, r in sub.iterrows():
            Z[ns.index(r.n), Ms.index(r.M)] = r.ratio
        im = ax.imshow(Z, cmap="RdBu", norm=norm, aspect="auto", origin="lower")
        for _, r in sub.iterrows():
            y, x = ns.index(r.n), Ms.index(r.M)
            ax.text(x, y, f"{r.ratio:.2f}\n{label_of(r)}", ha="center", va="center", fontsize=5.5)
        ax.set_xticks(range(len(Ms)), [str(m) for m in Ms])
        ax.set_yticks(range(len(ns)), [str(v) for v in ns])
        ax.set_xlabel("$M$")
        ax.set_ylabel("$n$")
        ax.set_title(f"({'ab'[i]}) {fam}", fontsize=8, loc="left")
        cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
        cb.set_label("best published / ATLAS", fontsize=7)
    # (c) ablation W/T/L
    ax = fig.add_subplot(gs[:, 1])
    stages = [("tree\nalone", "ratio_tree"), ("own\nloaders", "ratio_own"), ("ATLAS", "ratio")]
    W, T, Lo = [], [], []
    for _, col in stages:
        oc = A[col].map(lambda r: "win" if r > 1.01 else ("loss" if r < 0.99 else "tie"))
        W.append((oc == "win").sum()); T.append((oc == "tie").sum()); Lo.append((oc == "loss").sum())
    x = np.arange(len(stages))
    ax.bar(x, W, color=OKABE[3], label="win")
    ax.bar(x, T, bottom=W, color=OKABE[4], edgecolor="k", linewidth=0.4, label="tie")
    ax.bar(x, Lo, bottom=np.array(W) + np.array(T), color=OKABE[6], label="loss")
    ax.set_xticks(x, [s[0] for s in stages])
    ax.set_ylabel("settings")
    ax.set_title("(c)", fontsize=8, loc="left")
    ax.set_ylim(0, len(A) * 1.18)
    ax.legend(frameon=False, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.0), handlelength=1.0, columnspacing=0.8)
    # (d) selected backend
    ax = fig.add_subplot(gs[:, 2])
    lab = A.apply(label_of, axis=1).value_counts()
    ax.barh(range(len(lab)), lab.values, color=OKABE[5])
    ax.set_yticks(range(len(lab)), lab.index)
    ax.invert_yaxis()
    ax.set_xlabel("settings")
    ax.set_title("(d)", fontsize=8, loc="left")
    out = os.path.join(ROOT, "figures", f"{EID}_ratio_map")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=200)
    plt.close(fig)
    manifest["ratio_map"] = {
        "panels": ["(a) Hubbard settings, n x M grid", "(b) random settings, n x M grid",
                   "(c) wins/ties/losses per ablation stage", "(d) number of settings per selected backend"],
        "elements": [
            {"artist": "heatmap cells", "encodes": "CNOT ratio best published method / ATLAS", "visual": "RdBu diverging colour, centred at 1", "panel": "(a),(b)"},
            {"artist": "cell text", "encodes": "ratio (2 decimals) and the backend selected by ATLAS (tree, CVO-P, CVO+XOR, X+af = published loader X with the affine transform)", "visual": "black text, 5.5 pt", "panel": "(a),(b)"},
            {"artist": "stacked bars", "encodes": "number of settings won (>1.01), tied (0.99-1.01), lost (<0.99) vs best published, for three pools: the untransformed tree loaders alone, the own loaders (tree and CVO, with and without the transform), and ATLAS (own loaders plus the eight plug-ins)", "visual": "green win, yellow tie (black edge), vermillion loss; legend row above the bars", "panel": "(c)"},
            {"artist": "horizontal bars", "encodes": "count of settings in which each backend is selected (CNOT criterion, no ancilla budget)", "visual": "blue", "panel": "(d)"}],
        "colorbars": [{"label": "best published / ATLAS", "range": f"{norm.vmin:.2f}..{norm.vmax:.2f}", "cmap": "RdBu (TwoSlopeNorm, centre 1)", "shared": True}],
        "axes": {"x": "(a,b) M; (c) ablation stage; (d) settings", "y": "(a,b) n; (c) settings; (d) backend"},
        "params": {"tie_band": "+-1%", "published_methods": 15, "settings": int(len(A))},
    }


def frontier(L, A, manifest):
    sel = [("hub20", 256), ("hub60", 1024), ("rand32", 64), ("rand60", 1024)]
    fig = plt.figure(figsize=(7.06, 4.6))
    gs = fig.add_gridspec(2, 4, hspace=0.75, wspace=0.55)
    fams = ["tree", "CVO-P", "CVO+XOR", "RW", "GH", "QW", "VTM", "LimTDD", "SGR", "MGR", "PGR"]
    colors = {f: OKABE[i] for i, f in enumerate(fams[:8])}
    colors.update({"SGR": "#999999", "MGR": "#999999", "PGR": "#999999"})  # Grover-Rudolph family: grey
    marks = dict(zip(fams, ["o", "s", "^", "D", "v", "P", "*", "X", "<", ">", "h"]))
    pool = L[L.group.isin(["own", "plugin"])].copy()
    pool["fam"] = pool.key.map(FAMILY_OF_CAND)
    from analysis import pareto
    for i, (sid, M) in enumerate(sel):
        ax = fig.add_subplot(gs[0, i])
        g = pool[(pool.setting_id == sid) & (pool.M == M)]
        if not len(g):
            continue
        fr = pareto(g)
        for f in fams:
            gg = g[g.fam == f]
            if not len(gg):
                continue
            onf = gg.index.isin(fr.index)
            ax.scatter(gg.cnot[onf], gg.nc[onf], marker=marks[f], color=colors[f], s=14, label=f, zorder=3)
            ax.scatter(gg.cnot[~onf], gg.nc[~onf], marker=marks[f], facecolors="none", edgecolors=colors[f], s=14, zorder=2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xlabel("CNOT")
        ax.set_ylabel("non-Clifford")
        ax.set_title(f"({'abcd'[i]}) {sid.replace('hub', 'Hubbard n=').replace('rand', 'random n=')}, M={M}", fontsize=7, loc="left")
    h, lab = [], []
    for f in fams:
        h.append(plt.Line2D([], [], marker=marks[f], color=colors[f], linestyle="none", markersize=4))
        lab.append(f)
    fig.legend(h, lab, loc="center", bbox_to_anchor=(0.5, 0.49), ncol=11, frameon=False, fontsize=6,
               handletextpad=0.2, columnspacing=0.9)
    budgets = [0, 2, 4, 8, 9]
    for j, fam in enumerate(("Hubbard", "Random")):
        ax = fig.add_subplot(gs[1, 2 * j:2 * j + 2])
        sub = A[A.family == fam]
        for k, M in enumerate(sorted(sub.M.unique())):
            s = sub[sub.M == M]
            ys = []
            for B in budgets:
                col = s[f"budget{B}_penalty"]
                ys.append(100 * col.mean() if col.notna().all() else np.nan)
            ax.plot(budgets, ys, marker=MARK[k], color=OKABE[k + 1], label=f"M={M}")
        ax.set_xlabel(r"ancilla budget $a_{\max}$")
        ax.set_ylabel("mean CNOT penalty (%)")
        ax.set_title(f"({'ef'[j]}) {fam}", fontsize=8, loc="left")
        ax.legend(frameon=False, fontsize=6)
    out = os.path.join(ROOT, "figures", f"{EID}_frontier")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=200)
    plt.close(fig)
    manifest["frontier"] = {
        "panels": [f"({'abcd'[i]}) candidates of setting {s} M={m}" for i, (s, m) in enumerate(sel)] +
                  ["(e) Hubbard: mean CNOT penalty vs ancilla budget", "(f) random: same"],
        "elements": [
            {"artist": "scatter, filled markers", "encodes": "candidates on the CNOT x non-Clifford x ancilla Pareto frontier (ancilla = qubits beyond the n data qubits)", "visual": "Okabe-Ito colour + marker per backend family", "panel": "(a)-(d)"},
            {"artist": "scatter, open markers", "encodes": "dominated candidates", "visual": "same colour/marker, unfilled", "panel": "(a)-(d)"},
            {"artist": "shared legend row", "encodes": "backend family (tree, CVO-P, CVO+XOR, RW, GH, QW, VTM, LimTDD, SGR, MGR, PGR); every plug-in family includes its untransformed and transformed runs", "visual": "Okabe-Ito colours black, orange, sky blue, green, yellow, blue, vermillion, pink with markers o s ^ D v P * X for the first eight; grey with markers < > h for SGR, MGR, PGR", "panel": "(a)-(d)"},
            {"artist": "lines with markers, one per M", "encodes": "mean over the settings of a family of (cheapest candidate with anc_total <= a_max)/(unconstrained CNOT optimum) - 1; point omitted if some setting has no feasible candidate", "visual": "orange/sky/green/yellow per M=16/64/256/1024, markers o s ^ D", "panel": "(e),(f)"}],
        "axes": {"x": "(a-d) CNOT count, log; (e,f) a_max", "y": "(a-d) non-Clifford count (rotations + ANDs), log; (e,f) penalty in percent",
                 "xscale": "log (a-d), linear (e,f)", "yscale": "log (a-d), linear (e,f)"},
        "params": {"budgets": budgets, "ancilla_convention": "anc_total (flag qubit counted)"},
    }


def main():
    A = pd.read_csv(os.path.join(ROOT, "results", "aggregate.csv"))
    L = pd.read_csv(os.path.join(ROOT, "results", "candidates_long.csv"))
    A = A[A.ratio.notna()]
    manifest = {}
    ratio_map(A, manifest)
    frontier(L, A, manifest)
    json.dump(manifest, open(os.path.join(ROOT, "figures", "figure_manifest.json"), "w"), indent=1)
    viz = {"figures": [
        {"title": "Best published / ATLAS CNOT ratio vs M", "plot_type": "line", "x_axis": "M", "y_axis": "ratio",
         "z_axis": None, "series": "setting_id", "filters": {}, "log_scale_x": True, "log_scale_y": False},
        {"title": "ATLAS CNOT count vs M (Hubbard)", "plot_type": "line", "x_axis": "M", "y_axis": "atlas_cnot",
         "z_axis": None, "series": "n", "filters": {"family": "Hubbard"}, "log_scale_x": True, "log_scale_y": True},
        {"title": "ATLAS CNOT count vs M (random)", "plot_type": "line", "x_axis": "M", "y_axis": "atlas_cnot",
         "z_axis": None, "series": "n", "filters": {"family": "Random"}, "log_scale_x": True, "log_scale_y": True},
        {"title": "CNOT penalty under a_max = 4", "plot_type": "bar", "x_axis": "setting_id", "y_axis": "budget4_penalty",
         "z_axis": None, "series": "M", "filters": {}, "log_scale_x": False, "log_scale_y": False}]}
    json.dump(viz, open(os.path.join(ROOT, "results", "viz_schema.json"), "w"), indent=1)
    print("figures written")


if __name__ == "__main__":
    main()

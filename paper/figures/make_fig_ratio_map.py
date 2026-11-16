#!/usr/bin/env python3
"""Figure 3 of the manuscript: CNOT ratio of the best published method to ATLAS on the 40 settings.

Reads only existing experiment outputs (no new computation):
  experiments/2026-11-14_atlas_v2/results/aggregate.csv      set=bench, columns *_safe (ATLAS of the paper)
  experiments/2026-11-13_benchmark40/results/aggregate.csv   ratio_tree, ratio_own, ratio (closed pool)
Writes paper/figures/ratio_map.pdf (+ .png) and paper/figures/figure_manifest.json.
Style follows experiments/2026-11-13_benchmark40/code/figures.py (Okabe-Ito palette, RdBu map).

Run from the project root:  .venv/bin/python paper/figures/make_fig_ratio_map.py
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scienceplots  # noqa: F401
from matplotlib.colors import TwoSlopeNorm

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "paper" / "figures"
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]

plt.style.use(["science", "no-latex"])
matplotlib.rcParams.update({
    "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.03,
    "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
})

V2 = pd.read_csv(ROOT / "experiments/2026-11-14_atlas_v2/results/aggregate.csv")
B40 = pd.read_csv(ROOT / "experiments/2026-11-13_benchmark40/results/aggregate.csv")
A = V2[V2.set == "bench"].merge(
    B40[["setting_id", "M", "ratio_tree", "ratio_own", "ratio"]],
    left_on=["instance_id", "M"], right_on=["setting_id", "M"], how="left")
assert len(A) == 40 and A.ratio.notna().all()


def outcome(r: float) -> str:
    return "win" if r > 1.01 else ("loss" if r < 0.99 else "tie")


def label(c: str) -> str:
    if c.startswith("TQL"):
        return "tree"
    if c.startswith("CVO"):
        return "CVO-XOR+T"
    fam = {"vtm": "VTM", "rw": "RW", "qw": "QW", "gh": "GH", "limtdd": "LimTDD"}[c.split("+")[0].rstrip("0")]
    return fam + "+T" if c.endswith("+w") else fam


def detail(c: str) -> str:
    if c.startswith("TQL+rg"):
        return "tree, rank start"
    if c.startswith("TQL+rx"):
        return "tree, echelon start"
    if c.startswith("TQL"):
        return "tree, greedy only"
    return label(c)


fig = plt.figure(figsize=(7.0, 4.8))
gs = fig.add_gridspec(2, 2, width_ratios=[1.45, 1.0], height_ratios=[6, 4], hspace=0.45, wspace=0.75)
vmax = max(2.0, float(A.ratio_safe.max()))
norm = TwoSlopeNorm(vcenter=1.0, vmin=0.9, vmax=vmax)
for i, fam in enumerate(("Hubbard", "Random")):
    ax = fig.add_subplot(gs[i, 0])
    sub = A[A.family == fam]
    ns, Ms = sorted(sub.n.unique()), sorted(sub.M.unique())
    Z = np.full((len(ns), len(Ms)), np.nan)
    for _, r in sub.iterrows():
        Z[ns.index(r.n), Ms.index(r.M)] = r.ratio_safe
    im = ax.imshow(Z, cmap="RdBu", norm=norm, aspect="auto", origin="lower")
    for _, r in sub.iterrows():
        ax.text(Ms.index(r.M), ns.index(r.n), f"{r.ratio_safe:.2f}\n{label(r.atlas_candidate_safe)}",
                ha="center", va="center", fontsize=6.4, linespacing=1.05,
                color="white" if r.ratio_safe > 1.7 else "black")
    ax.set_xticks(range(len(Ms)), [str(v) for v in Ms])
    ax.set_yticks(range(len(ns)), [str(v) for v in ns])
    ax.set_xlabel("$M$")
    ax.set_ylabel("$n$")
    ax.set_title(f"({'ab'[i]}) {fam}", fontsize=8, loc="left")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03, ticks=[0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0])
    cb.set_label("best published / ATLAS", fontsize=7)
    cb.minorticks_off()

ax = fig.add_subplot(gs[0, 1])
stages = [("tree loader alone", "ratio_tree"), ("own loaders", "ratio_own"), ("+ plug-ins", "ratio"),
          ("ATLAS", "ratio_safe")]
W, T, L = [], [], []
for _, col in stages:
    oc = A[col].map(outcome)
    W.append(int((oc == "win").sum())); T.append(int((oc == "tie").sum())); L.append(int((oc == "loss").sum()))
y = np.arange(len(stages))
ax.barh(y, W, color=OKABE[3], label="win")
ax.barh(y, T, left=W, color=OKABE[4], edgecolor="k", linewidth=0.4, label="tie")
ax.barh(y, L, left=np.array(W) + np.array(T), color=OKABE[6], label="loss")
ax.set_yticks(y, [s[0] for s in stages])
ax.invert_yaxis()
ax.set_xlabel("settings")
ax.set_xlim(0, 40)
ax.set_title("(c)", fontsize=8, loc="left")
ax.legend(frameon=False, loc="lower center", ncol=3, bbox_to_anchor=(0.5, 1.02), handlelength=1.0,
          columnspacing=0.8)

ax = fig.add_subplot(gs[1, 1])
lab = A.atlas_candidate_safe.astype(str).map(detail).value_counts()
ax.barh(range(len(lab)), lab.values, color=OKABE[5])
ax.set_yticks(range(len(lab)), lab.index)
ax.invert_yaxis()
ax.set_xlabel("settings")
ax.set_title("(d)", fontsize=8, loc="left")

fig.savefig(OUT / "ratio_map.pdf")
fig.savefig(OUT / "ratio_map.png", dpi=200)

manifest = {"ratio_map": {
    "file": "paper/figures/ratio_map.pdf",
    "panels": ["(a) Hubbard settings, n x M grid", "(b) random settings, n x M grid",
               "(c) wins/ties/losses against the best published method for four nested candidate pools",
               "(d) number of settings per selected candidate"],
    "elements": [
        {"artist": "heatmap cells", "encodes": "CNOT ratio best published method / ATLAS",
         "visual": "RdBu diverging colour, centred at 1 (blue above 1)", "panel": "(a),(b)"},
        {"artist": "cell text", "encodes": "ratio (2 decimals) and the selected candidate: tree = tree loader, "
         "X+T = published loader X behind the affine transform, X = untransformed, CVO-XOR+T = CVO-XOR loader behind the affine transform",
         "visual": "6.4 pt text, white on cells with R > 1.7, black elsewhere", "panel": "(a),(b)"},
        {"artist": "stacked bars", "encodes": "settings won (>1.01), tied (0.99-1.01), lost (<0.99) for: untransformed "
         "tree loaders alone; own loaders with and without transform; own loaders plus the eight transformed plug-ins; "
         "ATLAS (adds the rank and echelon starts, the guarded rule and the mask flip)",
         "visual": "green win, yellow tie with black edge, vermillion loss", "panel": "(c)"},
        {"artist": "horizontal bars", "encodes": "count of settings per selected candidate", "visual": "blue",
         "panel": "(d)"}],
    "colorbars": [{"label": "best published / ATLAS", "range": f"0.90..{vmax:.2f}", "cmap": "RdBu, centre 1"}],
    "params": {"tie_band": "+-0.01", "published_methods": 15, "settings": 40, "and_cost": 8},
    "counts": {"stages": [s[0].replace("\n", " ") for s in stages], "W": W, "T": T, "L": L},
}}
(OUT / "figure_manifest.json").write_text(json.dumps(manifest, indent=1))
print("stages W/T/L:", list(zip(W, T, L)))
print(lab.to_dict())

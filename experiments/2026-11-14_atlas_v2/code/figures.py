"""Manuscript figure for 2026-11-14_atlas_v2 (APS two-column width, Okabe-Ito palette).

  figures/2026-11-14_atlas_v2_ablation.pdf
    (a) 40 benchmark settings: ATLAS CNOT under each single change (G, P, F) and all three (v2),
        relative to the closed ATLAS
    (b) same settings: best published / ATLAS, closed vs v2, with the +-1% tie band
    (c) Chen et al. instances: best TQ-L candidate CNOT, v2 / closed, against d (v2 keeps the closed pool; ATLAS itself is
        unchanged on all 66 instances: a plug-in stays cheaper or ties)
Writes figures/figure_manifest.json. Reads results/aggregate.csv only.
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

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
EID = "2026-11-14_atlas_v2"
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]

plt.style.use(["science", "no-latex"])
matplotlib.rcParams.update({
    "figure.figsize": (7.06, 5.29), "savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
    "axes.prop_cycle": cycler(color=OKABE), "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
    "xtick.labelsize": 6.5, "ytick.labelsize": 7, "lines.linewidth": 1.0,
})

SINGLE = [("G", "guarded rule only", OKABE[1], "o"), ("P", "extended pool only", OKABE[2], "s"),
          ("F", "mask flip only", OKABE[3], "^"), ("safe", "v2 (all three, closed pool kept)", OKABE[0], "D")]
SRC = {"chemical": ("molecular", OKABE[5], "o"), "F2": ("F$_2$", OKABE[6], "s"), "random": ("random $d=n$", OKABE[7], "^")}


def bench_order(B):
    B = B.copy()
    B["fam_order"] = (B.family != "Hubbard").astype(int)
    return B.sort_values(["fam_order", "n", "M"]).reset_index(drop=True)


def main():
    A = pd.read_csv(os.path.join(ROOT, "results", "aggregate.csv"))
    B = bench_order(A[A.set == "bench"])
    C = A[A.set == "chen"]
    fig = plt.figure(figsize=(7.06, 4.6))
    gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.62], hspace=0.32, wspace=0.32)
    ax_a = fig.add_subplot(gs[0, :2])
    ax_b = fig.add_subplot(gs[1, :2], sharex=ax_a)
    ax_c = fig.add_subplot(gs[:, 2])
    x = np.arange(len(B))
    labels = [f"{r.n}/{r.M}" for r in B.itertuples()]
    nh = int((B.family == "Hubbard").sum())
    # (a) relative CNOT
    for cfg, lab, col, mk in SINGLE:
        y = B[f"atlas_cnot_{cfg}"] / B["atlas_cnot_none"]
        ax_a.plot(x, y, ls="none", marker=mk, ms=3.2 if cfg != "safe" else 3.6, color=col,
                  mfc=col if cfg == "safe" else "none", mew=0.8, label=lab, zorder=3 if cfg == "safe" else 2)
    ax_a.axhline(1.0, color="0.5", lw=0.6, zorder=1)
    ax_a.set_ylabel("ATLAS CNOT / closed ATLAS")
    ax_a.legend(ncol=4, loc="lower left", bbox_to_anchor=(0.0, 1.0), frameon=False, handletextpad=0.3,
                columnspacing=1.0)
    ax_a.set_title("(a)", loc="left", fontsize=8, x=-0.07, y=1.0)
    # (b) ratio vs best published
    ax_b.axhspan(0.99, 1.01, color="0.88", lw=0, zorder=0)
    ax_b.plot(x, B["ratio_none"], ls="none", marker="o", ms=3.2, mfc="none", mec=OKABE[0], mew=0.8,
              label="closed ATLAS", zorder=2)
    ax_b.plot(x, B["ratio_safe"], ls="none", marker="D", ms=3.2, color=OKABE[5], label="ATLAS v2", zorder=3)
    for xi, (r0, r1) in enumerate(zip(B["ratio_none"], B["ratio_safe"])):
        if abs(r1 - r0) > 1e-9:
            ax_b.plot([xi, xi], [r0, r1], color=OKABE[5], lw=0.6, zorder=1)
    ax_b.set_yscale("log")
    ax_b.set_ylabel("best published / ATLAS")
    ax_b.legend(ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.0), frameon=False, handletextpad=0.3)
    ax_b.set_title("(b)", loc="left", fontsize=8, x=-0.07, y=1.0)
    for ax in (ax_a, ax_b):
        ax.axvline(nh - 0.5, color="0.3", lw=0.6, ls="--")
        ax.minorticks_off()
    ax_b.set_xticks(x, labels, rotation=90)
    ax_b.set_xlabel("setting $n/M$ (Hubbard left of the dashed line, random right)")
    plt.setp(ax_a.get_xticklabels(), visible=False)
    yt = [0.9, 1.0, 1.2, 1.5, 2.0]
    ax_b.set_yticks(yt, [str(v) for v in yt])
    # (c) Chen instances
    for src, (lab, col, mk) in SRC.items():
        s = C[C.family == src]
        if len(s):
            ax_c.plot(s.M, s.tql_best_safe / s.tql_best_none, ls="none", marker=mk, ms=3.2, color=col,
                      mfc="none", mew=0.8, label=lab)
    ax_c.axhline(1.0, color="0.5", lw=0.6)
    ax_c.set_xlabel("determinants $d$")
    ax_c.set_ylabel("best tree loader, v2 / closed")
    ax_c.legend(loc="lower left", frameon=False)
    ax_c.set_title("(c)", loc="left", fontsize=8, x=-0.2, y=1.0)
    ax_c.minorticks_off()
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(ROOT, "figures", f"{EID}_ablation.{ext}"))
    rng_a = [float((B[f"atlas_cnot_{c}"] / B.atlas_cnot_none).min()) for c, *_ in SINGLE]
    manifest = {"ablation": {
        "file": f"figures/{EID}_ablation.pdf",
        "panels": ["(a) 40 benchmark settings: ATLAS CNOT under each change, relative to the closed ATLAS",
                   "(b) same settings: best published method / ATLAS, closed and v2",
                   "(c) Chen et al. instances: best tree-loader (TQ-L) candidate CNOT, v2 / closed, against d"],
        "elements": [
            {"artist": "open circles", "encodes": "ATLAS CNOT with the guarded direct-Toffoli rule only / closed ATLAS",
             "visual": "orange, hollow circle", "panel": "(a)"},
            {"artist": "open squares", "encodes": "ATLAS CNOT with the extended pre-transform pool only (rank+greedy, echelon with XOR reference) / closed ATLAS",
             "visual": "sky blue, hollow square", "panel": "(a)"},
            {"artist": "open triangles", "encodes": "ATLAS CNOT with the mask flip only / closed ATLAS",
             "visual": "green, hollow triangle up", "panel": "(a)"},
            {"artist": "filled diamonds", "encodes": "ATLAS v2 (all three changes, with the closed TQ-L pool kept) CNOT / closed ATLAS",
             "visual": "black, filled diamond", "panel": "(a)"},
            {"artist": "horizontal line at 1", "encodes": "no change", "visual": "grey, thin", "panel": "(a),(c)"},
            {"artist": "open circles", "encodes": "best published CNOT / closed ATLAS CNOT",
             "visual": "black, hollow circle", "panel": "(b)"},
            {"artist": "filled diamonds", "encodes": "best published CNOT / ATLAS v2 CNOT",
             "visual": "blue, filled diamond", "panel": "(b)"},
            {"artist": "vertical segments", "encodes": "change of the ratio from closed ATLAS to v2 (drawn only where it changes)",
             "visual": "blue, thin", "panel": "(b)"},
            {"artist": "shaded band 0.99-1.01", "encodes": "tie band", "visual": "light grey fill", "panel": "(b)"},
            {"artist": "dashed vertical line", "encodes": "boundary between the 24 Hubbard and the 16 random settings",
             "visual": "dark grey, dashed", "panel": "(a),(b)"},
            {"artist": "hollow markers by source", "encodes": "best TQ-L candidate CNOT of ATLAS v2 (all three changes, closed pool kept) / best TQ-L candidate of the closed pool, per Chen instance (the ATLAS count itself is unchanged on all 66 instances)",
             "visual": "blue circle molecular, vermillion square F2, purple triangle random d=n", "panel": "(c)"},
        ],
        "colorbars": [],
        "axes": {"x": "(a,b) setting n/M, Hubbard (n = 16..60) then random (n = 20..60), M = 16..1024 within each n; (c) number of determinants d",
                 "y": "(a) ATLAS CNOT / closed ATLAS (linear); (b) best published / ATLAS (log); (c) best TQ-L candidate, v2 / closed (linear)"},
        "params": {"tie_band": "+-1%", "settings": int(len(B)), "chen_instances": int(len(C)),
                   "panel_a_minima": dict(zip([c for c, *_ in SINGLE], rng_a))},
    }}
    json.dump(manifest, open(os.path.join(ROOT, "figures", "figure_manifest.json"), "w"), indent=1)
    print("wrote", f"{EID}_ablation.pdf/png")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Manuscript versions of the frontier and scaling figures of experiments/2026-11-14_atlas_v2.

The experiment's own plotting functions (code/frontier_v2.py: figure; code/scaling_v2.py: figure) are reused
unchanged on the experiment's own data (frontier_v2.bench(), which only reads, and results/scaling_v2.csv).
Only two things differ from the experiment figures:
  * legend text uses the manuscript's names (no internal version labels);
  * output goes to paper/figures/; nothing under experiments/ is written (writes are intercepted).

Run from the project root:  .venv/bin/python paper/figures/make_fig_v2_relabel.py
"""
from __future__ import annotations

import builtins
import io
import os
import sys
from pathlib import Path

import matplotlib
import matplotlib.colors
import matplotlib.figure
import matplotlib.text
import matplotlib.legend
import matplotlib.ticker
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CODE = ROOT / "experiments/2026-11-14_atlas_v2/code"
OUT = ROOT / "paper/figures"
sys.path[:0] = [str(CODE), str(CODE / "atlaslib")]
os.chdir(CODE)

RELABEL = {
    "tree v2": "tree, refined",
    "ATLAS v2": "ATLAS",
    "closed ATLAS": "without refinements",
    "Cor. 3 upper bound": "upper bound",
    "Thm. 8 lower bound": "lower bound (any circuit)",
    "Chen F2": "Chen F$_2$",
    "Chen random d = n": "Chen random $M = n$",
    "CVO+XOR": "CVO-XOR",
    "synthetic w = 2": "synthetic $w = 2$",
    "synthetic w = 4": "synthetic $w = 4$",
}
MIN_LEGEND_PT = 6.5   # prints at >= 7.2 pt after the x1.10 scaling to \textwidth
TARGET = {}

_orig_savefig = matplotlib.figure.Figure.savefig


def _savefig(self, fname, *a, **k):
    for t in self.findobj(matplotlib.text.Text):
        s = t.get_text()
        if s in RELABEL:
            t.set_text(RELABEL[s])
    for leg in self.findobj(matplotlib.legend.Legend):
        for t in leg.get_texts():
            t.set_fontsize(max(t.get_fontsize(), MIN_LEGEND_PT))
    base0 = os.path.basename(str(fname))
    if base0.startswith("2026-11-14_atlas_v2_frontier"):
        # unrefined tree candidates (grey #777777) drawn just below the refined ones (black) that share
        # coordinates; every other family keeps its stacking order
        grey = matplotlib.colors.to_rgb("#777777")
        for ax in self.axes:
            for c in ax.collections:
                fc, ec = c.get_facecolor(), c.get_edgecolor()
                col = fc[0] if len(fc) else (ec[0] if len(ec) else None)
                if col is not None and all(abs(a - b) < 1e-3 for a, b in zip(col[:3], grey)):
                    c.set_zorder(c.get_zorder() - 0.05)
    if base0.startswith("2026-11-14_atlas_v2_scaling"):
        ax1, ax2 = self.axes[0], self.axes[1]
        for ax in (ax1, ax2):          # bound dashes and ticks (zorder 2) above the count markers
            for c in ax.collections:
                if c.get_zorder() == 2:
                    c.set_zorder(4)
        ax1.yaxis.set_major_locator(matplotlib.ticker.FixedLocator([2, 5, 10, 20, 50]))
        ax1.yaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax1.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    base = os.path.basename(str(fname))
    for key, new in TARGET.items():
        if base.startswith(key):
            fname = str(OUT / (new + os.path.splitext(base)[1]))
    assert str(fname).startswith(str(OUT)), f"refusing to write {fname}"
    return _orig_savefig(self, fname, *a, **k)


matplotlib.figure.Figure.savefig = _savefig
_orig_open = builtins.open


def _guarded_open(path, mode="r", *a, **k):
    if any(c in mode for c in "wax+") and str(ROOT / "experiments") in os.path.abspath(str(path)):
        return io.StringIO()          # swallow the experiment's manifest update
    return _orig_open(path, mode, *a, **k)


import frontier_v2 as FV  # noqa: E402
import scaling_v2 as SV  # noqa: E402

FV.open = _guarded_open
SV.open = _guarded_open

TARGET = {"2026-11-14_atlas_v2_frontier": "frontier"}
F, pools = FV.bench()
FV.figure(F, pools)

TARGET = {"2026-11-14_atlas_v2_scaling": "scaling"}
R = pd.read_csv(CODE.parent / "results/scaling_v2.csv")
best = R.loc[R.groupby(["set", "instance"]).cnot.idxmin()].copy()
SV.figure(best)
print("wrote", sorted(p.name for p in OUT.glob("*.pdf")))

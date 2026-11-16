"""Scaling of the untransformed tree loader against the bounds of theory/atlas_guarantees.md (analysis only).

Statements used (theory/atlas_guarantees.md, section 0):
  Cor. 3  if the support S has Hamming diameter D, CNOT(TQ-L) <= (10 + max(D, 6))(M - 1) - 11,
          independent of n (the note's check script uses a bound tighter by max(D,6) - D; the
          section-0 form is used here).
  Thm. 8  for almost every real amplitude vector on a fixed support, any circuit of CNOTs and
          one-qubit gates with m ancillas needs at least
          max(ceil((M - 1 - 2 n_var)/6), ceil((M - 1 - 2(n + m))/4)) CNOTs,
          n_var = number of non-constant qubits of S. Evaluated with m = ancillas used by the TQ-L
          circuit itself (anc_total) and clipped at 0.

Records (read only, existing):
  benchmark40 candidates_long.csv : TQL0/bal and TQL0/coh (no transform, no mask), 40 settings,
                                    Hubbard n = 16-60 and random n = 20-60, M = 16-1024
  chen_instances candidates_long  : TQL0/bal and TQL0/coh on F2 (d = 2-14), molecular (d = 2-3) and
                                    random d = n (4-60) instances
  theory/checks/out/synthetic.csv : TQ-L on 110 synthetic w-excitation-bounded supports (w = 2, 4;
                                    n = 12-60, M = 16, 64, 256), both tree rules, column C
D and n_var are recomputed here from the supports (benchmark: data/estados_base_*.npz through
atlaslib.settings; Chen: data/instances.json) and taken from the CSV for the synthetic supports;
the benchmark D values are cross-checked against theory/checks/out/settings_*.csv.
Each tree rule is checked against the bound separately; the plotted value is the cheaper rule.

Writes results/scaling_v2.csv, results/scaling_v2.json and figures/2026-11-14_atlas_v2_scaling.pdf/png
(+ its entry in figures/figure_manifest.json).
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scienceplots  # noqa: F401
from cycler import cycler

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "atlaslib"))
sys.path.insert(0, HERE)
import analysis as AN  # noqa: E402
import settings as BS  # noqa: E402

ROOT = AN.ROOT
PROJ = os.path.normpath(os.path.join(ROOT, "..", ".."))
THEORY = os.path.join(PROJ, "theory", "checks", "out")
EID = "2026-11-14_atlas_v2"
OKABE = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7"]
MODES = {"TQL0/bal": "balanced", "TQL0/coh": "cohesive"}


def diam_nvar(P, n):
    P = np.asarray(P, dtype=np.uint64)
    D = 0
    for i in range(len(P)):
        x = np.bitwise_xor(P[i], P[i + 1:])
        if len(x):
            D = max(D, int(max(bin(int(v)).count("1") for v in x)))
    orr = int(np.bitwise_or.reduce(P))
    andd = int(np.bitwise_and.reduce(P))
    return D, bin(orr ^ andd).count("1")


def cor3(D, M):
    return (10 + max(D, 6)) * (M - 1) - 11


def thm8(M, n, nvar, m):
    return max(0, math.ceil((M - 1 - 2 * nvar) / 6), math.ceil((M - 1 - 2 * (n + m)) / 4))


def rows_from_long(L, idcols, set_, support_of, family_of):
    out = []
    t = L[L.key.isin(MODES)]
    for key, g in t.groupby(idcols):
        key = key if isinstance(key, tuple) else (key,)
        P, n = support_of(*key)
        D, nvar = diam_nvar(P, n)
        M = len(P)
        for r in g.itertuples(index=False):
            out.append(dict(set=set_, instance=key[0] + ("" if len(key) == 1 else f"/M{key[1]}"), family=family_of(r),
                            n=int(n), M=int(M), D=D, nvar=nvar, mode=MODES[r.key], cnot=int(r.cnot),
                            anc_total=int(r.anc_total)))
    return out


def main():
    rows = []
    # benchmark40
    L = AN._read_csv(os.path.join(AN.B40, "candidates_long.csv"))
    L = L[L.key.isin(MODES)].copy()
    L["anc_total"] = L.anc - 1                     # TQ-L never uses a_1 (benchmark40 convention)
    rows += rows_from_long(L, ["setting_id", "M"], "benchmark",
                           lambda sid, M: BS.load_support(sid, int(M))[0::2], lambda r: r.family)
    # Chen et al.
    I = {x["inst_id"]: x for x in json.load(open(os.path.join(ROOT, "data", "instances.json")))}
    C = AN._read_csv(os.path.join(AN.CHEN, "candidates_long.csv"))
    C = C[C.key.isin(MODES)].copy()
    C["anc_total"] = C.anc - 1
    C.loc[C.anc < 1, "anc_total"] = 0
    fam = {"F2": "Chen F2", "chemical": "Chen molecular", "random": "Chen random d = n"}
    rows += rows_from_long(C, ["inst_id"], "chen",
                           lambda iid: ([int(x) for x in I[iid]["P"]], int(I[iid]["n"])), lambda r: fam[r.source])
    # synthetic excitation-bounded supports (theory note)
    sp = os.path.join(THEORY, "synthetic.csv")
    AN.READ.append((os.path.relpath(sp, AN.EXP), __import__("hashlib").sha256(open(sp, "rb").read()).hexdigest()))
    S = pd.read_csv(sp)
    for r in S.itertuples(index=False):
        rows.append(dict(set="synthetic", instance=r.label, family=f"synthetic w = {int(r.w)}", n=int(r.n), M=int(r.M),
                         D=int(r.D), nvar=int(r.nvar), mode=r.mode, cnot=int(r.C), anc_total=int(r.anc_used)))
    R = pd.DataFrame(rows)
    R["cor3_bound"] = [cor3(d, m) for d, m in zip(R.D, R.M)]
    R["thm8_lower"] = [thm8(m, n, v, a) for m, n, v, a in zip(R.M, R.n, R.nvar, R.anc_total)]
    R["within_cor3"] = R.cnot <= R.cor3_bound
    R["above_thm8"] = R.cnot >= R.thm8_lower
    R["cnot_per_term"] = R.cnot / (R.M - 1)
    R["cor3_per_term"] = R.cor3_bound / (R.M - 1)
    R["cnot_over_cor3"] = R.cnot / R.cor3_bound
    # cross-check benchmark D and n_var with the theory note's settings tables
    T = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(THEORY, "settings_M*.csv")))])
    T["instance"] = T.label.str.replace("/M", "/M", regex=False)
    chk = R[R.set == "benchmark"].merge(T[["instance", "mode", "D", "nvar", "C"]].rename(columns={"D": "D_t", "nvar": "nvar_t", "C": "C_t"}),
                                        on=["instance", "mode"], how="left")
    assert chk.D_t.notna().all() and (chk.D == chk.D_t).all() and (chk.nvar == chk.nvar_t).all(), "D/n_var mismatch"
    assert (chk.cnot == chk.C_t).all(), "TQL0 count differs from the theory note's"
    R.to_csv(os.path.join(ROOT, "results", "scaling_v2.csv"), index=False)
    best = R.loc[R.groupby(["set", "instance"]).cnot.idxmin()].copy()
    summ = dict(rows=int(len(R)), instances=int(len(best)),
                above_cor3=int((~R.within_cor3).sum()), below_thm8=int((~R.above_thm8).sum()),
                max_cnot_over_cor3=float(R.cnot_over_cor3.max()),
                M_sizes=sorted(int(m) for m in best.M.unique()), M_range=[int(best.M.min()), int(best.M.max())],
                decades_M=float(np.log10(best.M.max() / best.M.min())), n_range=[int(best.n.min()), int(best.n.max())],
                D_range=[int(best.D.min()), int(best.D.max())],
                per_set={s: dict(instances=int(len(g)), M=[int(g.M.min()), int(g.M.max())], n=[int(g.n.min()), int(g.n.max())],
                                 D=[int(g.D.min()), int(g.D.max())],
                                 cnot_per_term=[float(g.cnot_per_term.min()), float(g.cnot_per_term.max())],
                                 cnot_over_cor3=[float(g.cnot_over_cor3.min()), float(g.cnot_over_cor3.max())],
                                 thm8_positive=int((g.thm8_lower > 0).sum()),
                                 cnot_over_thm8=[float((g.cnot / g.thm8_lower)[g.thm8_lower > 0].min()),
                                                 float((g.cnot / g.thm8_lower)[g.thm8_lower > 0].max())] if (g.thm8_lower > 0).any() else None)
                         for s, g in best.groupby("set")},
                closed_files_read=dict(AN.READ))
    json.dump(summ, open(os.path.join(ROOT, "results", "scaling_v2.json"), "w"), indent=1)
    figure(best)
    print(json.dumps({k: v for k, v in summ.items() if k != "closed_files_read"}, indent=1))


def figure(B):
    plt.style.use(["science", "no-latex"])
    matplotlib.rcParams.update({"savefig.dpi": 300, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
                                "axes.prop_cycle": cycler(color=OKABE), "font.size": 8, "axes.labelsize": 8,
                                "legend.fontsize": 6.5, "xtick.labelsize": 7, "ytick.labelsize": 7})
    styles = {"Hubbard": (OKABE[5], "o"), "Random": (OKABE[6], "s"), "Chen F2": (OKABE[1], "^"),
              "Chen molecular": (OKABE[3], "v"), "Chen random d = n": (OKABE[7], "D"),
              "synthetic w = 2": (OKABE[2], "P"), "synthetic w = 4": (OKABE[0], "X")}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.06, 2.9), gridspec_kw=dict(wspace=0.28))
    for fam, (col, mk) in styles.items():
        g = B[B.family == fam]
        if not len(g):
            continue
        z = 3 if fam.startswith("synthetic") else 4          # synthetic clouds behind the named instances
        ax1.scatter(g.n, g.cnot_per_term, marker=mk, s=12, color=col, label=fam, zorder=z, linewidths=0.6)
        ax1.scatter(g.n, g.cor3_per_term, marker="_", s=30, color=col, zorder=2, linewidths=0.9)
        ax2.scatter(g.M, g.cnot, marker=mk, s=12, color=col, zorder=z, linewidths=0.6)
        ax2.scatter(g.M, g.cor3_bound, marker="_", s=30, color=col, zorder=2, linewidths=0.9)
        lb = g[g.thm8_lower > 0]
        ax2.scatter(lb.M, lb.thm8_lower, marker="1", s=22, color=col, zorder=2, linewidths=0.7)
    ax1.set_xlabel("qubits $n$")
    ax1.set_ylabel("CNOT / $(M-1)$")
    ax1.set_yscale("log")
    ax1.set_title("(a)", loc="left", fontsize=8)
    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlabel("support size $M$")
    ax2.set_ylabel("CNOT")
    ax2.set_title("(b)", loc="left", fontsize=8)
    h, lab = ax1.get_legend_handles_labels()
    h += [plt.Line2D([], [], marker="_", color="0.3", ls="none", markersize=7, mew=1.0),
          plt.Line2D([], [], marker="1", color="0.3", ls="none", markersize=6, mew=0.8)]
    lab += ["Cor. 3 upper bound", "Thm. 8 lower bound"]
    fig.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, 0.98), ncol=5, frameon=False, handletextpad=0.2,
               columnspacing=0.9)
    out = os.path.join(ROOT, "figures", f"{EID}_scaling")
    fig.savefig(out + ".pdf")
    fig.savefig(out + ".png", dpi=200)
    plt.close(fig)
    mpath = os.path.join(ROOT, "figures", "figure_manifest.json")
    man = json.load(open(mpath)) if os.path.exists(mpath) else {}
    man["scaling"] = {
        "file": f"figures/{EID}_scaling.pdf",
        "panels": ["(a) untransformed tree loader: CNOT per support term, CNOT/(M-1), against the number of qubits n",
                   "(b) same circuits: CNOT against the support size M, log-log"],
        "elements": [
            {"artist": "filled markers by family", "encodes": "CNOT count of the untransformed TQ-L circuit (cheaper of the balanced and cohesive tree rules), one marker per instance", "visual": "blue circle Hubbard, vermillion square random (benchmark); orange triangle Chen F2, green triangle-down Chen molecular, pink diamond Chen random d = n; sky-blue plus and black x synthetic excitation-bounded supports w = 2 and w = 4", "panel": "(a),(b)"},
            {"artist": "horizontal dash at each instance, same colour", "encodes": "Corollary 3 bound (10 + max(D,6))(M-1) - 11 for that instance (divided by M - 1 in (a)), D = Hamming diameter of the support", "visual": "short horizontal tick", "panel": "(a),(b)"},
            {"artist": "tri-down tick at each instance, same colour", "encodes": "Theorem 8 lower bound max(ceil((M-1-2 n_var)/6), ceil((M-1-2(n+m))/4)) for any circuit with m = the ancillas of the TQ-L circuit; drawn only where positive", "visual": "three-spoke tick", "panel": "(b)"}],
        "colorbars": [],
        "axes": {"x": "(a) qubits n, linear; (b) support size M, log", "y": "(a) CNOT/(M-1), log; (b) CNOT, log"},
        "params": {"records": "benchmark40 TQL0/bal,coh; chen_instances TQL0/bal,coh; theory/checks/out/synthetic.csv column C"},
    }
    json.dump(man, open(mpath, "w"), indent=1)


if __name__ == "__main__":
    main()

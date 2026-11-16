#!/usr/bin/env python3
"""Generate paper/experimental_macros.tex from the experiment CSVs.

Every number of the ATLAS manuscript is a macro defined here. The script only
aggregates columns that already exist in the experiment outputs (counts of
win/tie/loss, geometric means, minima, maxima, counts of a condition); it
computes no new per-instance quantity. Each macro carries a comment naming the
file, the column and the aggregation.

Sources
  V2   experiments/2026-11-14_atlas_v2/results/aggregate.csv   (ATLAS of the paper: *_safe)
  FR   experiments/2026-11-14_atlas_v2/results/frontier_v2.csv
  SC   experiments/2026-11-14_atlas_v2/results/scaling_v2.csv
  CB   experiments/2026-11-14_atlas_v2/results/chen_budget_v2.csv
  B40  experiments/2026-11-13_benchmark40/results/aggregate.csv (published and plug-in counts)
  CL   experiments/2026-11-13_benchmark40/results/candidates_long.csv (per-candidate wall time)
  GF   experiments/2026-11-13_gf2_pretransform/results/aggregate.csv
  CS   experiments/2026-11-13_cost_sensitivity/results/aggregate.csv
  RR   experiments/2026-11-13_random_replicates/results/aggregate.csv
  CH   experiments/2026-11-13_chen_instances/results/aggregate.csv

Run from the project root:  .venv/bin/python paper/scripts/make_macros.py
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
EXP = ROOT / "experiments"
OUT = ROOT / "paper" / "experimental_macros.tex"

V2 = pd.read_csv(EXP / "2026-11-14_atlas_v2/results/aggregate.csv")
FR = pd.read_csv(EXP / "2026-11-14_atlas_v2/results/frontier_v2.csv")
SC = pd.read_csv(EXP / "2026-11-14_atlas_v2/results/scaling_v2.csv")
CB = pd.read_csv(EXP / "2026-11-14_atlas_v2/results/chen_budget_v2.csv")
B40 = pd.read_csv(EXP / "2026-11-13_benchmark40/results/aggregate.csv")
CL = pd.read_csv(EXP / "2026-11-13_benchmark40/results/candidates_long.csv")
GF = pd.read_csv(EXP / "2026-11-13_gf2_pretransform/results/aggregate.csv")
CS = pd.read_csv(EXP / "2026-11-13_cost_sensitivity/results/aggregate.csv")
RR = pd.read_csv(EXP / "2026-11-13_random_replicates/results/aggregate.csv")
CH = pd.read_csv(EXP / "2026-11-13_chen_instances/results/aggregate.csv")

LINES: list[str] = []
NAMES: set[str] = set()


def m(name: str, value, src: str) -> None:
    """Record one macro. `name` must be letters only (LaTeX control word)."""
    assert name.isalpha(), name
    assert name not in NAMES, f"duplicate macro {name}"
    NAMES.add(name)
    LINES.append(f"\\newcommand{{\\{name}}}{{{value}}} % {src}")


def r3(x: float) -> str:
    return f"{x:.3f}"


def r2(x: float) -> str:
    return f"{x:.2f}"


def gm(x) -> float:
    x = np.asarray(pd.Series(x).dropna(), dtype=float)
    return float(np.exp(np.log(x).mean()))


def outcome(r: float) -> str:
    # tie band +-0.01 around ratio 1 (benchmark40 convention; checked below)
    if r > 1.01:
        return "win"
    if r < 0.99:
        return "loss"
    return "tie"


def wtl(outcomes) -> tuple[int, int, int]:
    o = pd.Series(outcomes)
    return int((o == "win").sum()), int((o == "tie").sum()), int((o == "loss").sum())


def wtl_str(t) -> str:
    return f"{t[0]}/{t[1]}/{t[2]}"


def sci(x: float) -> str:
    """1 significant digit, as a LaTeX product, e.g. 8\\times10^{-15}."""
    if x <= 0:
        return "0"
    e = math.floor(math.log10(x))
    d = math.ceil(x / 10**e - 1e-9)
    if d == 10:
        d, e = 1, e + 1
    return f"{d}\\times10^{{{e}}}"


FAM = {"Hub": "Hubbard", "Rand": "Random"}

# --------------------------------------------------------------------------
# Section 1. Main comparison, AND cost 8, unitary class (V2 set=bench)
# --------------------------------------------------------------------------
bench = V2[V2.set == "bench"].copy()

# Join benchmark40 rows on (instance, M).
B40 = B40.copy()
B40["key"] = B40["setting_id"].astype(str) + "|" + B40["M"].astype(str)
bench["key"] = bench["instance_id"].astype(str) + "|" + bench["M"].astype(str)
bench = bench.merge(B40, on="key", how="left", suffixes=("", "_b40"))
assert bench["ratio"].notna().all(), "benchmark40 rows not matched"
assert (bench["atlas_closed"] == bench["atlas_cnot"]).all(), "closed ATLAS differs from benchmark40"

# Check the tie-band rule against the outcome columns stored in the CSVs.
assert (bench["ratio_safe"].map(outcome) == bench["outcome_safe"]).all()
assert (B40["ratio"].map(outcome) == B40["outcome"]).all()

m("NSettings", len(bench), "V2 set=bench: rows")
for k, fam in FAM.items():
    m(f"NSettings{k}", int((bench.family == fam).sum()), f"V2 set=bench, family={fam}: rows")
m("NPublished", 15, "B40: pub_* method columns (15 methods)")
m("NPlugins", 8, "B40: plug_*_affine columns (8 plug-ins)")

groups = {"All": bench, "Hub": bench[bench.family == "Hubbard"], "Rand": bench[bench.family == "Random"]}
rows_abl = {
    "Tree": "ratio_tree",   # untransformed tree loaders alone (B40)
    "Own": "ratio_own",     # own loaders, with and without the transform (B40)
    "Closed": "ratio",      # own loaders + plug-ins: closed ATLAS (B40)
    "Main": "ratio_safe",   # ATLAS of the paper (V2)
}
for g, d in groups.items():
    for rk, col in rows_abl.items():
        w, t, l = wtl(d[col].map(outcome))
        m(f"{rk}Wins{g}", w, f"{col}: count outcome=win (tie band 0.01), group {g}")
        m(f"{rk}Ties{g}", t, f"{col}: count outcome=tie, group {g}")
        m(f"{rk}Losses{g}", l, f"{col}: count outcome=loss, group {g}")
        m(f"{rk}WTL{g}", f"{w}/{t}/{l}", f"{col}: win/tie/loss, group {g}")
        m(f"{rk}GM{g}", r3(gm(d[col])), f"{col}: geometric mean, group {g}")
        m(f"{rk}Min{g}", r3(d[col].min()), f"{col}: min, group {g}")
        m(f"{rk}Max{g}", r3(d[col].max()), f"{col}: max, group {g}")

# ATLAS against the closed pool
red = bench["atlas_cnot_safe"] / bench["atlas_closed"]
hub = bench.family == "Hubbard"
m("VtwoLowerAll", int((red < 1).sum()), "V2 bench: atlas_cnot_safe < atlas_closed, count")
m("VtwoLowerHub", int((red[hub] < 1).sum()), "same, Hubbard")
m("VtwoLowerRand", int((red[~hub] < 1).sum()), "same, Random")
m("VtwoHigherAll", int((red > 1).sum()), "V2 bench: atlas_cnot_safe > atlas_closed, count")
m("VtwoFactorHubGM", r3(gm(red[hub])), "V2 bench Hubbard: gm of atlas_cnot_safe/atlas_closed")
m("VtwoFactorHubMin", r3(red[hub].min()), "V2 bench Hubbard: min of atlas_cnot_safe/atlas_closed")
i = red.idxmin()
m("VtwoFactorMinN", int(bench.loc[i, "n"]), "V2 bench: n of the setting with the smallest factor")
m("VtwoFactorMinM", int(bench.loc[i, "M"]), "V2 bench: M of that setting")
m("VtwoFactorMinClosed", int(bench.loc[i, "atlas_closed"]), "V2 bench: atlas_closed there")
m("VtwoFactorMinNew", int(bench.loc[i, "atlas_cnot_safe"]), "V2 bench: atlas_cnot_safe there")

# Selected candidates (V2 atlas_candidate_safe)
cand = bench["atlas_candidate_safe"].astype(str)
is_new_tql = cand.str.startswith("TQL") & ~cand.str.contains("@closed")
is_old_tql = cand.str.startswith("TQL") & cand.str.contains("@closed")
is_cvo = cand.str.startswith("CVO")
is_plug = ~(is_new_tql | is_old_tql | is_cvo)
m("SelTreeNew", int(is_new_tql.sum()), "V2 bench atlas_candidate_safe: TQL* not @closed")
m("SelTreeRG", int(cand.str.startswith("TQL+rg").sum()), "V2 bench: TQL+rg")
m("SelTreeRX", int(cand.str.startswith("TQL+rx").sum()), "V2 bench: TQL+rx (with or without flip)")
m("SelTreeFlip", int(cand.str.contains("flip").sum()), "V2 bench: candidates with /flip")
m("SelTreeOld", int(is_old_tql.sum()), "V2 bench: TQL*@closed")
m("SelTreeAll", int((is_new_tql | is_old_tql).sum()), "V2 bench: any TQL")
m("SelPlug", int(is_plug.sum()), "V2 bench: plug-in candidates")
m("SelCVO", int(is_cvo.sum()), "V2 bench: CVO candidates")
bc = B40["atlas_candidate"].astype(str)
m("ClosedSelTree", int(bc.str.startswith("TQL").sum()), "B40 atlas_candidate: TQL*")
m("ClosedSelCVO", int(bc.str.startswith("CVO").sum()), "B40 atlas_candidate: CVO*")
m("ClosedSelPlug", int(len(bc) - bc.str.startswith("TQL").sum() - bc.str.startswith("CVO").sum()),
  "B40 atlas_candidate: other (plug-ins)")
hub16 = bench[(bench.family == "Hubbard") & (bench.M == 16)]
m("SelPlugHubMSixteen", int((~hub16["atlas_candidate_safe"].astype(str).str.startswith(("TQL", "CVO"))).sum()),
  "V2 bench Hubbard M=16: plug-in selected, count")

# Per-method geometric-mean ratio, published / ATLAS (V2 safe)
PUB = {"cvoqram": "CVOQRAM", "be": "BEQRAM", "lt": "LTQRAM", "rw": "RW", "gh": "GH", "limtdd": "LimTDD",
       "qw": "QW", "vtm": "VTM", "mozafari": "Mozafari", "lilu": "LiLuo", "lll": "LuoLiLi", "luoli": "LuoLi",
       "sgr": "SGR", "mgr": "MGR", "pgr": "PGR"}
for key, nm in PUB.items():
    for g in ("Hub", "Rand"):
        d = groups[g]
        x = d[f"pub_{key}"] / d["atlas_cnot_safe"]
        m(f"Pub{nm}{g}", r2(gm(x)), f"B40 pub_{key} / V2 atlas_cnot_safe: gm, {g} ({int(x.notna().sum())} settings)")
        m(f"PubN{nm}{g}", int(x.notna().sum()), f"settings with pub_{key}, {g}")

# Plug-in effect (B40): untransformed / transformed
PLUG = {"rw": "RW", "gh": "GH", "limtdd": "LimTDD", "qw": "QW", "vtm": "VTM", "sgr": "SGR", "mgr": "MGR", "pgr": "PGR"}
for key, nm in PLUG.items():
    b, a = B40[f"plug_{key}_base"], B40[f"plug_{key}_affine"]
    ok = b.notna() & a.notna()
    assert (a[ok] <= b[ok]).all(), f"plug-in {key} raised"
    m(f"PlugGM{nm}", r3(gm(b[ok] / a[ok])), f"B40 plug_{key}_base/plug_{key}_affine: gm")
    m(f"PlugMax{nm}", r2((b[ok] / a[ok]).max()), f"same: max")
    m(f"PlugImp{nm}", int((a[ok] < b[ok]).sum()), f"same: count affine < base")
    m(f"PlugRan{nm}", int(ok.sum()), f"same: settings where the plug-in ran")

# Classical compile time per setting: all closed candidates (CL wall_s) + new tree candidates (V2 wall_tql_new_s)
wall = CL[CL.group.isin(["own", "plugin"])].groupby(["setting_id", "M"])["wall_s"].sum().reset_index()
wall["key"] = wall["setting_id"].astype(str) + "|" + wall["M"].astype(str)
wall = wall.merge(bench[["key", "wall_tql_new_s", "family", "n"]], on="key")
wall["total"] = wall["wall_s"] + wall["wall_tql_new_s"]
m("WallMinS", f"{wall.total.min():.0f}", "CL wall_s summed per setting + V2 wall_tql_new_s: min (s)")
m("WallMaxH", f"{wall.total.max() / 3600:.1f}", "same: max (h)")
m("WallMedianMin", f"{wall.total.median() / 60:.0f}", "same: median (min)")

# Exactness: largest fidelity deficit over every simulated circuit of every experiment
def_cols = [
    1 - V2["min_fid"].min(), 1 - V2["mbu_min_fid"].min(), 1 - B40["pool_min_fid"].min(),
    1 - CS["min_fid"].min(), 1 - CS["mbu_min_fid"].min(), 1 - CH["pool_min_fid"].min(),
    1 - GF["min_fid"].min(), 1 - RR["min_fid"].min(),
]
m("MaxFidDeficit", sci(max(def_cols)), "max over V2 min_fid, mbu_min_fid; B40 pool_min_fid; CS min_fid, mbu_min_fid; CH pool_min_fid; GF min_fid; RR min_fid of (1 - fidelity)")

# --------------------------------------------------------------------------
# Section 2. Random replicates (V2 set=rep plus the original random instance of V2 set=bench)
# --------------------------------------------------------------------------
rep = V2[V2.set == "rep"][["instance_id", "n", "M", "ratio_safe", "outcome_safe", "atlas_cnot_safe", "ratio_none"]]
orig = bench[bench.family == "Random"][["instance_id", "n", "M", "ratio_safe", "outcome_safe", "atlas_cnot_safe", "ratio_none"]]
allrep = pd.concat([rep, orig], ignore_index=True)
assert len(allrep) == 80
# sd convention check against RR (closed ATLAS): RR used ddof=1?
chk = allrep.groupby(["n", "M"])["ratio_none"].agg(["mean", "std"]).reset_index().merge(RR, on=["n", "M"])
assert np.allclose(chk["mean"], chk["ratio_mean"], atol=1e-9), "closed replicate means not reproduced"
ddof = 1 if np.allclose(chk["std"], chk["ratio_sd"], atol=1e-6) else 0
cells = allrep.groupby(["n", "M"])
w, t, l = wtl(allrep["outcome_safe"])
m("RepWTL", f"{w}/{t}/{l}", "V2 rep + bench random: outcome_safe, 80 instance-settings")
m("RepLosses", l, "same: losses")
m("RepN", len(allrep), "same: instance-settings")
unanimous = int(cells["outcome_safe"].agg(lambda s: s.nunique() == 1).sum())
m("RepUnanimous", unanimous, "cells (n,M) with one outcome class in all five instances")
m("RepCells", cells.ngroups, "number of (n,M) cells")
for Mv, nm in [(16, "Sixteen"), (64, "SixtyFour"), (256, "TwoFiftySix"), (1024, "ThousandTwentyFour")]:
    d = allrep[allrep.M == Mv]
    m(f"RepWTLM{nm}", wtl_str(wtl(d["outcome_safe"])), f"replicates M={Mv}: win/tie/loss")
    m(f"RepGMM{nm}", r3(gm(d["ratio_safe"])), f"replicates M={Mv}: gm ratio_safe")
    m(f"RepMinM{nm}", r3(d["ratio_safe"].min()), f"replicates M={Mv}: min ratio_safe")
    m(f"RepMaxM{nm}", r3(d["ratio_safe"].max()), f"replicates M={Mv}: max ratio_safe")
cm = cells["ratio_safe"].mean()
m("RepCellMeanMinMSixteen", r2(cm.xs(16, level="M").min()), "replicates M=16: smallest cell mean")
m("RepCellMeanMaxMSixteen", r2(cm.xs(16, level="M").max()), "replicates M=16: largest cell mean")
m("RepCellMeanMinMSixtyFour", r3(cm.xs(64, level="M").min()), "replicates M=64: smallest cell mean")
m("RepCellMeanMaxMSixtyFour", r3(cm.xs(64, level="M").max()), "replicates M=64: largest cell mean")
csd = cells["ratio_safe"].std(ddof=ddof)
m("RepSdMaxMSixteen", r3(csd.xs(16, level="M").max()), f"replicates M=16: largest cell sd (ddof={ddof})")
relsd = cells["atlas_cnot_safe"].std(ddof=ddof) / cells["atlas_cnot_safe"].mean()
m("RepRelSdMax", r3(relsd.max()), "replicates: largest relative sd of ATLAS CNOT per cell")
m("RepRelSdMaxLargeM", r3(relsd[relsd.index.get_level_values("M") >= 64].max()), "same, M >= 64")
m("RepLowerCount", int((V2[V2.set == "rep"].atlas_cnot_safe < V2[V2.set == "rep"].atlas_closed).sum()),
  "V2 rep: atlas_cnot_safe < atlas_closed")
m("RepLowerMinFactor", r3((V2[V2.set == "rep"].atlas_cnot_safe / V2[V2.set == "rep"].atlas_closed).min()),
  "V2 rep: min atlas_cnot_safe/atlas_closed")
# per-cell table rows
rowtex = []
for (n, Mv), d in cells:
    o = wtl(d["outcome_safe"])
    rowtex.append(f"{n} & {Mv} & {d.ratio_safe.mean():.3f} & {d.ratio_safe.std(ddof=ddof):.3f} & "
                  f"{d.ratio_safe.min():.3f} & {d.ratio_safe.max():.3f} & {o[0]}/{o[1]}/{o[2]} \\\\")
m("RepTableRows", "%\n" + "\n".join(rowtex) + "\n", "per (n,M) cell: mean, sd, min, max of ratio_safe; W/T/L")

# --------------------------------------------------------------------------
# Section 3. Chen et al. instances (V2 set=chen; published columns where reported)
# --------------------------------------------------------------------------
ch = V2[V2.set == "chen"].copy()
m("ChenNInstances", len(ch), "V2 set=chen: rows")
m("ChenUnchanged", int((ch.atlas_cnot_safe == ch.atlas_closed).sum()), "V2 chen: atlas_cnot_safe == atlas_closed")
pub = ch[ch.chen_be_tof.notna()].copy()
m("ChenNPub", len(pub), "V2 chen: rows with chen_be_tof")
m("ChenTofLe", int(pub.atlas_tof_le_chen_safe.astype(bool).sum()), "atlas_tof_le_chen_safe true")
m("ChenTofLt", int((pub.atlas_toffoli_safe < pub.chen_be_tof).sum()), "atlas_toffoli_safe < chen_be_tof")
m("ChenTofEq", int((pub.atlas_toffoli_safe == pub.chen_be_tof).sum()), "atlas_toffoli_safe == chen_be_tof")
m("ChenClifMin", r2(pub.atlas_over_chen_clif_safe.min()), "atlas_over_chen_clif_safe: min")
m("ChenClifMax", r2(pub.atlas_over_chen_clif_safe.max()), "atlas_over_chen_clif_safe: max")
rot_more = ~pub.atlas_rot_le_chen_half_safe.astype(bool)
m("ChenRotMore", int(rot_more.sum()), "not atlas_rot_le_chen_half_safe: count")
m("ChenRotMaxRatio", f"{(pub.atlas_rot_safe / pub.chen_be_rot_half).max():.1f}", "atlas_rot_safe/chen_be_rot_half: max")
SRC = {"chemical": "Mol", "F2": "Ftwo", "random": "Rand"}
for src, nm in SRC.items():
    d = pub[pub.family == src]
    m(f"ChenN{nm}", len(d), f"chen published, family={src}: rows")
    m(f"ChenTofLe{nm}", int(d.atlas_tof_le_chen_safe.astype(bool).sum()), f"family={src}: Toffoli <= BE")
    m(f"ChenClifMin{nm}", r2(d.atlas_over_chen_clif_safe.min()), f"family={src}: min CNOT/Clifford")
    m(f"ChenClifMax{nm}", r2(d.atlas_over_chen_clif_safe.max()), f"family={src}: max CNOT/Clifford")
    m(f"ChenAncMin{nm}", int(d.atlas_anc_total_safe.min()), f"family={src}: min atlas_anc_total_safe")
    m(f"ChenAncMax{nm}", int(d.atlas_anc_total_safe.max()), f"family={src}: max atlas_anc_total_safe")
m("ChenBudgetMean", r2(CB.v2_budget_factor.mean()), "CB v2_budget_factor: arithmetic mean")
m("ChenAncMinAll", int(pub.atlas_anc_total_safe.min()), "chen published: min atlas_anc_total_safe")
m("ChenAncMaxAll", int(pub.atlas_anc_total_safe.max()), "chen published: max atlas_anc_total_safe")
m("ChenBudgetMax", r2(CB.v2_budget_factor.max()), "CB v2_budget_factor: max")
m("ChenBudgetEq", int((CB.v2_budget_factor == 1).sum()), "CB v2_budget_factor == 1: count")
m("ChenBudgetFeasible", int(CB.v2_budget_cnot.notna().sum()), "CB v2_budget_cnot not null: count")
m("ChenBudgetN", len(CB), "CB rows")
oz = ch[ch.instance_id.astype(str).str.contains("ozone", case=False)]
if len(oz) == 1:
    m("ChenOzoneCnot", int(oz.atlas_cnot_safe.iloc[0]), "V2 chen ozone: atlas_cnot_safe")

# --------------------------------------------------------------------------
# Section 4. AND-cost sensitivity (V2 sets bench, c6, c5, c4)
# --------------------------------------------------------------------------
CN = {8: "Eight", 6: "Six", 5: "Five", 4: "Four"}
for c, nm in CN.items():
    if c == 8:
        d = bench
        m(f"SensUClosed{nm}", wtl_str(wtl(d.outcome_none)), "V2 bench outcome_none (closed), unitary")
        m(f"SensUMain{nm}", wtl_str(wtl(d.outcome_safe)), "V2 bench outcome_safe, unitary")
        m(f"SensUGMClosed{nm}", r3(gm(d.ratio_none)), "V2 bench ratio_none gm")
        m(f"SensUGMMain{nm}", r3(gm(d.ratio_safe)), "V2 bench ratio_safe gm")
        continue
    d = V2[V2.set == f"c{c}"]
    for cls, tag in [("unitary", "U"), ("mbu", "B")]:
        m(f"Sens{tag}Closed{nm}", wtl_str(wtl(d[f"outcome_{cls}_none"])), f"V2 c{c} outcome_{cls}_none")
        m(f"Sens{tag}Main{nm}", wtl_str(wtl(d[f"outcome_{cls}_safe"])), f"V2 c{c} outcome_{cls}_safe")
        m(f"Sens{tag}GMClosed{nm}", r3(gm(d[f"ratio_{cls}_none"])), f"V2 c{c} ratio_{cls}_none gm")
        m(f"Sens{tag}GMMain{nm}", r3(gm(d[f"ratio_{cls}_safe"])), f"V2 c{c} ratio_{cls}_safe gm")
        m(f"Sens{tag}LossesMain{nm}", wtl(d[f"outcome_{cls}_safe"])[2], f"V2 c{c} outcome_{cls}_safe losses")
    # largest ATLAS reduction relative to c = 8
    j = d[["instance_id", "M", "atlas_cnot_safe"]].merge(bench[["instance_id", "M", "atlas_cnot_safe"]],
                                                       on=["instance_id", "M"], suffixes=("", "_8"))
    m(f"SensRed{nm}", r3((j.atlas_cnot_safe_8 / j.atlas_cnot_safe).max()), f"max atlas_cnot_safe(c=8)/atlas_cnot_safe(c={c})")
    m(f"SensLower{nm}", int((d.atlas_cnot_safe < d.atlas_closed).sum()), f"V2 c{c}: atlas_cnot_safe < atlas_closed")
    m(f"SensHigher{nm}", int((d.atlas_cnot_safe > d.atlas_closed).sum()), f"V2 c{c}: atlas_cnot_safe > atlas_closed")
    m(f"SensUnsafeHigher{nm}", int((d.atlas_cnot_GPF > d.atlas_closed).sum()), f"V2 c{c}: atlas_cnot_GPF > atlas_closed")
c5 = V2[V2.set == "c5"]
loss5 = c5[c5.outcome_mbu_safe == "loss"].sort_values("ratio_mbu_safe")
for k, (_, row) in enumerate(loss5.iterrows()):
    tag = "ABC"[k]
    m(f"SensFiveLoss{tag}Ratio", r3(row.ratio_mbu_safe), "V2 c5 measurement-based loss: ratio_mbu_safe")
    m(f"SensFiveLoss{tag}N", int(row.n), "its n")
    m(f"SensFiveLoss{tag}M", int(row.M), "its M")
    m(f"SensFiveLoss{tag}Fam", str(row.family), "its family")
mbu = V2[V2.set.isin(["c4", "c5"])]
m("MbuCircuits", int(mbu.mbu_circuits.sum()), "V2 c4+c5: mbu_circuits summed")
m("MbuFidDeficit", sci(1 - mbu.mbu_min_fid.min()), "V2 c4+c5: 1 - min mbu_min_fid")

# --------------------------------------------------------------------------
# Section 5. Tree-loader refinements (V2 set=bench): G, P, F and combinations
# --------------------------------------------------------------------------
CFG = {"G": "G", "P": "P", "F": "F", "GP": "GP", "GF": "GF", "PF": "PF", "GPF": "GPF", "safe": "Main"}
for col, nm in CFG.items():
    fac = bench[f"atlas_cnot_{col}"] / bench["atlas_closed"]
    m(f"Cfg{nm}HubGM", r3(gm(fac[hub])), f"V2 bench Hubbard: gm atlas_cnot_{col}/atlas_closed")
    m(f"Cfg{nm}HubMin", r3(fac[hub].min()), f"same: min")
    m(f"Cfg{nm}Lower", int((fac < 1).sum()), f"V2 bench: atlas_cnot_{col} < atlas_closed")
    m(f"Cfg{nm}Higher", int((fac > 1).sum()), f"V2 bench: atlas_cnot_{col} > atlas_closed")
    m(f"Cfg{nm}WTL", wtl_str(wtl(bench[f"ratio_{col}"].map(outcome))), f"V2 bench ratio_{col}: W/T/L")
    m(f"Cfg{nm}GM", r3(gm(bench[f"ratio_{col}"])), f"V2 bench ratio_{col}: gm")
m("GuardSteerBench", int(bench.guarded_search_worse_than_guarded_old_endpoint.notna().sum()),
  "V2 bench: guarded_search_worse_than_guarded_old_endpoint non-empty (lists the affected candidates)")
m("GuardSteerChen", int(ch.guarded_search_worse_than_guarded_old_endpoint.notna().sum()),
  "V2 chen: same column, non-empty")

# --------------------------------------------------------------------------
# Section 6. Frontier, budgets and non-Clifford criterion (FR)
# --------------------------------------------------------------------------
for pre, nm in [("closed", "Closed"), ("v2", "Main")]:
    for g, fam in FAM.items():
        d = FR[FR.family == fam]
        for a in (0, 2, 4, 8, 9, 40):
            pen = d[f"{pre}_budget{a}_penalty"]
            m(f"Pen{nm}{g}A{['Zero','Two','Four','Eight','Nine','Forty'][[0,2,4,8,9,40].index(a)]}",
              r3(pen.mean()), f"FR {pre}_budget{a}_penalty: mean over feasible, {fam}")
        for a, an in [(0, "Zero"), (2, "Two"), (4, "Four")]:
            m(f"Feas{nm}{g}A{an}", int(d[f"{pre}_budget{a}_cnot"].notna().sum()), f"FR {pre}_budget{a}_cnot feasible, {fam}")
        m(f"Anc{nm}{g}Min", int(d[f"{pre}_anc_total"].min()), f"FR {pre}_anc_total: min, {fam}")
        m(f"Anc{nm}{g}Max", int(d[f"{pre}_anc_total"].max()), f"FR {pre}_anc_total: max, {fam}")
    m(f"NcDiffers{nm}", int(FR[f"{pre}_ncopt_differs"].astype(bool).sum()), f"FR {pre}_ncopt_differs: count")
    m(f"NcSaveMean{nm}", r3(-FR[f"{pre}_ncopt_dnc"].mean()), f"FR -{pre}_ncopt_dnc: mean over 40")
    m(f"NcSaveMax{nm}", r3(-FR[f"{pre}_ncopt_dnc"].min()), f"FR -{pre}_ncopt_dnc: max")
    m(f"NcCostMean{nm}", r3(FR[f"{pre}_ncopt_dcnot"].mean()), f"FR {pre}_ncopt_dcnot: mean over 40")
    m(f"NcCostMax{nm}", r3(FR[f"{pre}_ncopt_dcnot"].max()), f"FR {pre}_ncopt_dcnot: max")
    m(f"FrontMin{nm}", int(FR[f"{pre}_frontier_size"].min()), f"FR {pre}_frontier_size: min")
    m(f"FrontMax{nm}", int(FR[f"{pre}_frontier_size"].max()), f"FR {pre}_frontier_size: max")
    m(f"FrontMean{nm}", r2(FR[f"{pre}_frontier_size"].mean()), f"FR {pre}_frontier_size: mean")
m("FrontTreeMembers", int((FR.v2_frontier_v2_members > 0).sum()), "FR v2_frontier_v2_members > 0: count")

# --------------------------------------------------------------------------
# Section 7. Scaling of the untransformed tree loader (SC)
# --------------------------------------------------------------------------
m("ScNCircuits", len(SC), "SC rows")
m("ScNInstances", len(SC) // 2, "SC rows / 2 (two tree rules per instance)")
m("ScNSizes", SC.M.nunique(), "SC distinct M")
for st, nm in [("benchmark", "Bench"), ("chen", "Chen"), ("synthetic", "Synthetic")]:
    m(f"ScN{nm}", int((SC.set == st).sum()) // 2, f"SC set={st}: rows / 2 (supports)")
m("ScMMin", int(SC.M.min()), "SC M min")
m("ScMMax", int(SC.M.max()), "SC M max")
m("ScNMin", int(SC.n.min()), "SC n min")
m("ScNMax", int(SC.n.max()), "SC n max")
m("ScDMin", int(SC.D.min()), "SC D min")
m("ScDMax", int(SC.D.max()), "SC D max")
m("ScAbove", int((~SC.within_cor3.astype(bool)).sum()), "SC within_cor3 false: count")
m("ScMaxOverBound", r2(SC.cnot_over_cor3.max()), "SC cnot_over_cor3: max")
# per instance, the cheaper of the two tree rules (as in the README of the experiment)
best = SC.loc[SC.groupby(["set", "instance"])["cnot"].idxmin()]
pos = best[best.thm8_lower > 0]
m("ScThmPosInstances", len(pos), "SC thm8_lower > 0: instances")
m("ScBelowThm", int((~SC.above_thm8.astype(bool)).sum()), "SC above_thm8 false: count (all circuits)")
m("ScThmRatioMin", f"{(pos.cnot / pos.thm8_lower).min():.0f}", "SC cheaper rule per instance, cnot/thm8_lower where positive: min")
m("ScThmRatioMax", f"{(pos.cnot / pos.thm8_lower).max():.0f}", "same: max")
hb = best[(best.set == "benchmark") & (best.family == "Hubbard")]
m("ScPerTermHubMin", f"{hb.cnot_per_term.min():.1f}", "SC cheaper rule, benchmark Hubbard cnot_per_term: min")
m("ScPerTermHubMax", f"{hb.cnot_per_term.max():.1f}", "same: max")
sy = best[best.set == "synthetic"]
m("ScPerTermSynMin", f"{sy.cnot_per_term.min():.1f}", "SC cheaper rule, synthetic cnot_per_term: min")
m("ScPerTermSynMax", f"{sy.cnot_per_term.max():.1f}", "same: max")
bo = best.cnot_over_cor3
for st, nm in [("benchmark", "Bench"), ("chen", "Chen"), ("synthetic", "Syn")]:
    d = best[best.set == st].cnot_over_cor3
    m(f"ScOver{nm}Min", r2(d.min()), f"SC cheaper rule, set={st}: min cnot_over_cor3")
    m(f"ScOver{nm}Max", r2(d.max()), f"same: max")

# --------------------------------------------------------------------------
# Section 8. GF(2) pre-transform study (GF)
# --------------------------------------------------------------------------
gh = GF[(GF.loader.str.upper().str.startswith("TQ")) & (GF.family == "Hubbard")]
m("GfHubN", len(gh), "GF TQ-L Hubbard rows")
m("GfHubRG", int(gh.rank_greedy_beats_greedy.astype(bool).sum()), "GF TQ-L Hubbard rank_greedy_beats_greedy")
k = gh.best_over_greedy.idxmin()
m("GfHubBestFactor", r3(gh.best_over_greedy.min()), "GF TQ-L Hubbard best_over_greedy: min")
m("GfHubBestN", int(GF.loc[k, "n"]), "its n")
m("GfHubBestM", int(GF.loc[k, "M"]), "its M")
m("GfHubBestGreedy", int(GF.loc[k, "cnot_greedy"]), "its cnot_greedy")
m("GfHubBestCnot", int(GF.loc[k, "best_cnot"]), "its best_cnot")
rw60 = GF[(GF.loader.str.upper().str.startswith("RW")) & (GF.family != "Hubbard") & (GF.n == 60)]
m("GfRwSixtyN", len(rw60), "GF RW random n=60 rows")
m("GfRwSixtyEchelonPays", int(rw60.rref_beats_none.astype(bool).sum()), "GF RW n=60 rref_beats_none")
m("GfRwSixtyXorBest", int(rw60.rref_xref_beats_greedy.astype(bool).sum()), "GF RW n=60 rref_xref_beats_greedy")
m("GfRwSixtyFactorMin", r3(rw60.best_over_greedy.min()), "GF RW n=60 best_over_greedy min")
m("GfRwSixtyFactorMax", r3(rw60.best_over_greedy.max()), "GF RW n=60 best_over_greedy max")
small = GF[(GF.family != "Hubbard") & (GF.n >= 8) & (GF.n <= 30)]
m("GfSmallEchelonPays", int(small.echelon_any_beats_greedy.astype(bool).sum()), "GF random 8<=n<=30 echelon_any_beats_greedy")

# --------------------------------------------------------------------------
# Appendix table: the 40 settings
# --------------------------------------------------------------------------
PRETTY = {"TQL+rg": "TQ-L\\,rg", "TQL+rx": "TQ-L\\,rx", "TQL+rx/flip": "TQ-L\\,rx\\,f",
          "TQL+w@closed": "TQ-L\\,w$^\\ast$", "TQL+f@closed": "TQ-L\\,fo$^\\ast$",
          "vtm+w": "VTM\\,+\\,$T$", "rw+w": "RW\\,+\\,$T$", "qw+w": "QW\\,+\\,$T$", "rw0": "RW",
          "CVOXOR+w": "CVO-XOR\\,+\\,$T$"}
SHORT = {"Vilmart-Ty-Mang": "VTM", "Rupprecht-Wolk": "RW", "Quantum walks": "QW", "Gleinig-Hoefler": "GH",
         "LimTDD": "LimTDD"}
rows = []
for _, r in bench.sort_values(["family", "n", "M"]).iterrows():
    c = str(r.atlas_candidate_safe)
    assert c in PRETTY, c
    rows.append(f"{r.family} & {int(r.n)} & {int(r.M)} & {SHORT[r.best_published_method]} & "
                f"{int(r.best_published)} & {int(r.atlas_closed)} & {int(r.atlas_cnot_safe)} & "
                f"{PRETTY[c]} & {r.ratio_safe:.3f} \\\\")
m("SettingsTableRows", "%\n" + "\n".join(rows) + "\n", "V2 bench: per-setting rows")

# --------------------------------------------------------------------------
header = [
    "% experimental_macros.tex -- GENERATED by paper/scripts/make_macros.py; do not edit by hand.",
    "% Every macro aggregates existing columns of the experiment CSVs; the comment names file, column and aggregation.",
    f"% replicate sd convention: ddof={ddof}",
]
OUT.write_text("\n".join(header + LINES) + "\n")
print(f"wrote {len(LINES)} macros to {OUT.relative_to(ROOT)}")

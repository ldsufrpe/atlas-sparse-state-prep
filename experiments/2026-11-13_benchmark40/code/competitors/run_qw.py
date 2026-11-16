"""Runner `qw`: quantum walks of Gonzales et al. (arXiv:2405.20273v3, npj QI 11, 143 (2025)), port of
the report-package re-implementation `qwalk_sparse_sp.py` (unchanged except where marked
`# [port 2026-11-13]`). The report driver of the published-form runs is kept as
`report_run_qw.py` (verbatim copy of `codigo_concorrentes/run_qw.py`, renamed so that this module
can take the name `run_qw.py` required by INTERFACE.md).

Published-form variants (as in report_run_qw.py, labels of gonzales_quantum_walks_resultados.csv):
  "QW MHS Nonlinear"         Alg. 2; min CNOT over the two target rules (Alg.-2 target = least
                              frequent MHS bit; re-chosen target = fewest actual controls); the
                              Alg.-2 target wins ties (report: min(..., key=cnot) over (False, True)).
  "QW MHS Linear"            MHS Linear (linear walk graph).
  "QW Greedy(MHS) Combined"  Alg. 3 greedy insertion started from the MHS-Linear order; kept if its
                              CNOT count <= MHS Linear, else MHS Linear. Run only for M <= 128
                              (report: classical cost).
The competitor value of a setting is the minimum CNOT over the returned variants
(column "Quantum walks (original)" of atlas_results_40_settings.csv).

Plug-in rule (report appendix: "as an ATLAS plug-in, Greedy for M<=64, Nonlinear for all M"):
  cost(P, n) = min CNOT over the candidates, in this order (first minimum wins ties):
    1. MHS Nonlinear, Alg.-2 target      (all M)
    2. MHS Nonlinear, re-chosen target   (all M)
    3. Greedy(MHS) Combined              (only if M <= GC_MAX_M_PLUGIN = 64)
  build(P, A, n) builds and simulates the same argmin candidate, so build()['cnot'] == cost().
  On an untransformed support this equals the competitor value whenever MHS Linear is not the
  minimum (true in all 40 report settings: MHS Linear never wins).

Determinism: no randomness and no wall-clock budget in cost/build/run. The walk orders break ties
by the index of a state in P, so the count depends on the ORDER of P (settings.load_support fixes it).
The wall-clock caps of the report's transform searches (greedy_affine / greedy_affine_v, not used
here) were replaced by evaluation caps. See PORT_NOTES_qw.md.
"""
import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
from _bootstrap import REF_PATH  # noqa: F401
import numpy as np
from sparse_sp_benchmark import fidelity

import qwalk_sparse_sp as qw

METHOD = "Quantum walks (Gonzales et al.)"
GC_MAX_M_COMPETITOR = 128   # report_run_qw.py: Greedy(MHS) Combined only for M <= 128
GC_MAX_M_PLUGIN = 64        # report appendix: Greedy only for M <= 64 as plug-in
PLUGIN_VARIANT = ("QW plug-in: min CNOT of {MHS Nonlinear (Alg.-2 target), MHS Nonlinear (re-chosen target)} "
                  "and, for M <= 64, Greedy(MHS) Combined; first minimum in that order wins ties")
LABEL_NL, LABEL_L, LABEL_GC = "QW MHS Nonlinear", "QW MHS Linear", "QW Greedy(MHS) Combined"


# ---------------------------------------------------------------------------- candidates
def _cand(P, n, walks, name):
    ops, root, rb, c = qw.convert(P, n, walks)
    return dict(name=name, walks=walks, ops=ops, root=root, rb=rb, c=c, cnot=int(c.cx))


def _nl_candidates(P, n):
    """MHS Nonlinear with the Alg.-2 target (retarget=False) and the re-chosen target (retarget=True)."""
    return [_cand(P, n, qw.mhs_order(P, n, retarget=rt), "MHS Nonlinear, " + ("re-chosen target" if rt else "Alg.2 target"))
            for rt in (False, True)]


def _linear_and_gc(P, n):
    """MHS Linear candidate and the Greedy(MHS) Combined choice (greedy insertion if <= linear)."""
    wl = qw.mhs_order(P, n, linear=True)
    lin = _cand(P, n, wl, "MHS Linear")
    wg = qw.greedy_insertion(P, n, qw.linear_path_from_walks(wl, len(P)))
    gre = _cand(P, n, wg, "Greedy insertion (initial order MHS Linear)")
    gc = gre if gre["cnot"] <= lin["cnot"] else lin
    return lin, gre, gc


def _simulate(P, A, n, cd):
    st = qw.forward_simulate(P, A, n, cd["ops"], cd["root"], cd["rb"], cd["walks"])
    return st, float(fidelity(st, P, A, n))


def _row(label, cd, P, A, n, simulate, notes):
    d = cd["c"].d(); fid = None
    if simulate:
        _, fid = _simulate(P, A, n, cd)
    return dict(variant=label, cnot=int(d["cnot"]), toffoli=int(d["toffoli"]), rot=int(d["rot"]), anc=int(d["anc"]),
                simulated=bool(simulate), fid=fid, clean=None,
                notes=notes + "; real CRy walks (no CRz/CP), CX propagated backwards; anc = k-1 clean AND ancillas "
                              "for a k-controlled gate (ancillas not simulated: multi-controlled gates applied ideally, clean=None); "
                              "tcount = 4 x AND")


# ---------------------------------------------------------------------------- published form
def run(P, A, n, simulate=True, gc_max_m=GC_MAX_M_COMPETITOR):
    """All variants of report_run_qw.py, published form (no affine transform)."""
    P = [int(x) for x in P]; A = np.asarray(A, float); M = len(P); rows = []
    nl = _nl_candidates(P, n)
    best = min(nl, key=lambda c: c["cnot"])          # first minimum = Alg.-2 target on ties (as the report)
    alt = max(c["cnot"] for c in nl)
    rows.append(_row(LABEL_NL, best, P, A, n, simulate,
                     f"Alg.2 MHS Nonlinear; {best['name']}; CX of the other target rule={alt}"))
    if M <= gc_max_m:
        lin, gre, gc = _linear_and_gc(P, n)
    else:
        lin = _cand(P, n, qw.mhs_order(P, n, linear=True), "MHS Linear"); gre = gc = None
    rows.append(_row(LABEL_L, lin, P, A, n, simulate, "MHS Linear (linear walk graph)"))
    if gc is not None:
        note = (f"Alg.3 greedy insertion (initial order MHS Linear) chosen; MHS Linear={lin['cnot']}" if gc is gre
                else f"MHS Linear chosen; greedy insertion={gre['cnot']}")
        rows.append(_row(LABEL_GC, gc, P, A, n, simulate, note))
    return rows


def competitor_value(rows):
    """Competitor CNOT of the setting: min over the published-form variants."""
    return min(r["cnot"] for r in rows)


# ---------------------------------------------------------------------------- plug-in
def _plugin_select(P, n, gc_max_m=GC_MAX_M_PLUGIN):
    P = [int(x) for x in P]
    cands = _nl_candidates(P, n)
    if len(P) <= gc_max_m:
        _, _, gc = _linear_and_gc(P, n)
        gc = dict(gc, name="Greedy(MHS) Combined: " + gc["name"])
        cands.append(gc)
    best = cands[0]
    for c in cands[1:]:
        if c["cnot"] < best["cnot"]:
            best = c
    return best, cands


def cost(P, n):
    """Exact CNOT count of the plug-in variant (PLUGIN_VARIANT) on support P."""
    return int(_plugin_select(P, n)[0]["cnot"])


def build(P, A, n, simulate=True):
    """Plug-in circuit on support P (same selection as cost); adds 'state' when simulated."""
    P = [int(x) for x in P]; A = np.asarray(A, float)
    best, cands = _plugin_select(P, n)
    d = best["c"].d()
    out = dict(variant="QW plug-in (" + best["name"] + ")", cnot=int(d["cnot"]), toffoli=int(d["toffoli"]),
               rot=int(d["rot"]), anc=int(d["anc"]), simulated=bool(simulate), fid=None, clean=None,
               notes="candidates: " + ", ".join(f"{c['name']}={c['cnot']}" for c in cands)
                     + "; ancillas not simulated (clean=None)")
    if simulate:
        st, fid = _simulate(P, A, n, best)
        out["state"] = st; out["fid"] = fid
    return out


if __name__ == "__main__":
    from settings import load_support
    P, A, n = load_support("hub16", 16, "topM")
    for r in run(P, A, n):
        print(r["variant"], r["cnot"], r["toffoli"], r["rot"], r["anc"], r["fid"])
    b = build(P, A, n)
    print("plug-in", b["variant"], b["cnot"], cost(P, n), b["fid"])

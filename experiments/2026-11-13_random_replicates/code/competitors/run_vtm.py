"""Runner `vtm`: Vilmart, Ty & Mang (arXiv:2508.05386v3), port of the report-package
re-implementation `vtm_sparse_sp.py` (unchanged except where marked `# [port 2026-11-13]`);
the report's plug-in search is `vtm_affine.py` (not used here; the experiment driver runs the
transform search on top of `cost`).

Published-form variants (vilmart_ty_mang_benchmark.csv / vilmart_ty_mang_n_grande.csv):
  "Vilmart-Ty-Mang (unitary)"           every CCX kept as a unitary Toffoli (6 CNOT, 1 Toffoli)
  "Vilmart-Ty-Mang (adaptive Toffoli)"  every CCX replaced by H + measurement + classically
                                        controlled CZ (mid-circuit measurement), counted 1 CNOT
                                        (worst case) and 0 Toffoli
Both rows come from ONE circuit: `vtm_sparse_sp.best_circuit` picks, among 2 PLUQ pivot rules x
9 column orders (amp = order of P, sorted, weight, rand0..rand5 drawn with default_rng(0)), the
circuit with minimal (unitary CNOT, depth); the adaptive row is that same circuit re-costed.
Column "Vilmart-Ty-Mang (original)" of atlas_results_40_settings.csv = the unitary variant.

Plug-in (PLUGIN_VARIANT = unitary): cost(P, n) = min over the same 18 free choices of the unitary
CNOT count (= best_circuit(P)[0]['cnot']); build(P, A, n) = best_circuit(P, A) unitary circuit.
The CNOT count does not depend on the amplitudes (they only set W-state angles and Z gates), so
cost() evaluates the circuits with dummy amplitudes; build() uses the real ones, so its depth
tie-break may pick another choice with the SAME CNOT count (cost == build['cnot'] always).
Column "VTM + affine" of atlas_results_40_settings.csv uses the unitary variant
(vtm_unitario_afim_benchmark.csv); vtm_afim_benchmark.csv is an adaptive-variant plug-in run
that the table does not use. See PORT_NOTES_vtm.md.

Determinism: no wall-clock budget; the random column orders use default_rng(0) per call
(report: seed=0); the measurement outcomes of the adaptive simulation use default_rng(123) per
call (report: one rng(123) shared across the whole run; outcomes never change a count).
The count depends on the ORDER of P (order 'amp' = identity, and the random permutations index P).
"""
import math

import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
from _bootstrap import REF_PATH  # noqa: F401
import numpy as np

import vtm_sparse_sp as V

METHOD = "Vilmart-Ty-Mang"
LABEL_U, LABEL_A = "Vilmart-Ty-Mang (unitary)", "Vilmart-Ty-Mang (adaptive Toffoli)"
REPORT_LABEL = {LABEL_U: "Vilmart-Ty-Mang (unitario)", LABEL_A: "Vilmart-Ty-Mang (Toffoli adaptativo)"}
PLUGIN_VARIANT = LABEL_U
SEED_ORDERS = 0       # V.best_circuit(seed=0)
SEED_OUTCOMES = 123   # measurement outcomes of the adaptive-variant simulation

_REF = None


def _ref():
    global _REF
    if _REF is None:
        _REF = V.load_ref()
    return _REF


def _common(inf, P, choice):
    return (f"Thm10=Cor4+Thm1; free choice={choice} (best of 2 pivot rules x 9 column orders, key (unitary CNOT, depth)); "
            f"rank(M)={inf['rank']}; native: CRY={inf['ncry']}, CX(W)={inf['ncx_w']}, CX(perm)={inf['ncx_perm']}, "
            f"CCX={inf['nccx']}=s-rank; m=max(s,n)={P['m']}; anc=m-n")


def run(P, A, n, simulate=True):
    """Both report variants (unitary, adaptive Toffoli) of the best_circuit choice, published form."""
    keys = [int(x) for x in P]; a = np.asarray(A, float)
    u, ad, inf, PP, Wg, perm, choice = V.best_circuit(keys, a, n, seed=SEED_ORDERS)
    common = _common(inf, PP, choice)
    fu = cu = fa = ca = None
    if simulate:
        ref = _ref()
        f, j = V.check(ref, V.simulate(ref, Wg, perm), keys, a, n)
        fu, cu = float(f), bool(j < 1e-10)
        rng = np.random.default_rng(SEED_OUTCOMES); fs = []; js = []
        for o in (0, 1, "r"):
            f, j = V.check(ref, V.simulate(ref, Wg, perm, adaptive_outcome=o, rng=rng), keys, a, n)
            fs.append(f); js.append(j)
        fa, ca = float(min(fs)), bool(max(js) < 1e-10)
    rows = [dict(variant=LABEL_U, cnot=int(u["cnot"]), toffoli=int(u["toffoli"]), rot=int(u["rot"]), anc=int(u["anc"]),
                 simulated=bool(simulate), fid=fu, clean=cu, depth=int(u["depth"]), tcount=int(u["tcount"]),
                 notes=common + "; CCX = 6 CNOT, 1 Toffoli (target ends in |0>)"),
            dict(variant=LABEL_A, cnot=int(ad["cnot"]), toffoli=0, rot=int(ad["rot"]), anc=int(ad["anc"]),
                 simulated=bool(simulate), fid=fa, clean=ca, depth=int(ad["depth"]), tcount=int(ad["tcount"]),
                 notes=common + "; each CCX -> H + mid-circuit measurement + classically controlled CZ, counted 1 CNOT "
                                "(worst case), 0 Toffoli; simulated with outcomes 0, 1, random (min fid)")]
    return rows


def competitor_value(rows):
    """Competitor CNOT of the setting as in the report table: the unitary variant."""
    return [r for r in rows if r["variant"] == LABEL_U][0]["cnot"]


def cost(P, n):
    """Exact unitary CNOT count of the plug-in (min over the 18 free choices of best_circuit)."""
    keys = [int(x) for x in P]
    dummy = np.full(len(keys), 1.0 / math.sqrt(len(keys)))
    return int(V.best_circuit(keys, dummy, n, seed=SEED_ORDERS)[0]["cnot"])


def build(P, A, n, simulate=True):
    """Unitary VTM circuit of best_circuit(P, A); adds 'state' (all qubits incl. ancillas) when simulated."""
    keys = [int(x) for x in P]; a = np.asarray(A, float)
    u, ad, inf, PP, Wg, perm, choice = V.best_circuit(keys, a, n, seed=SEED_ORDERS)
    out = dict(variant=LABEL_U, cnot=int(u["cnot"]), toffoli=int(u["toffoli"]), rot=int(u["rot"]), anc=int(u["anc"]),
               simulated=bool(simulate), fid=None, clean=None, depth=int(u["depth"]),
               notes=_common(inf, PP, choice) + "; plug-in = unitary variant")
    if simulate:
        ref = _ref(); st = V.simulate(ref, Wg, perm)
        f, j = V.check(ref, st, keys, a, n)
        out.update(state=st, fid=float(f), clean=bool(j < 1e-10))
    return out


if __name__ == "__main__":
    from settings import load_support
    P, A, n = load_support("hub16", 16, "topM")
    for r in run(P, A, n):
        print(r["variant"], r["cnot"], r["toffoli"], r["rot"], r["anc"], r["fid"], r["clean"])
    b = build(P, A, n)
    print("plug-in", b["cnot"], cost(P, n), b["fid"], b["clean"])

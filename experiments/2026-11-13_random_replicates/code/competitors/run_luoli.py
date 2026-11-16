"""Runner for Luo & Li, 'Sparse Quantum State Preparation with Sublinear T-Count' (arXiv:2608.00414),
as re-implemented in the report script `luo_li_sparse_sp.py` (own W_S in place of Lemma 6; Lemma 7 not
implemented, label state by Mottonen/UCRy or by an angle QROAM -- see that file's docstring).

The report package has no driver for this method; this runner is written from `prepare(...)` and from
the parameters stated in the report CSVs (`luoli_resultados.csv`, `luoli_n_grande.csv`):
  eps = 1e-3 (rotation-synthesis budget), eraser threshold thr = n^1.5 log2 n,
  'minCNOT' = obj 'cnot' (label state by Mottonen/UCRy), 'minT' = obj 'T' (angle QROAM + phase gradient).

Variant protocol (the report ran a different variant set for small and large n):
  n <= 20 (luoli_resultados.csv):
    - Thm9+Lemma10 (minCNOT), Thm9+Lemma10 (minT)                       for every s
    - Thm9+Lemma11 c=ceil(sqrt n) (minCNOT / minT)                       only when s > thr
    - Thm9+Lemma11 c optimised (minCNOT / minT)                          only when s > thr
  n >= 24 (luoli_n_grande.csv):
    - Thm9 (minCNOT), Thm9 (minT): eraser Lemma 10 if s <= thr, else Lemma 11 with c optimised
'c optimised' = the c in C_OPT_GRID that minimises the variant's objective (cnot, T) for minCNOT and
(T, cnot) for minT, first c on ties. Only r = ceil(log2(s/c)) enters the circuit. The grid
{1,2,4,8,16,32} is inferred: it reproduces every c the report lists, and c = 64 (outside the grid)
would beat the report's choice on hub20, M=512, so the report's grid stopped at 32.
The method has no randomness (the report's total-function check `eraser_total_test` uses
np.random.default_rng(0); it is not part of the circuit) and no wall-clock budget.
"""
import math

import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
import luo_li_sparse_sp as LL
from sparse_sp_benchmark import fidelity

METHOD = "Luo-Li (T-count)"
KEY = "luoli"
SMALL_N_MAX = 20
EPS = 1e-3
C_OPT_GRID = (1, 2, 4, 8, 16, 32)
OBJS = (("minCNOT", "cnot"), ("minT", "T"))


def threshold(n):
    """Eraser threshold n^1.5 log2 n of the report (used by Lemma 11 and to decide when it is run)."""
    return n ** 1.5 * math.log2(n)


def _r_of(s, c):
    return math.ceil(math.log2(s / c))


def _copt(P, A, n, obj):
    """c in C_OPT_GRID minimising the objective (dry runs). Returns (c, r)."""
    s = len(P)
    best, seen = None, set()
    for c in C_OPT_GRID:
        r = _r_of(s, c)
        if r < 1 or r in seen:
            continue
        seen.add(r)
        ctx, _, _ = LL.prepare(P, A, n, eraser="L11", obj=obj, c_par=c, eps=EPS, simulate=False)
        sc = LL.objective(ctx, obj)
        if best is None or sc < best[0]:
            best = (sc, c, r)
    return best[1], best[2]


def _one(P, A, n, eraser, obj, c_par, simulate):
    """Build (and simulate) one configuration; returns the cost/fidelity fields."""
    if simulate:
        try:
            ctx, st, info = LL.prepare(P, A, n, eraser=eraser, obj=obj, c_par=c_par, eps=EPS, simulate=True)
            fid, clean = float(fidelity(st, P, A, n)), True
        except AssertionError:  # an ancilla not returned to |0> (Ctx.release / final check)
            ctx, st, info = LL.prepare(P, A, n, eraser=eraser, obj=obj, c_par=c_par, eps=EPS, simulate=False)
            fid, clean = 0.0, False
    else:
        ctx, st, info = LL.prepare(P, A, n, eraser=eraser, obj=obj, c_par=c_par, eps=EPS, simulate=False)
        fid = clean = None
    return dict(cnot=int(ctx.cnot), toffoli=int(ctx.tof), rot=int(ctx.rot), anc=int(ctx.peak),
                tcount=int(ctx.T), simulated=bool(simulate), fid=fid, clean=clean), info


def _notes(info, eraser, c, r, n):
    if info.get("label_prep") == "Mottonen-UCRy":
        lp = f"label prep Mottonen-UCRy ({info['nrot']} rot x {info['Trot']} T)"
    else:
        lp = (f"label prep angle QROAM + phase gradient (beta={info['beta']}; {info['ngrad']}x2 gradient rot "
              f"x {info['Trot']} T)")
    er = "eraser Lemma 10" if eraser == "L10" else f"eraser Lemma 11 c={c} r={r}"
    return (f"{lp}; {er} (threshold n^1.5 log n={threshold(n):.0f}); eps={EPS}; anc = peak of allocated qubits "
            f"beyond the n data qubits (label register included); T: AND=4T, uncompute by measurement=0T, "
            f"paired rel.-phase Toffoli=4T, unpaired=7T")


def run(P, A, n, simulate=True):
    """Run every Luo-Li variant the report ran at this n (see module docstring). One dict per variant."""
    P = [int(x) for x in P]
    s = len(P)
    big_s = s > threshold(n)
    rows = []
    for tag, obj in OBJS:
        if n <= SMALL_N_MAX:
            f, info = _one(P, A, n, "L10", obj, None, simulate)
            rows.append(dict(variant=f"Thm9+Lemma10 ({tag})", report_variant=f"LuoLi Thm9+Lema10 ({tag})", **f,
                             notes=_notes(info, "L10", None, None, n), params=dict(eraser="L10", obj=obj)))
            if big_s:
                c_sq = math.ceil(math.sqrt(n)); r_sq = _r_of(s, c_sq)
                c_op, r_op = _copt(P, A, n, obj)
                f_sq, info_sq = _one(P, A, n, "L11", obj, c_sq, simulate)
                f_op, info_op = (f_sq, info_sq) if r_op == r_sq else _one(P, A, n, "L11", obj, c_op, simulate)
                rows.append(dict(variant=f"Thm9+Lemma11 c=ceil(sqrt n) ({tag})",
                                 report_variant=f"LuoLi Thm9+Lema11 c=ceil(sqrt n) ({tag})", **f_sq,
                                 notes=_notes(info_sq, "L11", c_sq, r_sq, n),
                                 params=dict(eraser="L11", obj=obj, c=c_sq, r=r_sq)))
                rows.append(dict(variant=f"Thm9+Lemma11 c optimised ({tag})",
                                 report_variant=f"LuoLi Thm9+Lema11 c otimizado ({tag})", **f_op,
                                 notes=_notes(info_op, "L11", c_op, r_op, n) + f"; c grid {list(C_OPT_GRID)}",
                                 params=dict(eraser="L11", obj=obj, c=c_op, r=r_op)))
        else:
            if big_s:
                c_op, r_op = _copt(P, A, n, obj)
                f, info = _one(P, A, n, "L11", obj, c_op, simulate)
                notes = _notes(info, "L11", c_op, r_op, n) + f"; c grid {list(C_OPT_GRID)}"
                params = dict(eraser="L11", obj=obj, c=c_op, r=r_op)
            else:
                f, info = _one(P, A, n, "L10", obj, None, simulate)
                notes = _notes(info, "L10", None, None, n)
                params = dict(eraser="L10", obj=obj)
            rows.append(dict(variant=f"Thm9 ({tag})", report_variant=f"LuoLi Thm9 ({tag})", **f,
                             notes=notes, params=params))
    return rows


def min_cnot(rows):
    """Benchmark value of the method on a setting: the variant with the fewest CNOTs (first on ties)."""
    return min(rows, key=lambda r: r["cnot"])

"""Runner `rw`: Rupprecht & Woelk (arXiv:2601.09388v2), port of the report-package
re-implementation `rw_sparse_sp.py` (unchanged except where marked `# [port 2026-11-13]`).

Variants (report labels in `rw_sparse_sp.LABEL`):
  A  "RW26 Alg.1 + UCRy"          Alg.1 isometry + explicit Moettoenen UCRy dense part (min CNOT; plug-in)
  B  "RW26 Alg.3 real (QROM)"     Alg.3 isometry + Grover-Rudolph QROM / phase-gradient dense part
  C  "RW26 Alg.1 generic (QROM)"  Alg.1 isometry + QROM dense part with Rz level and sign fix
Every variant keeps the best of the 16 column orderings of `rw_sparse_sp.orderings` (key (CNOT,
Toffoli), first ordering wins on ties), exactly as `rw_sparse_sp.best_run`.

Determinism: the method has no wall-clock budget and no unseeded randomness (orderings use
default_rng(0); the MX-sign rng of variants B/C uses default_rng(12345) and affects only Z gates,
never a count). The count depends on the ORDER of the support list P (first-index tie-breaks in
the isometry), so P must be passed in a fixed order: `settings.load_support` fixes it.
See PORT_NOTES_rw.md.
"""
import math
from contextlib import contextmanager

import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
from _bootstrap import REF_PATH  # noqa: F401
import numpy as np
from sparse_sp_benchmark import Cost

import rw_sparse_sp as rw

METHOD = "Rupprecht-Wolk"
VARIANTS = ("A", "B", "C")
LABEL = {"A": "RW26 Alg.1 + UCRy", "B": "RW26 Alg.3 real (QROM)", "C": "RW26 Alg.1 generic (QROM)"}
REPORT_LABEL = dict(rw.LABEL)          # Portuguese labels used in rw26_benchmark*.csv
PLUGIN_VARIANT = LABEL["A"]
FAST_ORDERS = ("identidade", "peso_desc", "peso_asc", "balanceada")   # orderings used inside the report's plug-in search


def _row(v, r, simulate):
    c = r["cost"]; it = r["it"]; st = it.stats
    notes = (f"variant {v}; best of 16 column orderings: {r['order_name']}; l={it.l}, m={it.m}; "
             f"Toffoli isometry={r['tof_iso']}, Toffoli dense={r['tof_dense']}; relabelled SWAPs={st['swaps']} (cost 0); "
             f"batch Toffolis={st['tof']}; final Malvetti corrections={st['fix']}")
    if v == "A":
        notes += "; anc = AND ancillas of the PUIs beyond the n data qubits"
    else:
        notes += (f"; b={rw.B_BITS}-bit angle register, {r['n_pg']} phase-gradient rotations "
                  f"(adder CNOTs estimated, adder Toffolis excluded as in the paper); anc = angle+gradient+carry registers")
    if v == "B":
        notes += f"; e-compensation CX={st['comp_cx']}, l-controlled X on e={st['efix']}, sign system solved={r['once']}"
    return dict(variant=LABEL[v], cnot=int(c.cx), toffoli=int(c.andg), rot=int(c.rot), anc=int(c.anc),
                simulated=bool(simulate), fid=(None if r["fid"] is None else float(r["fid"])),
                clean=(None if r["clean"] is None else bool(r["clean"])), notes=notes,
                tcount=int(r["tcount"]), order=r["order_name"])


@contextmanager
def _shared_isometry():
    """Memoise rw.isometry (a pure function of (P, n, order, alg)) for the duration of one call, so that
    variants A and C (both Alg. 1) and the final re-run inside best_run reuse the 16 isometries instead of
    recomputing them. Results are unchanged; about 1/3 of the run time of `run` is saved."""
    orig = rw.isometry; memo = {}

    def cached(P, n, order, alg=1):
        key = (np.asarray(P, dtype=np.int64).tobytes(), n, tuple(int(q) for q in order), alg)
        if key not in memo:
            memo[key] = orig(P, n, order, alg)
        return memo[key]
    rw.isometry = cached
    try:
        yield
    finally:
        rw.isometry = orig


def run(P, A, n, simulate=True, variants=VARIANTS):
    """All report variants (A, B, C) in published form. The report ran C only for n <= 20."""
    P = [int(x) for x in P]; A = np.asarray(A, float)
    with _shared_isometry():
        return [_row(v, rw.best_run(P, A, n, v, simulate=simulate), simulate) for v in variants]


def cost(P, n, A=None, order_names=None):
    """Exact CNOT count of variant A (plug-in) on support P: min over the 16 orderings of
    `rw.orderings` (the same set and tie rule as `best_run`, so cost(P,n) == build(P,A,n)['cnot']).
    The count does not depend on the amplitudes; A is accepted (and ignored) for a uniform API.
    `order_names=FAST_ORDERS` reproduces the cheaper 4-ordering evaluation that the report used
    inside its plug-in search (rw_affine.cost_A); that value can be larger than the 16-ordering one."""
    P = [int(x) for x in P]
    ords = rw.orderings(P, n)
    names = list(ords) if order_names is None else list(order_names)
    l = max(1, math.ceil(math.log2(len(P))))
    best = None
    for name in names:
        it = rw.isometry(P, n, ords[name], 1)
        if not (it.ok and it.bij):
            raise RuntimeError("isometry failed")
        c = Cost(); rw.gate_cost(it.G, c); c.cx += 2 ** l - 2      # UCRy dense part: 2^l - 2 CNOT
        key = (c.cx, c.andg)
        if best is None or key < best:
            best = key
    return int(best[0])


def build(P, A, n, simulate=True):
    """Plug-in variant A on support P, with the output state (all qubits) when simulate."""
    P = [int(x) for x in P]; A = np.asarray(A, float)
    with _shared_isometry():
        r = rw.best_run(P, A, n, "A", simulate=simulate)
    d = _row("A", r, simulate)
    if simulate:
        d["state"] = r["state"]
    return d


if __name__ == "__main__":
    from settings import load_support
    P, A, n = load_support("hub16", 16, "firstM")
    for d in run(P, A, n):
        print(d["variant"], d["cnot"], d["toffoli"], d["rot"], d["anc"], d["fid"], d["clean"])
    print("cost", cost(P, n), "build", build(P, A, n)["cnot"])

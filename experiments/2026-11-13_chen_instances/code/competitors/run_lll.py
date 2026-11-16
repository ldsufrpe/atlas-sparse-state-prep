"""Runner for Luo, Li & Li, 'Space-time tradeoff for sparse quantum state preparation' (arXiv:2506.16964).
Port of the report drivers `run_lll.py` (n <= 20; kept verbatim as `run_lll_report.py`) and
`run_lll_big.py` (n >= 24); the construction is `lll_sqsp.py` (only its fallback module path patched).

Parameter sweep (identical to both report drivers), for an ancilla budget m = mfac * n, mfac in {12, 6}:
  r over the divisors of n with (n/r) 2^r <= m; k = 1, 2, 4, ... while k <= M and
  ceil(log2 M) + k + (n/r) 2^r <= m; for each (r, k) the largest w in {min(k, 2^e), e < 12} whose
  real wire peak B.peak <= m is kept (one candidate per (r, k)).
Selection: min-CNOT = min (cnot, depth); min-depth = min (depth, cnot); first candidate on ties.

Variant protocol (identical to the report, which ran a different variant set for small and large n):
  n <= 20: m=12n (min-CNOT), m=12n (min-depth), m=6n (min-CNOT), m=6n (min-depth)   [run_lll.py]
  n >= 24: m=12n (min-CNOT), m=6n (min-CNOT)                                           [run_lll_big.py]
The method has no randomness and no wall-clock budget.
"""
import math

import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
import lll_sqsp as L

METHOD = "Luo-Li-Li"
KEY = "lll"
SMALL_N_MAX = 20
MFACS = (12, 6)


def _candidates(P, A, n, mfac, all_depth):
    """Candidate sweep of run_lll.task / run_lll_big.task. With all_depth=False the depth is computed
    only for candidates that can still win min (cnot, depth) (run_lll_big), which gives the same
    min-CNOT candidate as computing it for all (run_lll)."""
    M = len(P)
    m = mfac * n
    cands = []
    best = None  # current min (cnot, depth) candidate when all_depth is False
    for r in [x for x in range(1, n + 1) if n % x == 0]:
        if (n // r) * (1 << r) > m:
            continue
        k = 1
        while k <= M and math.ceil(math.log2(M)) + k + (n // r) * (1 << r) <= m:
            for w in sorted({min(k, 1 << e) for e in range(0, 12)}, reverse=True):
                prep, B = L.build(P, A, n, r, k, w)
                if B.peak <= m:
                    c, ex = L.costs(prep, B)
                    z = dict(r=r, k=k, w=w, cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc, depth=None,
                             depth_prep=None, **ex)
                    if all_depth or best is None or c.cx <= best["cnot"]:
                        z["depth"], z["depth_prep"] = L.depth(prep, B)
                        if best is None or (z["cnot"], z["depth"]) < (best["cnot"], best["depth"]):
                            best = z
                    cands.append(z)
                    break
            k *= 2
    return cands


def _row(P, A, n, mfac, crit, z, ncand, simulate, cache):
    m = mfac * n
    fid = clean = None
    if simulate:
        key = (z["r"], z["k"], z["w"])
        if key not in cache:
            prep, B = L.build(P, A, n, *key)
            f, cl = L.simulate(P, A, n, prep, B)
            cache[key] = (float(f), bool(cl))
        fid, clean = cache[key]
    rep_crit = {"min-CNOT": "min-CNOT", "min-depth": "min-profundidade"}[crit]
    return dict(variant=f"m={mfac}n ({crit})", report_variant=f"LLL-SQSP m={mfac}n ({rep_crit})",
                cnot=int(z["cnot"]), toffoli=int(z["toffoli"]), rot=int(z["rot"]), anc=int(z["anc"]),
                simulated=bool(simulate), fid=fid, clean=clean,
                tcount=int(z["tcount"]), depth=int(z["depth"]),
                notes=(f"m={m} (={mfac}n); r={z['r']}, k={z['k']}, w={z['w']}; {ncand} candidates; anc = real wire "
                       f"peak beyond the n data qubits (label register, unary, B, copies, AND ancillas); depth = ASAP "
                       f"over 1/2-qubit gates (dense-prep depth {z['depth_prep']}); explicit CNOT (Margolus=3) = "
                       f"{z['explicit_cx']}; full Toffolis = {z['tof']}, rel.-phase ANDs comp/uncomp = "
                       f"{z['rtc']}/{z['rtu']}; tcount = 7*Toffoli + 4*Margolus (rotations not synthesised)"),
                params=dict(m=m, mfac=mfac, r=z["r"], k=z["k"], w=z["w"]))


def run(P, A, n, simulate=True):
    """Run every Luo-Li-Li variant the report ran at this n (see module docstring). One dict per variant."""
    P = [int(x) for x in P]
    small = n <= SMALL_N_MAX
    rows = []
    cache = {}  # (r, k, w) -> (fid, clean): the same circuit is simulated once
    for mfac in MFACS:
        cands = _candidates(P, A, n, mfac, all_depth=small)
        if not cands:
            continue
        bc = min((z for z in cands if z["depth"] is not None), key=lambda z: (z["cnot"], z["depth"]))
        rows.append(_row(P, A, n, mfac, "min-CNOT", bc, len(cands), simulate, cache))
        if small:
            bd = min(cands, key=lambda z: (z["depth"], z["cnot"]))
            rows.append(_row(P, A, n, mfac, "min-depth", bd, len(cands), simulate, cache))
    return rows


def min_cnot(rows):
    """Benchmark value of the method on a setting: the variant with the fewest CNOTs (first on ties)."""
    return min(rows, key=lambda r: r["cnot"])

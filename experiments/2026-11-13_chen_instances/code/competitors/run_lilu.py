"""Runner for Li & Luo, 'Nearly Optimal Circuit Size for Sparse Quantum State Preparation'
(arXiv:2406.16142v2, ICALP 2025). Port of the report scripts `lilu_sqsp.py` (n <= 20) and
`lilu_ngrande.py` (n >= 24); the construction itself is the unmodified `lilu_sqsp.py`.

Variant protocol (identical to the report, which ran a different variant set for small and large n):
  n <= 20 (report `lilu_sqsp.run`):
    - Alg.1 (Thm 1) uniform model      : m in {2^0..2^8, <= M} x pairing {sorted, input}, best CNOT
    - Alg.1 (Thm 1) ancilla-free       : same sweep, C^kX by Barenco 7.2/7.3 (Toffoli = 6 CNOT)
    - Alg.2 (Thm 19) r=1, r=2, r=4     : one row per r
  n >= 24 (report `lilu_ngrande.run`):
    - Alg.1 (Thm 1) uniform model      : same sweep as above
    - Alg.2 (Thm 19) best r            : r in {2,3,4,5,6}, best CNOT
The report's lower-bound rows (Thm 21) are not circuits (no CNOT count) and are not produced here;
they remain available as `lilu_sqsp.lb_thm21`.

Randomness: Alg.1 tries 8 random pair orders/orientations per group with Python's
`random.Random(1)` (seed fixed inside `lilu_sqsp.best_alg1` / `lilu_ngrande`), exactly as the report.
It is deterministic (int seed, Mersenne Twister) and is kept on purpose instead of
`np.random.default_rng`, because switching generators would change the published counts.
"""
import math

import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
import lilu_sqsp as L
from sparse_sp_benchmark import fidelity

METHOD = "Li-Luo"
KEY = "lilu"
SMALL_N_MAX = 20                 # n <= 20 -> small-n protocol of lilu_sqsp.run, else lilu_ngrande.run
ALG1_TRIES = 8                   # report default (best_alg1 tries=8, lilu_ngrande tries=8)
ALG1_SEED = 1                    # report: alg1_cost(..., seed=1)
ALG1_M_EXPONENTS = range(0, 9)   # m = 2^0 .. 2^8 transpositions per group (m <= M)
ALG2_R_SMALL = (1, 2, 4)
ALG2_R_LARGE = (2, 3, 4, 5, 6)
SIM_MAX = 1024                   # report sim_max


def _alg1_best(P, A, n, ancfree):
    """Same loop as lilu_sqsp.best_alg1 (= lilu_ngrande loop for ancfree=False)."""
    best = None
    for pairing in ("sorted", "input"):
        for m in [2 ** e for e in ALG1_M_EXPONENTS if 2 ** e <= len(P)]:
            r = L.alg1_cost(P, A, n, m, ancfree=ancfree, pairing=pairing, tries=ALG1_TRIES, seed=ALG1_SEED)
            if r is None:
                continue
            if best is None or r[0].cx < best[0].cx:
                best = (r[0], r[1], r[2], m, pairing)
    return best


def _sim_check(gates, P, A, n):
    st = L.sim({0: 1.0}, gates)
    fid = float(fidelity(st, P, A, n))
    clean = all((k >> n) == 0 for k, v in st.items() if abs(v) > 1e-10)
    return fid, clean


def _alg2(P, A, n, r):
    g, nq, a, Mb, bl, s2 = L.alg2(P, A, n, r, prune=True)
    c, size = L.alg2_cost(g, nq, n, s2, Mb, bl)
    return c, size, g, nq


def run(P, A, n, simulate=True):
    """Run every Li-Luo variant the report ran at this n (see module docstring). One dict per variant."""
    P = [int(x) for x in P]
    M = len(P)
    sim = simulate and M <= SIM_MAX
    small = n <= SMALL_N_MAX
    rows = []

    for af in ((False, True) if small else (False,)):
        c, size, (g1, g2), m, pairing = _alg1_best(P, A, n, af)
        fid, clean = _sim_check(g1 + g2, P, A, n) if sim else (None, None)
        d = c.d()
        if af:
            variant, rep = "Alg.1 (Thm 1) ancilla-free", "Li-Luo Alg.1 (Thm 1) sem ancila"
            anc = 0
            notes = (f"m={m} transpositions/group, pairing={pairing}; C^kX without clean ancilla via Barenco "
                     f"Lemma 7.2/7.3 (idle qubits as dirty ancillas), Toffoli = 6 CNOT; singleton groups padded "
                     f"with an irrelevant transposition; elementary size={size}")
        else:
            variant, rep = "Alg.1 (Thm 1) uniform model", "Li-Luo Alg.1 (Thm 1) modelo uniforme"
            anc = d["anc"]
            notes = (f"m={m} transpositions/group (swept 2^0..2^8), pairing={pairing}; C^kX = 8(k-1)+1 CNOT with "
                     f"k-1 clean ancillas (anc = max k-1); SWAP by relabelling; C1 = Mottonen "
                     f"{2 ** max(1, math.ceil(math.log2(M)))}-dim; tries={ALG1_TRIES}, random.Random({ALG1_SEED})")
        rows.append(dict(variant=variant, report_variant=rep, cnot=int(d["cnot"]), toffoli=int(d["toffoli"]),
                         rot=int(d["rot"]), anc=int(anc), simulated=bool(sim), fid=fid, clean=clean,
                         notes=notes, params=dict(m=m, pairing=pairing, ancfree=af)))

    if small:
        for r in ALG2_R_SMALL:
            c, size, g, nq = _alg2(P, A, n, r)
            gl, nql, _, Mbl, bll, s2l = L.alg2(P, A, n, r, prune=False)
            cl, _ = L.alg2_cost(gl, nql, n, s2l, Mbl, bll)
            fid, clean = _sim_check(g, P, A, n) if sim else (None, None)
            d = c.d()
            rows.append(dict(variant=f"Alg.2 (Thm 19) r={r}", report_variant=f"Li-Luo Alg.2 (Thm 19) r={r}",
                             cnot=int(d["cnot"]), toffoli=int(d["toffoli"]), rot=int(d["rot"]), anc=int(d["anc"]),
                             simulated=bool(sim), fid=fid, clean=clean,
                             notes=(f"r={r}; register M = {nq - 1 - n} qubits + 1 ancilla (Lemma 9); G = A.C^(n/r)X.A^dag; "
                                    f"step 3/5 CNOTs merged, greedy order; Lemma 18 with value 0 last; dead gates "
                                    f"pruned (literal: cnot={cl.cx}, toffoli={cl.andg})"),
                             params=dict(r=r)))
    else:
        best = None
        for r in ALG2_R_LARGE:
            c, size, g, nq = _alg2(P, A, n, r)
            if best is None or c.cx < best[0].cx:
                best = (c, g, nq, r)
        c, g, nq, r = best
        fid, clean = _sim_check(g, P, A, n) if sim else (None, None)
        d = c.d()
        rows.append(dict(variant="Alg.2 (Thm 19) best r", report_variant="Li-Luo Alg.2 (Thm 19) melhor r",
                         cnot=int(d["cnot"]), toffoli=int(d["toffoli"]), rot=int(d["rot"]), anc=int(d["anc"]),
                         simulated=bool(sim), fid=fid, clean=clean,
                         notes=(f"r={r} (swept {ALG2_R_LARGE[0]}..{ALG2_R_LARGE[-1]}); register M = {nq - 1 - n} qubits "
                                f"+ 1 ancilla (Lemma 9) + extra for C^rX; G = A.C^(n/r)X.A^dag; greedy order; "
                                f"Lemma 18 with value 0 last; dead gates pruned"),
                         params=dict(r=r)))
    return rows


def min_cnot(rows):
    """Benchmark value of the method on a setting: the variant with the fewest CNOTs (first on ties)."""
    return min(rows, key=lambda r: r["cnot"])

"""BE-QRAM and LT-QRAM (Mao, Tian, Sun, PRA 110, 032439 (2024); Algorithms 2 and 3), as re-implemented
in the report package (sparse_sp_benchmark.be_qram / be_best / lt_qram, unchanged).
BE-QRAM: best of batch size k in 1..floor(log2 n) and three batch orders (report rule).
LT-QRAM: Hamiltonian-path order. The report did not simulate LT-QRAM for M >= 512; the same rule is
kept here (`LT_SIM_MAX`)."""
import _bootstrap  # noqa: F401
import numpy as np
from sparse_sp_benchmark import be_best, be_qram, lt_qram, fidelity

METHOD_BE = "BE-QRAM"
METHOD_LT = "LT-QRAM"
LT_SIM_MAX = 256


def run_be(P, A, n, simulate=True):
    c, k, on, o = be_best(P, n, A)
    out = dict(variant="BE-QRAM (Alg. 2)", cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc,
               simulated=False, fid=None, clean=None, notes=f"k={k}, order={on}")
    if simulate:
        c2, st = be_qram(P, A, n, k, simulate=True, order=o)
        assert c2.cx == c.cx
        out.update(simulated=True, fid=fidelity(st, P, A, n))
    return [out]


def run_lt(P, A, n, simulate=True):
    sim = simulate and len(P) <= LT_SIM_MAX
    c, st, L = lt_qram(P, A, n, simulate=sim)
    out = dict(variant="LT-QRAM (Alg. 3)", cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc,
               simulated=bool(sim), fid=None, clean=None, notes=f"L={L}; order=Hamiltonian path")
    if sim:
        # tree ancillas are restored to |1...1> pattern by steps 4-5 in the report construction; fidelity()
        # reads only the data register and returns 0 if weight leaks outside the target support
        mask = (1 << n) - 1
        red = {}
        for k_, v in st.items():
            red[k_ & mask] = red.get(k_ & mask, 0.0) + v
        out.update(simulated=True, fid=fidelity(red, P, A, n),
                   clean=len({k_ >> n for k_ in st}) == 1)
    return [out]


def run(P, A, n, simulate=True):
    return run_be(P, A, n, simulate) + run_lt(P, A, n, simulate)

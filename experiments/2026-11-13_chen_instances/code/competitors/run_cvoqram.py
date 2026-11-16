"""CVO-QRAM (de Veras et al. 2022), published form: one flag qubit, patterns loaded one by one,
memory reset to 0 after each pattern (no XOR moves). Implementation: sparse_sp_benchmark.cvo_cost /
cvo_sim with xor=False (report package, unchanged)."""
import _bootstrap  # noqa: F401
import numpy as np
from sparse_sp_benchmark import cvo_cost, cvo_sim, fidelity

METHOD = "CVO-QRAM"


def run(P, A, n, simulate=True):
    c = cvo_cost(P, xor=False)
    out = dict(variant="CVO-QRAM", cnot=c.cx, toffoli=c.andg, rot=c.rot, anc=c.anc,
               simulated=False, fid=None, clean=None,
               notes="flag qubit not counted in anc (report convention); ancillas = max(k-1) of the k-controlled Ry")
    if simulate:
        st = cvo_sim(P, A, n, xor=False)
        fb = 1 << n
        clean = all(abs(v) < 1e-9 for k, v in st.items() if (k >> n) and not (k == (k & ((1 << n) - 1))))
        # the flag ends in |0> on the target branch; fidelity() returns 0 if junk weight > 1e-10
        out.update(simulated=True, fid=fidelity(st, P, A, n), clean=bool(clean))
    return [out]

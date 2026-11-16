"""Runner `limtdd`: LimTDD state preparation (arXiv:2507.17170 / 2507.14496) with Pauli X/Z local
maps (real amplitudes), port of the report-package re-implementation `limtdd_sp.py` (unchanged
except where marked `# [port 2026-11-13]`). The report package has no driver for this method; this
module is written from `run`, `orders_for` and `compile_variant` and from `limtdd_benchmark.csv`.

Variants (report labels in parentheses):
  "LimTDD no ancilla"     ("LimTDD sem ancila")    multi-controlled gates, uniform MCX/MCRy cost
  "LimTDD 1 ancilla"      ("LimTDD 1 ancila")      one AND ancilla holding the current context
  "LimTDD multi-ancilla"  ("LimTDD multi-ancila")  one AND ancilla per branching depth (plug-in)
Each variant keeps the cheapest of the 4 qubit orders of `orders_for` (first order wins on ties),
exactly as `limtdd_sp.run`; the decision diagram is built once per order and compiled for all
variants, which gives the same result as calling `limtdd_sp.run` once per variant.

The CNOT count depends on the amplitudes (node sharing of the diagram), so `cost` needs A.
It also depends on the order of P on exact ties (see PORT_NOTES_limtdd.md).
"""
import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
from _bootstrap import REF_PATH  # noqa: F401
import numpy as np

import limtdd_sp as L

METHOD = "LimTDD"
# (English label, compile_variant key, report label)
VARIANTS = (("LimTDD no ancilla", "sem_ancila", "LimTDD sem ancila"),
            ("LimTDD 1 ancilla", "uma_ancila", "LimTDD 1 ancila"),
            ("LimTDD multi-ancilla", "multi_ancila", "LimTDD multi-ancila"))
REPORT_LABEL = {lab: rep for lab, _, rep in VARIANTS}
PLUGIN_VARIANT = "LimTDD multi-ancilla"
_KEY = {lab: key for lab, key, _ in VARIANTS}


def _best(P, A, n, keys):
    best = {k: None for k in keys}
    for name, od in L.orders_for(P, n):
        dd = L.DD(P, A, n, od); G = L.gen_abstract(dd)
        for k in keys:
            gates, C, anc = L.compile_variant(G, n, k)
            if best[k] is None or C.cx < best[k][1].cx:
                best[k] = (name, C, anc, gates, len(dd.nodes))
    return best


def _row(label, b, P, A, n, simulate):
    name, C, anc, gates, nn = b
    fid = clean = st = None
    if simulate:
        st = L.simulate(gates)
        fid = float(L.fidelity(st, P, A, n))
        clean = not any((k >> n) and abs(v) > 1e-9 for k, v in st.items())
    notes = (f"qubit order={name}; DD nodes={nn}; tcount=4*toffoli; depth={L.depth(gates)} "
             f"(logical layers, multi-controlled gate = 1)")
    if _KEY[label] == "sem_ancila":
        notes += "; no structural ancilla: anc = clean ancillas of the uniform MCX model"
    return dict(variant=label, cnot=int(C.cx), toffoli=int(C.andg), rot=int(C.rot), anc=int(anc),
                simulated=bool(simulate), fid=fid, clean=clean, notes=notes,
                tcount=4 * int(C.andg), order=name), st


def run(P, A, n, simulate=True):
    """The three report variants in published form (no affine transform)."""
    P = [int(x) for x in P]; A = np.asarray(A, float)
    best = _best(P, A, n, [k for _, k, _ in VARIANTS])
    return [_row(lab, best[k], P, A, n, simulate)[0] for lab, k, _ in VARIANTS]


def cost(P, n, A=None):
    """Exact CNOT count of "LimTDD multi-ancilla" on support P with amplitudes A (same order as P).
    A is required: the diagram, hence the count, depends on the amplitudes."""
    if A is None:
        raise TypeError("limtdd cost needs the amplitudes A: cost(P, n, A)")
    P = [int(x) for x in P]; A = np.asarray(A, float)
    return int(_best(P, A, n, ["multi_ancila"])["multi_ancila"][1].cx)


def build(P, A, n, simulate=True):
    """Plug-in variant on support P, with the output state (all qubits) when simulate."""
    P = [int(x) for x in P]; A = np.asarray(A, float)
    b = _best(P, A, n, ["multi_ancila"])["multi_ancila"]
    row, st = _row(PLUGIN_VARIANT, b, P, A, n, simulate)
    if simulate:
        row["state"] = st
    return row


if __name__ == "__main__":
    from settings import load_support
    P, A, n = load_support("hub16", 16, "firstM")
    for d in run(P, A, n):
        print(d["variant"], d["cnot"], d["toffoli"], d["rot"], d["anc"], d["fid"], d["clean"])
    print("cost", cost(P, n, A), "build", build(P, A, n)["cnot"])

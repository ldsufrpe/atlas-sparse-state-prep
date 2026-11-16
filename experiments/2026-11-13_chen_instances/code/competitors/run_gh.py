"""Runner `gh`: Gleinig & Hoefler (DAC 2021) cardinality reduction, port of the report-package
re-implementation `gleinig_hoefler.py` (unchanged except where marked `# [port 2026-11-13]`).
The report package has no driver for this method; this module is written from the functions of
`gleinig_hoefler.py` and from the report CSV `gleinig_hoefler_resultados.csv`.

Variants (report labels in parentheses):
  "GH (paper)"          ("GH (artigo)")         dif = last distinguishing bit, as in Alg. 2 (opt=False)
  "GH (optimized dif)"  ("GH (dif otimizado)")  dif chosen among the distinguishing bits of x1 to
                                                 minimise the CNOT cost of the step (opt=True; plug-in)

Determinism: `gh` has no randomness and no time budget. Its tie-breaks are fixed rules: `_split`
takes the lowest qubit index among the bits with the smallest minority count and keeps the bit
value 1 when the two counts are equal; `choose(opt=True)` keeps the first candidate (in narrowing
order) among equal step costs. The count depends only on the SET of basis states (not on their
order, not on the amplitudes). See PORT_NOTES_gh.md.
"""
import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
from _bootstrap import REF_PATH  # noqa: F401
import numpy as np

import gleinig_hoefler as G

METHOD = "Gleinig-Hoefler"
# (English label, opt flag, report label)
VARIANTS = (("GH (paper)", False, "GH (artigo)"),
            ("GH (optimized dif)", True, "GH (dif otimizado)"))
REPORT_LABEL = {lab: rep for lab, _, rep in VARIANTS}
PLUGIN_VARIANT = "GH (optimized dif)"
_OPT = {lab: opt for lab, opt, _ in VARIANTS}


def _one(P, A, n, label, simulate):
    P = [int(x) for x in P]; A = np.asarray(A, float); opt = _OPT[label]
    G._last_state = None
    d, fid, ngates = G.gh(P, A, n, opt, simulate=simulate, return_state=simulate)
    st = G._last_state if simulate else None
    G._last_state = None
    row = dict(variant=label, cnot=int(d["cnot"]), toffoli=int(d["toffoli"]), rot=int(d["rot"]), anc=int(d["anc"]),
               simulated=bool(simulate), fid=(None if fid is None else float(fid)), clean=None,
               notes=(f"{len(P) - 1} merges, opt={opt}; anc = max(k-1) clean ancillas of the k-controlled gates "
                      f"(uniform MCX/MCRy cost model; ancillas are not simulated explicitly, so clean=None); "
                      f"tcount = 4 x AND (arbitrary rotations not included)"),
               tcount=4 * int(d["toffoli"]))
    return row, st


def run(P, A, n, simulate=True):
    """Both report variants in published form (no affine transform)."""
    return [_one(P, A, n, lab, simulate)[0] for lab, _, _ in VARIANTS]


def cost(P, n, A=None):
    """Exact CNOT count of the plug-in variant "GH (optimized dif)" on support P.
    The count does not depend on the amplitudes; A is accepted (and ignored) for a uniform API."""
    P = [int(x) for x in P]
    d, _, _ = G.gh(P, np.zeros(len(P)), n, True, simulate=False)
    return int(d["cnot"])


def build(P, A, n, simulate=True):
    """Plug-in variant on support P, with the output state (data qubits only) when simulate."""
    row, st = _one(P, A, n, PLUGIN_VARIANT, simulate)
    if simulate:
        row["state"] = st
    return row


if __name__ == "__main__":
    from settings import load_support
    P, A, n = load_support("hub16", 16, "firstM")
    for d in run(P, A, n):
        print(d["variant"], d["cnot"], d["toffoli"], d["rot"], d["anc"], d["fid"])
    print("cost", cost(P, n), "build", build(P, A, n)["cnot"])

"""Runner `mozafari`: decision diagrams of Mozafari, De Micheli & Yang (PRA 106, 022617 (2022),
arXiv:2206.08588), port of the report-package re-implementation `dd_mozafari.py` (unchanged
except where marked `# [port 2026-11-13]`). The package has no driver for this method (`run_case`
is never called); this module is the driver, written from `run_case`, `best_order`,
`candidate_orders` and dd_mozafari_benchmark.csv. Not an ATLAS plug-in.

Variants (labels of dd_mozafari_benchmark.csv in brackets):
  "DD natural order"                   [DD-Mozafari (ordem natural)]       Algorithm 1, variable order 0..n-1
  "DD best order"                      [DD-Mozafari (melhor ordem)]        Algorithm 1, best of 7 candidate
                                                                           orders + one pass of adjacent
                                                                           transpositions
  "DD best order + control pruning"    [DD-Mozafari + poda de controles]   same order, every control set
                                                                           pruned to a minimal isolating
                                                                           subset (report's addition)
Column "Mozafari DD (original)" of atlas_results_40_settings.csv = the pruned variant.
anc counts qA plus the k-1 clean AND ancillas of the largest multi-controlled gate; `clean` is
the simulated check that qA returns to |0> (AND ancillas are not simulated).

Determinism: `best_order(time_budget=20.0)` stopped the transposition pass on wall clock. It is
replaced by `max_swaps` (number of transposition evaluations); MAX_SWAPS below is the cap that
reproduces the report (see PORT_NOTES_mozafari.md). No randomness.
"""
import _bootstrap  # noqa: F401  (puts code/atlaslib and code/competitors on sys.path)
from _bootstrap import REF_PATH  # noqa: F401
import numpy as np

import dd_mozafari as dd

METHOD = "Mozafari-De Micheli-Yang (decision diagrams)"
LABEL = {"DD-Mozafari (ordem natural)": "DD natural order",
         "DD-Mozafari (melhor ordem)": "DD best order",
         "DD-Mozafari + poda de controles": "DD best order + control pruning"}
REPORT_LABEL = {v: k for k, v in LABEL.items()}
COMPETITOR_VARIANT = "DD best order + control pruning"
MAX_SWAPS = None      # None = full pass of n-1 adjacent transpositions (see PORT_NOTES_mozafari.md)


def run(P, A, n, simulate=True, max_swaps=MAX_SWAPS):
    """All three report variants, published form."""
    rows = dd.run_case([int(x) for x in P], np.asarray(A, float), n, simulate=simulate, max_swaps=max_swaps)
    out = []
    for r in rows:
        fid = r["fidelidade"]
        fid = None if (fid is None or (isinstance(fid, float) and np.isnan(fid))) else float(fid)
        out.append(dict(variant=LABEL[r["metodo"]], cnot=int(r["cnot"]), toffoli=int(r["toffoli"]), rot=int(r["rot"]),
                        anc=int(r["anc"]), simulated=fid is not None, fid=fid,
                        clean=None if r["anc_ok"] is None else bool(r["anc_ok"]),
                        tcount=int(r["tcount"]), depth=int(r["depth"]),
                        notes=(f"order={r['ordem']}; DD nodes={r['nodes']}; paths k={r['paths']}; gates={r['ngates']}; "
                               f"anc = qA + k-1 clean AND ancillas (uniform cost model); ancilla also computed on the "
                               f"last path (report fix); 2-controlled X = unpaired Toffoli = 6 CNOT")))
    return out


def competitor_value(rows):
    """Competitor CNOT of the setting as in the report table: the pruned variant."""
    return [r for r in rows if r["variant"] == COMPETITOR_VARIANT][0]["cnot"]


if __name__ == "__main__":
    from settings import load_support
    P, A, n = load_support("hub16", 16, "topM")
    for r in run(P, A, n):
        print(r["variant"], r["cnot"], r["toffoli"], r["rot"], r["anc"], r["fid"], r["clean"])

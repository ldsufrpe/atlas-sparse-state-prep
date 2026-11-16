"""Smoke test (< 1 min): end-to-end checks on tiny instances before the canonical run.

1. Own pool on Hubbard n=16, M=16 reproduces the nine report counts.
2. Tree-loader breakdown reproduces Table 4 (Hubbard n=20, M=64).
3. propose_capped(max_evals=None) is identical to the report's propose().
4. run_job.py is deterministic (two runs, identical records up to wall time).
5. CVO-QRAM / BE-QRAM / LT-QRAM reproduce the report on rand20 with the report's first-M rule.
6. GR-family circuits have fidelity 1 on Hubbard n=16, M=16.
7. Every available competitor runner returns the INTERFACE.md schema on Hubbard n=16, M=16.
"""
import importlib
import json
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "atlaslib"))
sys.path.insert(0, os.path.join(HERE, "competitors"))

import numpy as np  # noqa: E402

from settings import load_support  # noqa: E402


def check(cond, msg):
    print(("ok   " if cond else "FAIL ") + msg, flush=True)
    if not cond:
        sys.exit(1)


def main():
    from own import own_pool, tree_breakdown
    import sparse_sp_benchmark as ssb
    import tql_loader as tl
    from transform import propose_capped

    P, A, n = load_support("hub16", 16)
    got = {r["candidate"]: r["cnot"] for r in own_pool(P, A, n)}
    want = {"TQL+w": 125, "TQL+f": 141, "TQ+w": 163, "TQL0/bal": 180, "TQL0/coh": 188,
            "TQ0/bal": 193, "TQ0/coh": 194, "CVOP+w": 126, "CVOXOR+w": 199}
    check(all(got[k] == v for k, v in want.items()), f"own pool hub16 M=16 = report ({got})")

    P2, _, n2 = load_support("hub20", 64)
    bd = tree_breakdown(P2, n2, "TQ", "cohesive")
    check(bd == {"total": 821, "rotation": 124, "and": 498, "switch": 30, "fanout": 169},
          f"breakdown hub20 M=64 = Table 4 ({bd})")

    P3, _, n3 = load_support("hub16", 64)
    for name, f in (("TQ-L", lambda Q: tl.tql_best(Q, n3)[1].cx), ("CVO-P", lambda Q: ssb.cvop_cost(Q, n3).cx)):
        a = ssb.propose(P3, n3, f)
        b = propose_capped(P3, n3, f, max_evals=None)
        check(a[0] == b[0] and a[2] == b[2] and a[3] == b[3] and np.array_equal(a[1], b[1]),
              f"propose_capped == propose ({name}, |T|={len(a[2])})")

    outs = []
    for _ in range(2):
        d = tempfile.mkdtemp()
        subprocess.run([sys.executable, os.path.join(HERE, "run_job.py"), "hub16", "16", "own", "--out", d],
                       check=True, capture_output=True)
        r = json.load(open(os.path.join(d, "hub16_M16_own.json")))
        outs.append([{k: v for k, v in x.items() if k != "wall_s"} for x in r["records"]])
    check(outs[0] == outs[1], "run_job.py deterministic (own, hub16 M=16)")

    import run_cvoqram
    import run_mts
    Pr, Ar, nr = load_support("rand20", 16, "firstM")
    v = run_cvoqram.run(Pr, Ar, nr)[0]["cnot"], [x["cnot"] for x in run_mts.run(Pr, Ar, nr)]
    check(v == (1471, [2187, 5577]), f"CVO/BE/LT rand20 M=16 first-M = report ({v})")

    import gr_family as G
    for k in ("SGR", "MGR", "PGR"):
        r = G.run(k, P, A, n)
        check(r["fid"] > 1 - 1e-10, f"{k} fidelity {r['fid']:.15f}")

    for key in ("rw", "gh", "limtdd", "qw", "vtm", "mozafari", "lilu", "lll", "luoli"):
        try:
            m = importlib.import_module(f"run_{key}")
        except ImportError:
            print(f"skip run_{key} (not available)")
            continue
        recs = m.run(P, A, n, simulate=True)
        okk = all(set(("variant", "cnot", "toffoli", "rot", "anc", "simulated", "fid")) <= set(x) for x in recs)
        fids = [x["fid"] for x in recs if x.get("simulated")]
        check(okk and all(f > 1 - 1e-8 for f in fids), f"run_{key}: {len(recs)} variants, min CNOT {min(x['cnot'] for x in recs)}")
    print("Smoke test passed.")


if __name__ == "__main__":
    main()

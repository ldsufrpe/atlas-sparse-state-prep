"""Own ATLAS backends (report implementation, unchanged) wrapped into candidate records.

Candidates (report `run_own_backends.py`, plus the two untransformed CVO loaders that the
fallback rule of Algorithm 3 needs):
  TQL+w, TQL+f, TQ+w              tree loaders with the weight / fan-out transform objective
  TQL0/bal, TQL0/coh, TQ0/bal, TQ0/coh   untransformed tree loaders
  CVOP+w, CVOXOR+w                CVO-type loaders with the weight objective
  CVOP0, CVOXOR0                  untransformed CVO-type loaders (new: not in the report run)

Every candidate is simulated (the report simulated the tree loaders only and costed the CVO
loaders without simulation).

Ancilla accounting. `anc` follows the report convention (`Cost.anc`). The CVO-type loaders also
use a flag qubit (bit n) that the report convention does not count; `anc_total` adds it, so
`anc_total` is the number of qubits beyond the n data qubits. Tree loaders have no flag.
"""
from __future__ import annotations

import inspect
import time

import numpy as np

import sparse_sp_benchmark as ssb
import tql_loader as tl
from sparse_sp_benchmark import Cost, fidelity, propose, undo_transform

FLAG_BACKENDS = {"CVOP", "CVOXOR"}


def _rec(name, backend, objective, c, T, mode, fid, t0, simulated=True, extra=None):
    d = dict(candidate=name, backend=backend, objective=objective, mode=mode,
             cnot=int(c.cx) + int(T), cnot_loader=int(c.cx), T=int(T),
             toffoli=int(c.andg), rot=int(c.rot), nc=int(c.rot) + int(c.andg),
             anc=int(c.anc), anc_total=int(c.anc) + (1 if backend in FLAG_BACKENDS else 0),
             simulated=bool(simulated), fid=None if fid is None else float(fid),
             wall_s=round(time.time() - t0, 3))
    if extra:
        d.update(extra)
    return d


def own_pool(P, A, n, simulate=True, fanout_rounds=2000, k=12):
    """Return a list of candidate records for support P (python ints) and amplitudes A."""
    P = [int(x) for x in P]
    A = np.asarray(A, float)
    out = []

    # --- TQ-L, weight objective (Algorithm 1 with majority mask)
    t0 = time.time()
    Pt, b, ops, _ = propose(P, n, lambda Q: tl.tql_best(Q, n)[1].cx, max_try=k)
    m, _ = tl.tql_best(Pt, n)
    c, st = tl.tql(Pt, A, n, m, simulate=simulate)
    fid = fidelity(undo_transform(st, b, ops, n), P, A, n) if simulate else None
    out.append(_rec("TQL+w", "TQL", "weight", c, len(ops), m, fid, t0, simulate,
                    dict(transform=[list(o) for o in ops], xmask=int(sum(int(v) << i for i, v in enumerate(b))))))

    # --- TQ-L, fan-out objective (no mask)
    t0 = time.time()
    cur, ops2, _, mode = tl.propose_fanout2(P, n, fanout_rounds, k)
    c, st = tl.tql(cur, A, n, mode, simulate=simulate)
    fid = fidelity(tl.undo_ops(st, ops2), P, A, n) if simulate else None
    out.append(_rec("TQL+f", "TQL", "fanout", c, len(ops2), mode, fid, t0, simulate,
                    dict(transform=[list(o) for o in ops2], xmask=0)))

    # --- TQ (no literal rules), weight objective
    t0 = time.time()
    Pt, b, ops3, _ = propose(P, n, lambda Q: ssb.tq_best(Q, n)[1].cx, max_try=k)
    w, _ = ssb.tq_best(Pt, n)
    c, st = ssb.tq(Pt, A, n, w, simulate=simulate)
    fid = fidelity(undo_transform(st, b, ops3, n), P, A, n) if simulate else None
    out.append(_rec("TQ+w", "TQ", "weight", c, len(ops3), w, fid, t0, simulate,
                    dict(transform=[list(o) for o in ops3], xmask=int(sum(int(v) << i for i, v in enumerate(b))))))

    # --- untransformed tree loaders
    for mode in ("balanced", "cohesive"):
        t0 = time.time()
        c, st = tl.tql(P, A, n, mode, simulate=simulate)
        out.append(_rec(f"TQL0/{mode[:3]}", "TQL", "none", c, 0, mode,
                        fidelity(st, P, A, n) if simulate else None, t0, simulate))
        t0 = time.time()
        c, st = ssb.tq(P, A, n, mode, simulate=simulate)
        out.append(_rec(f"TQ0/{mode[:3]}", "TQ", "none", c, 0, mode,
                        fidelity(st, P, A, n) if simulate else None, t0, simulate))

    # --- CVO-P with weight transform, and untransformed
    for transformed in (True, False):
        t0 = time.time()
        if transformed:
            Pt, b, ops4, best4 = propose(P, n, lambda Q: ssb.cvop_cost(Q, n).cx, max_try=k)
        else:
            Pt, b, ops4 = P, np.zeros(n, dtype=np.int64), []
        c, on, o, Ss = ssb.cvop_cost(Pt, n, return_all=True)
        fid = None
        if simulate:
            st = ssb.cvop_sim(Pt, A, n, o, Ss)
            fid = fidelity(undo_transform(st, b, ops4, n), P, A, n)
        if transformed:
            assert c.cx + len(ops4) == best4
        out.append(_rec("CVOP+w" if transformed else "CVOP0", "CVOP", "weight" if transformed else "none",
                        c, len(ops4), on, fid, t0, simulate,
                        dict(transform=[list(x) for x in ops4],
                             xmask=int(sum(int(v) << i for i, v in enumerate(b))))))

    # --- CVO+XOR with weight transform, and untransformed
    for transformed in (True, False):
        t0 = time.time()
        if transformed:
            Pt, b, ops5, best5 = propose(P, n, lambda Q: ssb.cvo_cost(Q, True).cx, max_try=k)
        else:
            Pt, b, ops5 = P, np.zeros(n, dtype=np.int64), []
        c = ssb.cvo_cost(Pt, True)
        fid = None
        if simulate:
            st = ssb.cvo_sim(Pt, A, n, True)
            fid = fidelity(undo_transform(st, b, ops5, n), P, A, n)
        if transformed:
            assert c.cx + len(ops5) == best5
        out.append(_rec("CVOXOR+w" if transformed else "CVOXOR0", "CVOXOR", "weight" if transformed else "none",
                        c, len(ops5), "xor", fid, t0, simulate,
                        dict(transform=[list(x) for x in ops5],
                             xmask=int(sum(int(v) << i for i, v in enumerate(b))))))
    return out


# ---------------------------------------------------------------------------
# CNOT breakdown of the tree loaders (instrumentation only; totals are asserted equal to the
# unmodified implementation, so the breakdown cannot drift from the counted cost).
class _TaggedCost(Cost):
    """Cost whose `cx` increments are attributed to the source line that made them."""

    def __init__(self):
        object.__setattr__(self, "parts", {})
        super().__init__()

    def __setattr__(self, key, value):
        if key == "cx" and hasattr(self, "cx"):
            inc = value - self.cx
            if inc:
                tag = _classify(inspect.stack(context=1)[1])
                self.parts[tag] = self.parts.get(tag, 0) + inc
        object.__setattr__(self, key, value)


def _classify(frameinfo):
    fn = frameinfo.function
    line = (frameinfo.code_context or [""])[0]
    if fn == "mcry":
        return "rotation"
    if fn == "AND":
        return "and"
    if "pc(fanmask)" in line:
        return "fanout"
    if "else 6" in line:
        return "direct_toffoli"
    if line.strip().startswith("c.cx+=1"):
        return "switch"
    return "other:" + fn


def tree_breakdown(P, n, loader="TQ", mode="cohesive"):
    """CNOT breakdown {rotation, and, switch, fanout, direct_toffoli} of TQ or TQ-L (no transform)."""
    P = [int(x) for x in P]
    orig = ssb.Cost
    try:
        ssb.Cost = _TaggedCost
        tl.Cost = _TaggedCost
        c, _ = (ssb.tq if loader == "TQ" else tl.tql)(P, None, n, mode, simulate=False)
    finally:
        ssb.Cost = orig
        tl.Cost = orig
    ref, _ = (ssb.tq if loader == "TQ" else tl.tql)(P, None, n, mode, simulate=False)
    assert c.cx == ref.cx and sum(c.parts.values()) == ref.cx, (c.cx, ref.cx, c.parts)
    return dict(total=int(ref.cx), **{k: int(v) for k, v in c.parts.items()})

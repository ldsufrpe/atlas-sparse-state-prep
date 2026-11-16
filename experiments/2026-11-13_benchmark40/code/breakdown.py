"""Fast CNOT breakdown of the tree loaders for the analysis (same attribution rule as
atlaslib/own.tree_breakdown, which uses inspect.stack and is slow at M = 1024; this version reads
the caller frame directly). The total is asserted equal to the unmodified implementation."""
import linecache
import sys

import sparse_sp_benchmark as ssb
import tql_loader as tl
from sparse_sp_benchmark import Cost


def _classify(fn, line):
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


class _TaggedCost(Cost):
    def __init__(self):
        object.__setattr__(self, "parts", {})
        super().__init__()

    def __setattr__(self, key, value):
        if key == "cx" and hasattr(self, "cx"):
            inc = value - self.cx
            if inc:
                f = sys._getframe(1)
                tag = _classify(f.f_code.co_name, linecache.getline(f.f_code.co_filename, f.f_lineno))
                self.parts[tag] = self.parts.get(tag, 0) + inc
        object.__setattr__(self, key, value)


def tree_breakdown(P, n, loader="TQ", mode="cohesive"):
    P = [int(x) for x in P]
    fn = ssb.tq if loader == "TQ" else tl.tql
    orig = ssb.Cost
    try:
        ssb.Cost = _TaggedCost
        tl.Cost = _TaggedCost
        c, _ = fn(P, None, n, mode, simulate=False)
    finally:
        ssb.Cost = orig
        tl.Cost = orig
    ref, _ = fn(P, None, n, mode, simulate=False)
    assert c.cx == ref.cx and sum(c.parts.values()) == ref.cx, (c.cx, ref.cx, c.parts)
    return dict(total=int(ref.cx), **{k: int(v) for k, v in c.parts.items()})

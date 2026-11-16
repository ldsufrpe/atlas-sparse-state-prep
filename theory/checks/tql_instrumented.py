"""Instrumented, simulation-free re-derivation of the TQ-L CNOT count, node by node.

This is an independent re-statement of the cost logic of
experiments/2026-11-13_benchmark40/code/atlaslib/tql_loader.py::tql (read-only import of
build_tree / tq_dp for the tree and the representatives). It records, for every internal node,
the node class and its CNOT / AND contribution, so that the closed formulas of
of the TQ-L bounds can be checked term by term. `per_node` asserts nothing by itself;
`check_against_impl` compares the totals with the reference implementation.

Options (not in the reference implementation):
  guarded_toffoli=True : direct-Toffoli rule only when the stay child needs no AND
                         (stay child is a leaf or has a literal selector).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, "..", "..", "experiments", "2026-11-13_benchmark40", "code")
sys.path.insert(0, os.path.join(CODE, "atlaslib"))
sys.path.insert(0, os.path.join(CODE, "competitors"))

from sparse_sp_benchmark import build_tree, tq_dp  # noqa: E402
import tql_loader  # noqa: E402

pc = lambda x: bin(int(x)).count("1")


def leaves_of(pl):
    return [pl[1]] if pl[0] == "leaf" else leaves_of(pl[2]) + leaves_of(pl[3])


def plan_of(P, n, mode):
    tree = build_tree(list(range(len(P))), P, n, mode)
    D = tq_dp(tree, P)
    rep = min(D, key=lambda r: D[r][0])
    return D[rep][1], rep, D[rep][0]


def per_node(P, n, mode="cohesive", plan=None, rep=None, use_lit=True, use_tof1=True,
             guarded_toffoli=False):
    """Return (records, totals). One record per internal node:
    dict(depth, root, f, o_leaf, s_leaf, o_sel, s_sel, rot_cx, sel_cx, fan_cx, ands)
    o_sel in {'none','lit','tof','and'}; s_sel in {'none','lit','switch','and'}."""
    P = [int(x) for x in P]
    if plan is None:
        plan, rep, _ = plan_of(P, n, mode)
    full = (1 << n) - 1
    support = [P[rep]]
    recs = []
    maxd = [0]
    used = set()          # ancilla indices (depths) actually touched
    LV = {}

    def lvs(pl):
        k = id(pl)
        if k not in LV:
            LV[k] = [P[j] for j in leaves_of(pl)]
        return LV[k]

    def find_lit(pl, exclude_mask, self_mem):
        if not use_lit:
            return None
        allo = 0
        alla = full
        for x in lvs(pl):
            allo |= x
            alla &= x
        const1 = alla
        const0 = full & ~allo
        out = list(support)
        out.remove(self_mem)
        for q in range(n):
            if (exclude_mask >> q) & 1:
                continue
            for val, cm in ((1, const1), (0, const0)):
                if (cm >> q) & 1 and all(((x >> q) & 1) != val for x in out):
                    return ("lit", q, val)
        return None

    def node(pl, d, sel):
        if pl[0] == "leaf":
            return
        _, b, pls, plo, r, ro = pl
        root = sel is None
        rec = dict(depth=d, root=root, o_leaf=plo[0] == "leaf", s_leaf=pls[0] == "leaf")
        rec["rot_cx"] = 0 if root else 2
        inter = P[r] ^ (1 << b)
        support.append(inter)
        fanmask = (P[r] ^ P[ro]) & ~(1 << b)
        rec["f"] = pc(fanmask)
        rec["dist"] = pc(P[r] ^ P[ro])
        o_internal = not rec["o_leaf"]
        s_internal = not rec["s_leaf"]
        need_o = (fanmask != 0) or o_internal
        sel_cx = 0
        fan_cx = 0
        ands = 0
        so = find_lit(plo, fanmask, inter) if need_o else None
        chain = False
        o_sel = "none"
        tof_ok = use_tof1 and (not o_internal) and pc(fanmask) == 1
        if tof_ok and guarded_toffoli and need_o and so is None and s_internal:
            # look ahead: would the stay child get a literal? (support as it will be then)
            support.remove(inter)
            support.append(P[ro])
            ss_peek = find_lit(pls, 0, P[r])
            support.remove(P[ro])
            support.append(inter)
            if ss_peek is None:
                tof_ok = False
        if need_o and so is None and tof_ok:
            sel_cx += 1 if root else 6
            ands += 0 if root else 1
            o_sel = "tof"
        elif need_o:
            if so is None:
                maxd[0] = max(maxd[0], d + 1)
                used.add(d + 1)
                sel_cx += 1 if root else 4
                ands += 0 if root else 1
                so = ("anc", d + 1)
                chain = True
                o_sel = "and"
            else:
                o_sel = "lit"
            fan_cx += pc(fanmask)
        support.remove(inter)
        support.append(P[ro])
        rec_index = len(recs)
        recs.append(rec)
        if o_internal:
            node(plo, d + 1, so)
        s_sel = "none"
        if s_internal:
            ss = find_lit(pls, 0, P[r])
            if ss is None:
                maxd[0] = max(maxd[0], d + 1)
                used.add(d + 1)
                if chain:
                    sel_cx += 0 if root else 1
                    chain = False
                    s_sel = "switch"
                else:
                    sel_cx += 1 if root else 4
                    ands += 0 if root else 1
                    s_sel = "and"
                node(pls, d + 1, ("anc", d + 1))
                sel_cx += 1 if root else 4
            else:
                s_sel = "lit"
                if chain:
                    sel_cx += 1 if root else 4
                    chain = False
                node(pls, d + 1, ss)
        if chain:
            sel_cx += 1 if root else 4
        rec.update(o_sel=o_sel, s_sel=s_sel, sel_cx=sel_cx, fan_cx=fan_cx, ands=ands)
        rec["cx"] = rec["rot_cx"] + sel_cx + fan_cx

    node(plan, 0, None)
    M = len(P)
    tot = dict(cx=sum(r["cx"] for r in recs), ands=sum(r["ands"] for r in recs),
               rot=(1 + 2 * (M - 2)) if M >= 2 else 0, anc=maxd[0],
               anc_used=len(used), anc_min_index=min(used) if used else 0,
               F=sum(r["f"] for r in recs), nodes=len(recs))
    return recs, tot


def check_against_impl(P, n, mode):
    c = tql_loader.tql(P, None, n, mode, simulate=False)[0]
    _, tot = per_node(P, n, mode)
    ok = (c.cx == tot["cx"] and c.andg == tot["ands"] and c.rot == tot["rot"] and c.anc == tot["anc"])
    return ok, c, tot


def tree_depth(pl):
    return 0 if pl[0] == "leaf" else 1 + max(tree_depth(pl[2]), tree_depth(pl[3]))

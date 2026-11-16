"""Sanity tests of ATLAS v2 (plan.md, verification order items 1-6), small instances only.

Usage: python smoke_test.py            # items 1, 2, 4, 5, 6 at AND cost (4,4), then item 3 in a
                                       # subprocess at (3,1)
       python smoke_test.py --c4       # item 3 only (expects ATLAS_AND=3,1)
Exit code 0 iff every check passes. Output is meant for results/smoke_test.txt.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
EXP = os.path.normpath(os.path.join(ROOT, ".."))
if "--c4" not in sys.argv:
    os.environ["ATLAS_AND"] = "4,4"
sys.path.insert(0, os.path.join(HERE, "atlaslib"))

import numpy as np  # noqa: E402

import own2  # noqa: E402
import sparse_sp_benchmark as ssb  # noqa: E402
import tql_instrumented as TI  # noqa: E402
import tql_loader as tl  # noqa: E402
from settings import load_support  # noqa: E402
from tql2 import tql2, tql2_best  # noqa: E402

FAIL = []


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg, flush=True)
    if not ok:
        FAIL.append(msg)


def random_supports(count=500, seed=7):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(count):
        n = int(rng.integers(3, 11))
        M = int(rng.integers(2, min(40, 2 ** n) + 1))
        P = [int(x) for x in rng.choice(2 ** n, size=M, replace=False)]
        A = rng.standard_normal(M)
        A /= np.linalg.norm(A)
        out.append((P, A, n))
    return out


def bench_supports(Ms):
    from settings import DATASETS
    return [(sid, M) + load_support(sid, M) for sid, *_ in DATASETS for M in Ms]


def same_state(s1, s2, tol=1e-12):
    keys = set(s1) | set(s2)
    return all(abs(s1.get(k, 0.0) - s2.get(k, 0.0)) <= tol for k in keys)


def classes(P, n, mode):
    """n_tau (tof/and) and n_tofnone (tof with a stay child that needs no AND) of the unguarded tree,
    from the independent node-by-node re-derivation."""
    recs, tot = TI.per_node(P, n, mode)
    n_tau = sum(1 for r in recs if r["o_sel"] == "tof" and r["s_sel"] == "and")
    n_tn = sum(1 for r in recs if r["o_sel"] == "tof" and r["s_sel"] != "and")
    return n_tau, n_tn, tot


def item1_and_2():
    t0 = time.time()
    sup = [(P, A, n, f"rand#{i}") for i, (P, A, n) in enumerate(random_supports())]
    sup += [(P, A, n, f"{sid}/M{M}") for sid, M, P, A, n in bench_supports((16, 64))]
    eq = ident = fids = a1 = 0
    total = 0
    tau_tot = 0
    worst = 1.0
    for P, A, n, lab in sup:
        for mode in ("balanced", "cohesive"):
            total += 1
            c0, s0 = tl.tql(P, A, n, mode, simulate=True)
            c1, s1 = tql2(P, A, n, mode, simulate=True, guard=False)
            if (c0.cx, c0.andg, c0.rot, c0.anc) == (c1.cx, c1.andg, c1.rot, c1.anc) and same_state(s0, s1):
                eq += 1
            else:
                print("  mismatch guard=False", lab, mode, (c0.cx, c1.cx))
            n_tau, n_tn, _ = classes(P, n, mode)
            _, totg = TI.per_node(P, n, mode, guarded_toffoli=True)
            cg, sg = tql2(P, A, n, mode, simulate=True, guard=True)
            ok = (cg.cx == c0.cx - 4 * n_tau and cg.andg == c0.andg - n_tau and cg.rot == c0.rot
                  and cg.info["n_tau"] == n_tau and cg.info["n_tofnone"] == 0
                  and c1.info["tof_and"] == n_tau and c1.info["tof_none"] == n_tn and c1.info["n_tau"] == 0
                  and cg.cx == totg["cx"] and cg.andg == totg["ands"])
            ident += ok
            if not ok:
                print("  identity fails", lab, mode, cg.cx, c0.cx, n_tau, totg["cx"])
            tau_tot += n_tau
            f = ssb.fidelity(sg, P, A, n)
            worst = min(worst, f)
            fids += f >= 1 - 1e-8
            a1 += (totg["anc_min_index"] != 1)
    check(eq == total, f"item 1: tql2(guard=False) == tql (counts and state) on {eq}/{total} (support, rule) pairs")
    check(ident == total, f"item 2: guarded count = C - 4 n_tau, ANDs = AND - n_tau, rotations equal, "
                          f"= independent re-derivation, on {ident}/{total}; sum n_tau = {tau_tot}")
    check(fids == total, f"item 2: guarded circuits fidelity >= 1-1e-8 on {fids}/{total} (worst 1-{1 - worst:.1e})")
    check(a1 == total, f"item 2: ancilla index 1 unused by the guarded loader on {a1}/{total}")
    # M = 256 benchmark supports: identity and fidelity
    ok = 0
    sup256 = bench_supports((256,))
    tau256 = []
    for sid, M, P, A, n in sup256:
        for mode in ("balanced", "cohesive"):
            c0, _ = tl.tql(P, A, n, mode, simulate=False)
            n_tau, _, _ = classes(P, n, mode)
            cg, sg = tql2(P, A, n, mode, simulate=True, guard=True)
            f = ssb.fidelity(sg, P, A, n)
            good = cg.cx == c0.cx - 4 * n_tau and cg.andg == c0.andg - n_tau and f >= 1 - 1e-8
            ok += good
            tau256.append(n_tau)
    check(ok == 2 * len(sup256), f"item 2: M=256 benchmark supports, identity + fidelity on {ok}/{2 * len(sup256)}; "
                                 f"n_tau range {min(tau256)}-{max(tau256)}")
    print(f"  items 1-2: {time.time() - t0:.1f} s")


def item4():
    """Unguarded old candidates reproduce the closed benchmark40 own records."""
    t0 = time.time()
    for sid, M in (("hub16", 16), ("hub16", 64), ("rand20", 16)):
        P, A, n = load_support(sid, M)
        recs, _ = own2.tql_candidates(P, A, n, False, simulate=True)
        old = json.load(open(os.path.join(EXP, "2026-11-13_benchmark40", "results", "raw", f"{sid}_M{M}_own.json")))
        old = {r["candidate"]: r for r in old["records"]}
        for r in recs:
            if r["candidate"] not in own2.OLD_POOL:
                continue
            o = old[r["candidate"]]
            same = (r["cnot_noflip"] == o["cnot"] and r["noflip"]["toffoli"] == o["toffoli"]
                    and r["noflip"]["rot"] == o["rot"] and r["noflip"]["anc"] == o["anc"]
                    and r["transform"] == (o.get("transform") or []))
            check(same, f"item 4: {sid} M={M} {r['candidate']}: new {r['cnot_noflip']} vs closed {o['cnot']}")
    print(f"  item 4: {time.time() - t0:.1f} s")


def item5():
    """TQL+rg and TQL+rx (guard off, no flip) reproduce 2026-11-13_gf2_pretransform's TQL totals."""
    t0 = time.time()
    for sid, M in (("hub16", 16), ("hub32", 16), ("hub32", 64)):
        P, A, n = load_support(sid, M)
        recs, _ = own2.tql_candidates(P, A, n, False, simulate=True)
        g = json.load(open(os.path.join(EXP, "2026-11-13_gf2_pretransform", "results", "raw", f"{sid}_M{M}.json")))
        G = {r["variant"]: r for r in g["records"] if r["loader"] == "TQL"}
        R = {r["candidate"]: r for r in recs}
        capped = G["greedy"].get("search_capped")
        check(R["TQL+rg"]["cnot_noflip"] == G["rank+greedy"]["cnot"],
              f"item 5: {sid} M={M} TQL+rg {R['TQL+rg']['cnot_noflip']} vs gf2_pretransform {G['rank+greedy']['cnot']}")
        check(R["TQL+rx"]["cnot_noflip"] == G["rref_xref"]["cnot"],
              f"item 5: {sid} M={M} TQL+rx {R['TQL+rx']['cnot_noflip']} vs gf2_pretransform {G['rref_xref']['cnot']} "
              f"(synth {R['TQL+rx']['synth']}, {R['TQL+rx']['synth_cnots']} CNOTs)")
        fl = [r for r in recs if r["candidate"] in own2.NEW_POOL]
        check(all(min(r["fid_noflip"], r["fid_flip"]) >= 1 - 1e-8 for r in fl),
              f"item 5: {sid} M={M} TQL+rg/TQL+rx circuits (both flip variants) fidelity >= 1-1e-8")
    print(f"  item 5: {time.time() - t0:.1f} s")


def item6():
    """Theory note Prop. 10(c): S = {11001, 10111, 10100, 11011}, balanced rule, 7 vs 12 for S xor 01111."""
    S = [0b11001, 0b10111, 0b10100, 0b11011]
    c0, _ = tl.tql(S, None, 5, "balanced", simulate=False)
    c1, _ = tl.tql([x ^ 0b01111 for x in S], None, 5, "balanced", simulate=False)
    check((c0.cx, c1.cx) == (7, 12), f"item 6: X-mask example {c0.cx} vs {c1.cx} (theory note: 7 vs 12)")
    # the flip of own2 on this support: TQL0/bal loads S and S xor majority(S)
    A = np.ones(4) / 2
    recs, _ = own2.tql_candidates(S, A, 5, False, simulate=True)
    r = next(x for x in recs if x["candidate"] == "TQL0/bal")
    check(r["cnot"] == min(r["cnot_noflip"], r["cnot_flip"]) and min(r["fid_noflip"], r["fid_flip"]) >= 1 - 1e-8,
          f"item 6: flip on this support: no flip {r['cnot_noflip']}, flip {r['cnot_flip']} "
          f"(majority mask {own2.majority_mask(S, 5):05b}), kept {r['cnot']}, both simulated")


def item3_c4():
    """At (3,1): C_guard = C - 4 n_tau - n_tofnone; MBU exact for guarded circuits; negative control fails."""
    assert ssb.AND_C == 3 and ssb.AND_U == 1, (ssb.AND_C, ssb.AND_U)
    t0 = time.time()
    sup = [(P, A, n, f"rand#{i}") for i, (P, A, n) in enumerate(random_supports(200, seed=11))]
    sup += [(P, A, n, f"{sid}/M{M}") for sid, M, P, A, n in bench_supports((16, 64))]
    ok = total = 0
    tn = 0
    for P, A, n, lab in sup:
        for mode in ("balanced", "cohesive"):
            total += 1
            c0, _ = tql2(P, A, n, mode, simulate=False, guard=False)
            n_tau, n_tn, _ = classes(P, n, mode)
            cg, _ = tql2(P, A, n, mode, simulate=False, guard=True)
            good = (cg.cx == c0.cx - 4 * n_tau - n_tn and cg.andg == c0.andg - n_tau
                    and cg.info["n_tau"] == n_tau and cg.info["n_tofnone"] == n_tn and cg.info["n_direct"] == 0)
            ok += good
            tn += n_tn
            if not good:
                print("  c4 identity fails", lab, mode, cg.cx, c0.cx, n_tau, n_tn)
    check(ok == total, f"item 3: at (3,1) guarded count = C - 4 n_tau - n_tofnone on {ok}/{total}; "
                       f"no direct Toffoli left; sum n_tofnone = {tn}")
    # MBU exactness on benchmark supports (guarded) + negative control
    worst, nmeas, cnt = 1.0, 0, 0
    for sid, M, P, A, n in bench_supports((16, 64)):
        for mode in ("balanced", "cohesive"):
            for oc, sd in (("zeros", 0), ("ones", 0), ("random", 0), ("random", 1), ("random", 2)):
                cg, st = tql2(P, A, n, mode, simulate=True, guard=True, mbu=(oc, sd, False))
                worst = min(worst, ssb.fidelity(st, P, A, n))
                nmeas += cg.info["n_meas"]
                cnt += 1
    check(worst >= 1 - 1e-8 and nmeas > 0, f"item 3: measurement-based uncompute of guarded circuits exact on "
                                           f"{cnt} runs (worst 1-{1 - worst:.1e}, {nmeas} measurements)")
    P, A, n = load_support("hub16", 64)
    _, st = tql2(P, A, n, "cohesive", simulate=True, guard=True, mbu=("ones", 0, True))
    fneg = ssb.fidelity(st, P, A, n)
    check(fneg < 0.99, f"item 3: negative control (CZ correction dropped), hub16 M=64: fidelity {fneg:.3f}")
    print(f"  item 3: {time.time() - t0:.1f} s")


def main():
    if "--c4" in sys.argv:
        item3_c4()
    else:
        print(f"AND cost {ssb.AND_C},{ssb.AND_U}")
        item6()
        item1_and_2()
        item4()
        item5()
        env = dict(os.environ, ATLAS_AND="3,1")
        r = subprocess.run([sys.executable, os.path.abspath(__file__), "--c4"], env=env, capture_output=True, text=True)
        print("--- subprocess at AND cost (3,1)")
        print(r.stdout, end="")
        if r.returncode != 0:
            print(r.stderr)
            FAIL.append("item 3 subprocess")
    print(("ALL PASS" if not FAIL else f"{len(FAIL)} FAILED: " + "; ".join(FAIL)), flush=True)
    return 1 if FAIL else 0


if __name__ == "__main__":
    sys.exit(main())

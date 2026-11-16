"""Numerical checks of the TQ-L bounds (the paper's Corollary 3 and Theorem 8, and intermediate
bounds named after the authors' working notes, which are not part of this repository).

Usage (one process at a time, low priority):
  [FAST=1] [ONLY=hub] OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python theory/checks/check_bounds.py settings [maxM] [minM]
  OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python theory/checks/check_bounds.py transformed [maxM]
  OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python theory/checks/check_bounds.py synthetic
  OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python theory/checks/check_bounds.py tight
  OMP_NUM_THREADS=1 nice -n 19 .venv/bin/python theory/checks/check_bounds.py dp

Each mode writes theory/checks/out/<mode>.csv and prints a summary. Nothing is written outside
theory/. The reference implementation (experiments/.../atlaslib) is imported read-only.
"""
import csv
import itertools
import math
import os
import sys
import time

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402

from tql_instrumented import per_node, plan_of, check_against_impl, tree_depth, leaves_of, pc  # noqa: E402
from sparse_sp_benchmark import build_tree, tq_dp, propose  # noqa: E402
import tql_loader  # noqa: E402

OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)


# ----------------------------------------------------------------------------- support statistics
def bits(P, n):
    return ((np.array(P, dtype=np.int64)[:, None] >> np.arange(n)) & 1).astype(np.int64)


def support_stats(P, n):
    M = len(P)
    B = bits(P, n)
    ones = B.sum(0)
    nvar = int(((ones > 0) & (ones < M)).sum())
    Wstar = int(np.minimum(ones, M - ones).sum())          # min_r sum_x |x xor r|, attained by the majority vector
    maj = sum(int(v) << q for q, v in enumerate((ones > M / 2).astype(int)))
    arr = np.array(P, dtype=np.int64)
    w_maj = int(np.bitwise_count(arr ^ maj).max())
    X = np.bitwise_count(arr[:, None] ^ arr[None, :])
    D = int(X.max())
    ecc = X.max(1)
    w_in = int(ecc.min())                                    # best radius with the reference inside S
    w_first = int(ecc[0])                                    # radius around P[0] (top-amplitude string = HF in the Hubbard sets)
    wmin_maj = int(np.bitwise_count(arr ^ maj).min())
    # minimum spanning tree of S in the Hamming metric (Prim, O(M^2))
    inT = np.zeros(M, bool)
    inT[0] = True
    best = X[0].astype(np.int64).copy()
    best[0] = 10 ** 9
    mst = 0
    for _ in range(M - 1):
        j = int(np.argmin(best))
        mst += int(best[j])
        inT[j] = True
        best = np.minimum(best, X[j])
        best[inT] = 10 ** 9
    return dict(M=M, n=n, nvar=nvar, D=D, w_maj=w_maj, w_in=w_in, w_first=w_first, W_first=int(X[0].sum()), Wstar=Wstar, wmin_maj=wmin_maj, maj=maj, mst=mst)


def plan_with_rule(tree, P, key):
    """Representative assignment 'rho_v = argmin key over leaves(v)' (ties: smallest index).
    Returns a plan in the tq_dp format and its representative index."""
    if tree[0] == "leaf":
        return ("leaf", tree[1]), tree[1]
    _, b, c0, c1 = tree
    p0, r0 = plan_with_rule(c0, P, key)
    p1, r1 = plan_with_rule(c1, P, key)
    if (key(P[r0]), r0) <= (key(P[r1]), r1):
        return ("node", b, p0, p1, r0, r1), r0
    return ("node", b, p1, p0, r1, r0), r1


def E_of_plan(pl, P):
    """DP estimate E = sum_v (|f_v| + 8[need_o] + 3) of a plan."""
    if pl[0] == "leaf":
        return 0
    _, b, pls, plo, r, ro = pl
    f = pc(P[r] ^ P[ro]) - 1
    need = (f > 0) or (plo[0] == "node")
    return E_of_plan(pls, P) + E_of_plan(plo, P) + f + (8 if need else 0) + 3


FAST = bool(os.environ.get("FAST"))
ONLY = os.environ.get("ONLY", "")


def plan_F(pl, P):
    if pl[0] == "leaf":
        return 0
    return plan_F(pl[2], P) + plan_F(pl[3], P) + pc(P[pl[4]] ^ P[pl[5]]) - 1


def bound_record(P, n, mode, label, extra_T=0, stats=None):
    """All quantities and all inequalities for one support and one tree rule."""
    st = stats or support_stats(P, n)
    M = st["M"]
    ok, c, tot = check_against_impl(P, n, mode)
    plan, rep, Estar = plan_of(P, n, mode)
    recs, _ = per_node(P, n, mode, plan=plan, rep=rep)
    H = tree_depth(plan)
    F = tot["F"]
    n_tau = sum(1 for r in recs if (not r["root"]) and r["o_sel"] == "tof" and r["s_sel"] == "and")
    n_nu = sum(1 for r in recs if (not r["root"]) and r["o_sel"] == "none" and r["s_sel"] == "and")
    lam = sum(1 for r in recs if (not r["root"]) and r["o_leaf"] and not r["s_leaf"])
    Dp = max(st["D"], 6)
    # min-weight representative rule (reference = majority vector)
    tree = build_tree(list(range(M)), P, n, mode)
    maj = st["maj"]
    plan_mw, rep_mw = plan_with_rule(tree, P, lambda x: pc(x ^ maj))
    if FAST:      # large M: fan-out of the min-weight plan by a plan walk; guarded rule not re-derived
        tot_mw = dict(F=plan_F(plan_mw, P), cx=-1)
        tot_g = dict(cx=c.cx - 4 * n_tau, ands=c.andg - n_tau)
    else:
        recs_mw, tot_mw = per_node(P, n, mode, plan=plan_mw, rep=rep_mw)
        # guarded direct-Toffoli rule (not in the implementation)
        _, tot_g = per_node(P, n, mode, plan=plan, rep=rep, guarded_toffoli=True)
    C = c.cx
    sum_d = F + (M - 1)                                    # weight of the representative spanning tree
    b_lower = sum_d + M - 3                                # Theorem 2, lower side
    b_exact = sum_d + 10 * M - 21 + 4 * n_tau              # Theorem 2, upper side
    b_diam = (10 + Dp) * (M - 1) - 11 - (Dp - st["D"])     # Corollary 3
    b_dp = Estar - 3 + 4 * n_tau + 7 * n_nu                # Lemma 6 (instance form)
    b_weight = 2 * (st["Wstar"] - st["wmin_maj"]) + 17 * M - 27   # Proposition 7
    root = recs[0]
    F_mw_bound = 2 * (st["Wstar"] - st["wmin_maj"]) - (M - 1)   # Lemma 3
    m_anc = c.anc
    lb4 = max(0, math.ceil((M - 1 - 2 * (st["nvar"] + min(m_anc + n - st["nvar"], 10 ** 9))) / 4))  # <= m_anc ancillas, idle data qubits counted as workspace
    lb4_strict = max(0, math.ceil((M - 1 - 2 * (n + m_anc)) / 4))
    lb6 = max(0, math.ceil((M - 1 - 2 * st["nvar"]) / 6))  # any number of ancillas
    checks = dict(
        impl_match=ok,
        thm1=(b_lower <= C <= b_exact) and (b_exact <= sum_d + 14 * M - 29),
        root=root["root"] and root["sel_cx"] == 0 and root["cx"] == root["f"] and root["ands"] == 0,
        anc_used=(tot["anc_used"] <= max(m_anc - 1, 0)) and (m_anc != 1) and (tot["anc_min_index"] != 1),
        mst=(st["mst"] <= sum_d) and (st["mst"] + M - 3 <= C),
        cor2=C <= b_diam,
        lem4=C <= b_dp and Estar == E_of_plan(plan, P) and Estar <= E_of_plan(plan_mw, P),
        thm5=C <= b_weight,
        lem3=tot_mw["F"] <= F_mw_bound,
        ands=c.andg <= (M - 2) + n_tau and c.andg <= 2 * (M - 2),
        rot=c.rot == 2 * M - 3,
        anc=m_anc <= H <= min(M - 1, st["nvar"]),
        ands0=sum(r["ands"] for r in recs) == sum(1 for r in recs if r["ands"] >= 1) + n_tau,
        guarded=(tot_g["cx"] == C - 4 * n_tau) and (tot_g["ands"] == c.andg - n_tau),
        fmax=max(r["f"] for r in recs) <= st["D"] - 1,
    )
    return dict(label=label, mode=mode, n=n, M=M, nvar=st["nvar"], D=st["D"], w_maj=st["w_maj"], w_in=st["w_in"], w_first=st["w_first"], W_first=st["W_first"],
                Wstar=st["Wstar"], C=C + extra_T, T=extra_T, C_loader=C, ands=c.andg, rot=c.rot, anc=m_anc, anc_used=tot["anc_used"], H=H,
                F=F, sum_d=sum_d, mst=st["mst"], sum_d_over_mst=round(sum_d / st["mst"], 3), b_lower=b_lower,
                F_minweight_rule=tot_mw["F"], C_minweight_rule=tot_mw["cx"], n_tau=n_tau, n_nu=n_nu,
                lam=lam, Estar=Estar, b_thm1=b_exact, b_diam=b_diam, b_dp=b_dp, b_weight=b_weight,
                C_guarded=tot_g["cx"], per_node=round(C / (M - 1), 3), per_node_bound=10 + Dp,
                lb4=lb4_strict, lb6=lb6, ratio_lb4=(round((C + extra_T) / lb4_strict, 2) if lb4_strict else ""),
                ratio_lb6=(round((C + extra_T) / lb6, 2) if lb6 else ""),
                all_ok=all(checks.values()), failed=";".join(k for k, v in checks.items() if not v))


def write(name, rows):
    if not rows:
        return
    path = os.path.join(OUT, name + ".csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("wrote", path, len(rows), "rows; all_ok =", all(r.get("all_ok", True) for r in rows))


# ----------------------------------------------------------------------------- modes
def mode_settings(maxM, minM=0):
    from settings import load_support, all_settings
    rows = []
    for sid, M in all_settings():
        if M > maxM or M < minM or (ONLY and not sid.startswith(ONLY)):
            continue
        P, A, n = load_support(sid, M)
        st = support_stats(P, n)
        for mode in ("balanced", "cohesive"):
            t = time.time()
            r = bound_record(P, n, mode, f"{sid}/M{M}", stats=st)
            rows.append(r)
            print(r["label"], mode[:3], "C", r["C"], "per-node", r["per_node"], "<=", r["per_node_bound"], "| D", r["D"],
                  "w", r["w_in"], "| lower", r["b_lower"], "mst", r["mst"], "sum_d", r["sum_d"], "| thm1", r["b_thm1"], "diam", r["b_diam"], "weight", r["b_weight"], "| ands", r["ands"],
                  "anc", r["anc"], "used", r["anc_used"], "H", r["H"], "| n_tau", r["n_tau"], "guarded", r["C_guarded"], "| lb4", r["lb4"], "lb6", r["lb6"],
                  "| ok", r["all_ok"], r["failed"], f"({time.time()-t:.1f}s)", flush=True)
    write(f"settings_M{minM}-{maxM}{'_' + ONLY if ONLY else ''}", rows)


def mode_transformed(maxM):
    """Weight-objective transform (Algorithm 1 as in own.py: propose + tql_best), then bounds on S'."""
    from settings import load_support, all_settings
    rows = []
    for sid, M in all_settings():
        if M > maxM:
            continue
        P, A, n = load_support(sid, M)
        t = time.time()
        Pt, b, ops, best = propose(P, n, lambda Q: tql_loader.tql_best(Q, n)[1].cx, max_try=12)
        mode, c = tql_loader.tql_best(Pt, n)
        assert c.cx + len(ops) == best
        r = bound_record(Pt, n, mode, f"{sid}/M{M}+w", extra_T=len(ops))
        rows.append(r)
        print(r["label"], mode[:3], "C_total", r["C"], "T", r["T"], "| D'", r["D"], "W*'", r["Wstar"], "| bounds+T: thm1",
              r["b_thm1"] + r["T"], "diam", r["b_diam"] + r["T"], "weight", r["b_weight"] + r["T"], "| anc", r["anc"],
              "| lb4", r["lb4"], "ok", r["all_ok"], r["failed"], f"({time.time()-t:.1f}s)", flush=True)
    write(f"transformed_M{maxM}", rows)


def hf_reference(n):
    """Half filling, lowest n/2 spin orbitals occupied (bits 0..n/2-1 set)."""
    return (1 << (n // 2)) - 1


def random_excitations(n, M, w, rng, conserve=True, exact=True):
    """M distinct strings: the reference plus M-1 strings at Hamming distance w (exact) or in {2,4,..,w}
    (particle-number conserving: w/2 occupied -> w/2 virtual) from the half-filling reference."""
    r = hf_reference(n)
    occ = list(range(n // 2))
    vir = list(range(n // 2, n))
    S = {r}
    while len(S) < M:
        k = w // 2 if exact else int(rng.integers(1, w // 2 + 1))
        if conserve:
            o = rng.choice(occ, size=k, replace=False)
            v = rng.choice(vir, size=k, replace=False)
            m = sum(1 << int(i) for i in o) | sum(1 << int(i) for i in v)
        else:
            q = rng.choice(n, size=2 * k, replace=False)
            m = sum(1 << int(i) for i in q)
        S.add(r ^ m)
    S = sorted(S, key=lambda x: (pc(x ^ r), x))
    return S


def mode_synthetic():
    rng = np.random.default_rng(20261113)
    rows = []
    for w in (2, 4, 6, 8):
        for M in (16, 64, 256):
            for n in (12, 20, 32, 48, 60):
                # enough distinct strings?
                cap = math.comb(n // 2, w // 2) ** 2
                if cap + 1 < M:
                    continue
                for rep in range(2):
                    P = random_excitations(n, M, w, rng)
                    st = support_stats(P, n)
                    assert st["D"] <= 2 * w and st["w_in"] <= w
                    for mode in ("balanced", "cohesive"):
                        r = bound_record(P, n, mode, f"exc/w{w}/n{n}/M{M}/s{rep}", stats=st)
                        r["w"] = w
                        rows.append(r)
                    print(rows[-1]["label"], "D", st["D"], "C(bal,coh)", rows[-2]["C"], rows[-1]["C"], "per-node",
                          rows[-2]["per_node"], rows[-1]["per_node"], "<= 10+max(2w,6) =", 10 + max(2 * w, 6),
                          "anc", rows[-2]["anc"], rows[-1]["anc"], "ok", rows[-2]["all_ok"] and rows[-1]["all_ok"],
                          rows[-2]["failed"], rows[-1]["failed"], flush=True)
    write("synthetic", rows)
    # summary: maximum per-node cost by (w, n)
    print("\nmax CNOT per internal node, by w (rows) and n (columns), over M, seeds and tree rules")
    ns = sorted({r["n"] for r in rows})
    print("w   bound " + " ".join(f"n={n:<5d}" for n in ns))
    for w in (2, 4, 6, 8):
        line = []
        for n in ns:
            v = [r["per_node"] for r in rows if r["w"] == w and r["n"] == n]
            line.append(f"{max(v):7.2f}" if v else "      -")
        print(f"{w}   {10+max(2*w,6):5d} " + " ".join(line))


def padded(P, n, n2, r_bits=0):
    """Embed a support on n qubits into n2 >= n qubits; the new columns are constant (0, or 1 where r_bits says)."""
    return [int(x) | (r_bits << n) for x in P]


def mode_tight():
    rows = []
    # (a) disjoint blocks: M strings of weight w with pairwise disjoint supports (equidistant, D = 2w, no reference in S)
    for w in (1, 2, 3, 4, 5):
        for M in (4, 8, 12):
            n = w * M
            if n > 60:
                continue
            P = [((1 << w) - 1) << (w * j) for j in range(M)]
            for mode in ("balanced", "cohesive"):
                r = bound_record(P, n, mode, f"blocks/w{w}/M{M}")
                rows.append(r)
            print(rows[-1]["label"], "D", rows[-1]["D"], "C", rows[-2]["C"], rows[-1]["C"], "bound", rows[-1]["b_diam"],
                  "gap/node", round((rows[-1]["b_diam"] - max(rows[-2]["C"], rows[-1]["C"])) / (M - 1), 2),
                  "F", rows[-1]["F"], "(D-1)(M-1) =", (2 * w - 1) * (M - 1), "ands", rows[-1]["ands"], "anc", rows[-1]["anc"],
                  "ok", rows[-1]["all_ok"], rows[-1]["failed"], flush=True)
    # (b) reference + disjoint blocks (star: D = 2w but F = (w-1)(M-1))
    for w in (2, 4):
        for M in (8, 12):
            n = w * (M - 1)
            if n > 60:
                continue
            P = [0] + [((1 << w) - 1) << (w * j) for j in range(M - 1)]
            for mode in ("balanced", "cohesive"):
                rows.append(bound_record(P, n, mode, f"star/w{w}/M{M}"))
            print(rows[-1]["label"], "D", rows[-1]["D"], "C", rows[-2]["C"], rows[-1]["C"], "F", rows[-1]["F"],
                  "diam bound", rows[-1]["b_diam"], "weight bound", rows[-1]["b_weight"], "ok", rows[-1]["all_ok"], rows[-1]["failed"], flush=True)
    # (c) Hadamard (Walsh) codes: all M = 2^k codewords of length 2^k, pairwise distance 2^(k-1)
    for k in (2, 3, 4, 5):
        n = 2 ** k
        P = []
        for a in range(2 ** k):
            x = 0
            for j in range(n):
                if bin(a & j).count("1") & 1:
                    x |= 1 << j
            P.append(x)
        for mode in ("balanced", "cohesive"):
            rows.append(bound_record(P, n, mode, f"walsh/k{k}"))
        print(rows[-1]["label"], "D", rows[-1]["D"], "C", rows[-2]["C"], rows[-1]["C"], "per-node", rows[-2]["per_node"],
              rows[-1]["per_node"], "bound/node", rows[-1]["per_node_bound"], "ok", rows[-1]["all_ok"], rows[-1]["failed"], flush=True)
    # (d) doubled blocks: every block string appears twice, distinguished by one extra far bit pattern
    for w in (2, 3, 4):
        for M2 in (4, 6, 8):
            n = w * M2 + w
            if n > 60:
                continue
            base = [((1 << w) - 1) << (w * j) for j in range(M2)]
            tag = ((1 << w) - 1) << (w * M2)
            P = base + [x ^ tag for x in base]
            for mode in ("balanced", "cohesive"):
                rows.append(bound_record(P, n, mode, f"dblocks/w{w}/M{len(P)}"))
            print(rows[-1]["label"], "D", rows[-1]["D"], "C", rows[-2]["C"], rows[-1]["C"], "per-node", rows[-2]["per_node"],
                  rows[-1]["per_node"], "bound/node", rows[-1]["per_node_bound"], "ok", rows[-1]["all_ok"], rows[-1]["failed"], flush=True)
    # (e) one-hot supports (W-state support): D = 2
    for M in (4, 8, 16, 32):
        P = [1 << j for j in range(M)]
        for mode in ("balanced", "cohesive"):
            rows.append(bound_record(P, M, mode, f"onehot/M{M}"))
        r = rows[-1]
        print(r["label"], "C", rows[-2]["C"], r["C"], "bound", r["b_diam"], "ands", r["ands"],
              "2(M-2) =", 2 * (M - 2), "anc", r["anc"], "M-2 =", M - 2, "n_tau", r["n_tau"], "guarded", r["C_guarded"], "ok", r["all_ok"], r["failed"], flush=True)
    # (f) padding invariance and X-mask invariance of TQ-L (balanced rule) on random supports
    rng = np.random.default_rng(7)
    inv_pad = inv_mask_bal = inv_mask_coh = True
    n_tests = 0
    for _ in range(60):
        n = int(rng.integers(4, 12))
        M = int(rng.integers(2, min(2 ** n, 24)))
        P = [int(x) for x in rng.choice(2 ** n, size=M, replace=False)]
        c0 = {m: tql_loader.tql(P, None, n, m, simulate=False)[0] for m in ("balanced", "cohesive")}
        rb = int(rng.integers(0, 2 ** 6))
        Pp = padded(P, n, n + 6, rb)
        mask = int(rng.integers(0, 2 ** n))
        Pm = [x ^ mask for x in P]
        for m in ("balanced", "cohesive"):
            cp = tql_loader.tql(Pp, None, n + 6, m, simulate=False)[0]
            cm = tql_loader.tql(Pm, None, n, m, simulate=False)[0]
            inv_pad &= (cp.cx, cp.andg, cp.anc) == (c0[m].cx, c0[m].andg, c0[m].anc)
            if m == "balanced":
                inv_mask_bal &= (cm.cx, cm.andg, cm.anc) == (c0[m].cx, c0[m].andg, c0[m].anc)
            else:
                inv_mask_coh &= (cm.cx, cm.andg, cm.anc) == (c0[m].cx, c0[m].andg, c0[m].anc)
        n_tests += 1
    print(f"invariance on {n_tests} random supports: padding (both rules) {inv_pad}; X mask, balanced {inv_mask_bal}; X mask, cohesive {inv_mask_coh}")
    # (g) random small supports: all inequalities, plus exact simulation
    from sparse_sp_benchmark import fidelity
    bad = 0
    minfid = 1.0
    cnt = 0
    for _ in range(300):
        n = int(rng.integers(2, 11))
        M = int(rng.integers(2, min(2 ** n, 40) + 1))
        P = [int(x) for x in rng.choice(2 ** n, size=M, replace=False)]
        A = rng.normal(size=M)
        A /= np.linalg.norm(A)
        for mode in ("balanced", "cohesive"):
            r = bound_record(P, n, mode, "rnd")
            bad += 0 if r["all_ok"] else 1
            if not r["all_ok"]:
                print("FAILED", P, n, mode, r["failed"])
            c, stt = tql_loader.tql(P, A, n, mode, simulate=True)
            minfid = min(minfid, fidelity(stt, P, A, n))
            cnt += 1
    print(f"random small supports: {cnt} (support, rule) pairs, inequality failures {bad}, minimum fidelity {minfid:.15f}")
    # (h) the 'star' bound sum_d <= W_r is false: reference plus two excited strings sharing one excited qubit
    P = [0b0000000, 0b0001111, 0b1110001]      # qubit 0 is excited in both
    for mode in ("balanced", "cohesive"):
        r = bound_record(P, 7, mode, "star-counterexample")
        rows.append(r)
        print("star counterexample", mode, "sum_d", r["sum_d"], "W_r (r = 0) =", sum(pc(x) for x in P), "MST", r["mst"],
              "C", r["C"], "ok", r["all_ok"], r["failed"])
    # (i) balanced rule far from the MST: S = {0^L, 1^L} x {0,1}^k with the k cube qubits at the lowest indices
    L = 8
    for k in (1, 2, 3, 4):
        P = [c | (a << k) for a in (0, (1 << L) - 1) for c in range(2 ** k)]
        out = []
        for mode in ("balanced", "cohesive"):
            r = bound_record(P, L + k, mode, f"twocubes/L{L}/k{k}")
            rows.append(r)
            out.append((mode[:3], "sum_d", r["sum_d"], "C", r["C"]))
        print(f"two cubes L={L} k={k} M={len(P)}: MST", rows[-1]["mst"], out, "predicted balanced sum_d", 2 ** k * L + 2 ** k - 1,
              "MST", L + 2 * (2 ** k - 1), "ok", rows[-1]["all_ok"] and rows[-2]["all_ok"])
    # (j) worked example of the report (bit strings q0..q4, q0 leftmost): S'' = {00000, 00110, 00001, 10001}
    P = [int(t[::-1], 2) for t in ("00000", "00110", "00001", "10001")]
    for mode in ("balanced", "cohesive"):
        r = bound_record(P, 5, mode, "worked-example")
        rows.append(r)
        print("worked example", mode, "C", r["C"], "sum_d", r["sum_d"], "lower bound sum_d+M-3 =", r["b_lower"], "upper", r["b_thm1"], "ok", r["all_ok"])
    write("tight", rows)


def all_plans(tree, P):
    """Every representative assignment of a tree, as plans in the tq_dp format: yields (plan, rep)."""
    if tree[0] == "leaf":
        yield ("leaf", tree[1]), tree[1]
        return
    _, b, c0, c1 = tree
    L0 = list(all_plans(c0, P))
    L1 = list(all_plans(c1, P))
    for (p0, r0), (p1, r1) in itertools.product(L0, L1):
        yield ("node", b, p0, p1, r0, r1), r0
        yield ("node", b, p1, p0, r1, r0), r1


def mode_dp():
    """Is the DP optimal for its estimate E (yes, by construction) and for the true CNOT count (no)?"""
    rng = np.random.default_rng(11)
    rows = []
    worst = None
    n_inst = n_subopt = 0
    for _ in range(400):
        n = int(rng.integers(3, 8))
        M = int(rng.integers(3, 8))
        if M > 2 ** n:
            continue
        P = [int(x) for x in rng.choice(2 ** n, size=M, replace=False)]
        for mode in ("balanced", "cohesive"):
            tree = build_tree(list(range(M)), P, n, mode)
            plan, rep, Estar = plan_of(P, n, mode)
            _, tot = per_node(P, n, mode, plan=plan, rep=rep)
            bestC = None
            bestE = None
            for pl, rp in all_plans(tree, P):
                _, t2 = per_node(P, n, mode, plan=pl, rep=rp)
                E2 = E_of_plan(pl, P)
                bestC = t2["cx"] if bestC is None else min(bestC, t2["cx"])
                bestE = E2 if bestE is None else min(bestE, E2)
            assert bestE == Estar, (bestE, Estar)
            n_inst += 1
            gap = tot["cx"] - bestC
            if gap > 0:
                n_subopt += 1
                if worst is None or gap > worst[0]:
                    worst = (gap, P, n, mode, tot["cx"], bestC)
            rows.append(dict(n=n, M=M, mode=mode, C_dp=tot["cx"], C_best_reps=bestC, Estar=Estar, gap=gap, all_ok=True))
    print(f"DP check: {n_inst} (support, rule) pairs with M<=7; DP estimate optimal in all; true CNOT count suboptimal in {n_subopt};")
    print("largest gap (gap, P, n, rule, C_dp, C_best):", worst)
    gaps = [r["gap"] for r in rows]
    print("mean gap", np.mean(gaps), "max gap", max(gaps), "max gap per node", max(r["gap"] / (r["M"] - 1) for r in rows))
    write("dp", rows)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "settings"
    if what == "settings":
        mode_settings(int(sys.argv[2]) if len(sys.argv) > 2 else 256, int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    elif what == "transformed":
        mode_transformed(int(sys.argv[2]) if len(sys.argv) > 2 else 64)
    elif what == "synthetic":
        mode_synthetic()
    elif what == "tight":
        mode_tight()
    elif what == "dp":
        mode_dp()

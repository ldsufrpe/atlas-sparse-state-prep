"""TQ-L candidates of ATLAS v2: old pool (TQL0/bal, TQL0/coh, TQL+w, TQL+f) and extended pool
(TQL+rg, TQL+rx), each computed with the guarded rule off or on and evaluated with and without the
mask flip. Definitions in ../../plan.md ("Definitions of the three changes").

Every candidate is a pair (CNOT list T applied in order, X mask m): the loader runs on
Q = T(S xor m); the circuit appends T^-1 and X^m. The flip loads T(S xor m xor m*) with
m* = m if m != 0 else majority(S), and the cheaper of the two is kept. Both variants are simulated
against the original support when simulate=True.

With guard=False the four old candidates follow own.own_pool line by line (same searches, same
oracles), so their counts must equal the closed benchmark records (checked in smoke_test.py and in
the analysis).
"""
from __future__ import annotations

import time

import numpy as np

import gf2maps as G
import linsynth as LS
from sparse_sp_benchmark import fidelity, from_bits, propose, to_bits
from tql2 import propose_fanout2_g, tql2, tql2_best

OLD_POOL = ("TQL0/bal", "TQL0/coh", "TQL+w", "TQL+f")
NEW_POOL = ("TQL+rg", "TQL+rx")


def majority_mask(P, n):
    B = to_bits(P, n)
    b = (B.sum(0) > len(P) / 2).astype(np.int64)
    return int(sum(int(v) << i for i, v in enumerate(b)))


def apply_T(P, T):
    Q = [int(x) for x in P]
    for c, t in T:
        Q = [x ^ (1 << t) if (x >> c) & 1 else x for x in Q]
    return Q


def undo_T(st, T, m):
    """Inverse circuit on the simulated state: T reversed, then X^m."""
    for c, t in reversed(T):
        st = {(k ^ (1 << t) if (k >> c) & 1 else k): v for k, v in st.items()}
    return {k ^ m: v for k, v in st.items()} if m else st


def propose_from(Q, n, cost, init_len, max_try=12, max_evals=None):
    """Algorithm 1 without mask started from Q, which already carries init_len CNOTs
    (2026-11-13_gf2_pretransform/code/gf2_job.py l. 61; the evaluation cap is optional here)."""
    B = to_bits(Q, n)
    ops = []
    best = cost(from_bits(B)) + init_len
    evals = 1
    capped = False
    while True:
        N = B.T @ B
        Nc = np.diag(N)
        dW = Nc[:, None] - 2 * N
        np.fill_diagonal(dW, 1)
        cand = np.argwhere(dW < 0)
        cand = cand[np.argsort(dW[cand[:, 0], cand[:, 1]], kind="stable")][:max_try]
        acc = False
        for c, t in cand:
            if max_evals is not None and evals >= max_evals:
                capped = True
                break
            B2 = B.copy()
            B2[:, t] ^= B2[:, c]
            cst = cost(from_bits(B2)) + init_len + len(ops) + 1
            evals += 1
            if cst < best:
                B, best, acc = B2, cst, True
                ops.append((int(c), int(t)))
                break
        if not acc:
            break
    return from_bits(B), ops, best, evals, capped


class _Counter:
    def __init__(self, f):
        self.f, self.n = f, 0

    def __call__(self, Q):
        self.n += 1
        return self.f(Q)


def _load(Q, A, n, mode, guard, simulate):
    """Run TQ-L on Q; mode=None -> the cheaper tree rule (tql2_best)."""
    if mode is None:
        mode = tql2_best(Q, n, guard)[0]
    c, st = tql2(Q, A, n, mode, simulate=simulate, guard=guard)
    return mode, c, st


def _variant(P, A, n, T, m, mode_fixed, guard, simulate):
    """Load T(S xor m), undo, simulate. Returns dict of counts and fidelity."""
    Q = apply_T([x ^ m for x in P], T)
    mode, c, st = _load(Q, A, n, mode_fixed, guard, simulate)
    fid = float(fidelity(undo_T(st, T, m), P, A, n)) if simulate else None
    anc = int(c.anc)
    return dict(mode=mode, cnot=int(c.cx) + len(T), cnot_loader=int(c.cx), T=len(T), toffoli=int(c.andg),
                rot=int(c.rot), nc=int(c.rot) + int(c.andg), anc=anc,
                anc_total=anc - 1 if anc >= 1 else 0,   # a_1 is never used by TQ-L (theory note Sec. 8 item 2)
                mask=int(m), fid=fid, n_tau=int(c.info["n_tau"]), n_tofnone=int(c.info["n_tofnone"]),
                n_direct=int(c.info["n_direct"]), tof_and=int(c.info["tof_and"]), tof_none=int(c.info["tof_none"]))


def _candidate(name, objective, P, A, n, T, m, mode_fixed, guard, simulate, t0, extra=None):
    bmaj = majority_mask(P, n)
    mstar = m if m else bmaj
    v0 = _variant(P, A, n, T, m, mode_fixed, guard, simulate)
    v1 = _variant(P, A, n, T, m ^ mstar, mode_fixed, guard, simulate)
    use = v1 if v1["cnot"] < v0["cnot"] else v0          # ties keep the unflipped circuit
    rec = dict(candidate=name, backend="TQL", objective=objective, guard=bool(guard),
               transform=[list(o) for o in T], cnot_noflip=v0["cnot"], cnot_flip=v1["cnot"],
               flip_used=use is v1, fid_noflip=v0["fid"], fid_flip=v1["fid"],
               mode_noflip=v0["mode"], mode_flip=v1["mode"],
               noflip={k: v0[k] for k in ("cnot", "toffoli", "rot", "nc", "anc", "anc_total", "n_tau", "n_tofnone", "n_direct", "tof_and", "tof_none")},
               flip={k: v1[k] for k in ("cnot", "toffoli", "rot", "nc", "anc", "anc_total", "n_tau", "n_tofnone", "n_direct", "tof_and", "tof_none")},
               simulated=bool(simulate))
    rec.update({k: use[k] for k in ("mode", "cnot", "cnot_loader", "T", "toffoli", "rot", "nc", "anc", "anc_total",
                                    "mask", "fid", "n_tau", "n_tofnone", "n_direct", "tof_and", "tof_none")})
    rec["wall_s"] = round(time.time() - t0, 3)
    if extra:
        rec.update(extra)
    return rec


def tql_candidates(P, A, n, guard, simulate=True, k=12, fanout_rounds=2000, synth=None, rank=None):
    """Six TQ-L candidates for one guard setting. `synth` / `rank` may carry the guard-independent
    echelon synthesis and rank reduction computed once per support (see shared_maps)."""
    P = [int(x) for x in P]
    A = np.asarray(A, float)
    out = []
    finals = {}

    # untransformed tree loaders, one per tree rule (mode fixed, as own.py)
    for mode in ("balanced", "cohesive"):
        t0 = time.time()
        out.append(_candidate(f"TQL0/{mode[:3]}", "none", P, A, n, [], 0, mode, guard, simulate, t0))

    # TQL+w: Algorithm 1, majority mask, weight objective, exact cost (own.py l. 50-56)
    t0 = time.time()
    oracle = _Counter(lambda Q: tql2_best(Q, n, guard)[1].cx)
    Pt, b, ops, best = propose(P, n, oracle, max_try=k)
    bm = int(sum(int(v) << i for i, v in enumerate(b)))
    rec = _candidate("TQL+w", "weight", P, A, n, ops, bm, None, guard, simulate, t0,
                     dict(search_evals=oracle.n, search_best=int(best)))
    assert rec["cnot_noflip"] == best, ("TQL+w", rec["cnot_noflip"], best)
    out.append(rec)
    finals["TQL+w"] = (ops, bm)

    # TQL+f: fan-out objective, no mask (own.py l. 59-64)
    t0 = time.time()
    cur, ops2, best2, mode2 = propose_fanout2_g(P, n, fanout_rounds, k, guard)
    rec = _candidate("TQL+f", "fanout", P, A, n, ops2, 0, None, guard, simulate, t0, dict(search_best=int(best2)))
    assert rec["cnot_noflip"] == best2, ("TQL+f", rec["cnot_noflip"], best2)
    out.append(rec)
    finals["TQL+f"] = (ops2, 0)

    # TQL+rg: rank reduction, then Algorithm 1 without mask from the reduced support
    t0 = time.time()
    Qr, ref, Tr, rinfo = rank if rank is not None else G.rank_reduction(P, n)
    oracle = _Counter(lambda Q: tql2_best(Q, n, guard)[1].cx)
    Q2, ops3, best3, ev3, cap3 = propose_from(Qr, n, oracle, len(Tr), max_try=k, max_evals=None)
    T3 = [tuple(x) for x in Tr] + ops3
    rec = _candidate("TQL+rg", "rank+weight", P, A, n, T3, int(ref), None, guard, simulate, t0,
                     dict(search_evals=oracle.n, search_best=int(best3), search_capped=cap3,
                          rank=rinfo["rank"], dependent=rinfo["dependent"], rank_cnots=len(Tr)))
    assert rec["cnot_noflip"] == best3, ("TQL+rg", rec["cnot_noflip"], best3)
    out.append(rec)
    finals["TQL+rg"] = (T3, int(ref))

    # TQL+rx: full column-reduced echelon form after XOR with the best reference
    t0 = time.time()
    Qe, refe, circ, sinfo = synth if synth is not None else echelon_synthesis(P, n)
    # circuit for L^-1 applied after the loader maps Qe = L(S^ref) back to S^ref; as a "T" list for
    # apply_T / undo_T we need the forward list whose reverse is circ: T = reversed(circ) implements L.
    Tl = [tuple(x) for x in reversed(circ)]
    assert apply_T([x ^ refe for x in P], Tl) == Qe, "echelon map / synthesis mismatch"
    rec = _candidate("TQL+rx", "echelon+xref", P, A, n, Tl, int(refe), None, guard, simulate, t0, sinfo)
    out.append(rec)
    finals["TQL+rx"] = (Tl, int(refe))
    return out, finals


def echelon_synthesis(P, n):
    """Guard-independent part of TQL+rx: echelon map with XOR reference and its cheapest synthesis."""
    t0 = time.time()
    Qe, refe, Le, einfo = G.rref_map(P, n, None, xor_ref=True)
    lab, circ, allv = LS.best_synthesis(LS.gf2_inv(Le))
    return Qe, int(refe), [tuple(x) for x in circ], dict(pivots=einfo["pivots"], synth=lab, synth_cnots=len(circ),
                                                        synth_all=allv, synth_s=round(time.time() - t0, 3))


def guarded_on_supports(P, n, finals):
    """Diagnostic: guarded loader (cheaper rule) on the final supports of the unguarded searches."""
    out = {}
    for name, (T, m) in finals.items():
        if name.startswith("TQL0"):
            continue
        Q = apply_T([x ^ m for x in P], T)
        out[name] = int(tql2_best(Q, n, True)[1].cx) + len(T)
    return out

"""Grover–Rudolph-family baselines, reconstructed under the ATLAS uniform cost model (MR1).

Three published methods have no released re-implementation in the report package and were not
in its benchmark. They are rebuilt here from the papers' descriptions, as recorded in the Phase 2
notes (literature_corpus.json):

* SGR  — sparse Grover–Rudolph (Ramacciotti, Lefterovici, Rotundo, PRA 110, 032609 (2024), Sec. 3):
  binary tree of conditional R_y over a fixed qubit order, zero-amplitude branches skipped; each
  gate of level l is controlled on all l prefix qubits.
* MGR  — exact gate merging for sparse GR (Ramacciotti et al., arXiv:2604.24973, Sec. III, exact
  variant): rotations with equal angles are merged and controls are stripped as long as the merged
  gate stays away from every reachable prefix that needs a different operation (merging with
  virtual zero-angle gates on unreachable branches).
* PGR  — permutation Grover–Rudolph (Ramacciotti et al. 2024, Sec. 4): a dense state on
  m = ceil(log2 M) qubits followed by a permutation of basis states built from transpositions.

Cost model (identical to every other method of the benchmark, sparse_sp_benchmark.Cost):
k-controlled R_y = 8(k-1)+2 CNOTs (2 for k=1, 0 for k=0), k-controlled X = 8(k-1)+1 (1 for k=1),
clean ancillas k-1. The papers cost their gates with ancilla-free decompositions (16k-24 CNOTs for
MGR); re-costing them with clean ancillas is favourable to them and is the comparison the ATLAS
paper needs. PGR's transpositions use minimal control sets (greedy hitting set), which is also
favourable to PGR (the paper controls on all other qubits). Dense part of PGR: uniformly
controlled R_y (Möttönen, Gray code), 2^m - 2 CNOTs and 2^m - 1 rotations, as in the report's
lookup baseline.

Free choices (qubit order, dense qubits, assignment) are optimised for CNOT count over a fixed,
deterministic candidate list; ties are broken by the list order.

Every circuit is a gate list that `simulate()` executes on the sparse simulator; the fidelity is
checked by the driver.
"""
from __future__ import annotations

import math

import numpy as np

from sparse_sp_benchmark import Cost, apply_ry_cond, fidelity

N_RANDOM_ORDERS = 4
ORDER_SEED = 0


# ---------------------------------------------------------------------------
# gates: ('ry', q, cube, theta) | ('x', q, cube) | ('cx', c, t) | ('dense', D, {index: amp})
# cube = tuple of (qubit, value) pairs; empty cube = uncontrolled.
def _cube_ok(k, cube):
    for q, v in cube:
        if ((k >> q) & 1) != v:
            return False
    return True


def simulate(gates, n):
    st = {0: 1.0}
    for g in gates:
        if g[0] == "dense":
            _, D, amps = g
            st = {}
            for i, a in amps.items():
                key = 0
                for pos, q in enumerate(D):
                    if (i >> pos) & 1:
                        key |= 1 << q
                st[key] = float(a)
        elif g[0] == "ry":
            _, q, cube, th = g
            st = apply_ry_cond(st, lambda k, cube=cube: _cube_ok(k, cube), q, th)
        elif g[0] == "x":
            _, q, cube = g
            st = {(k ^ (1 << q) if _cube_ok(k, cube) else k): v for k, v in st.items()}
        elif g[0] == "cx":
            _, c, t = g
            st = {(k ^ (1 << t) if (k >> c) & 1 else k): v for k, v in st.items()}
        else:
            raise ValueError(g[0])
    return st


def cost_of(gates, n):
    c = Cost()
    for g in gates:
        if g[0] == "ry":
            c.mcry(len(g[2]))
        elif g[0] == "x":
            c.mcx(len(g[2]))
        elif g[0] == "cx":
            c.cx += 1
        elif g[0] == "dense":
            m = len(g[1])
            c.cx += max(2 ** m - 2, 0)
            c.rot += 2 ** m - 1
    return c


# ---------------------------------------------------------------------------
def qubit_orders(P, n):
    """Deterministic candidate list of qubit orders (first element processed first)."""
    P = np.asarray(P, dtype=np.int64)
    s = len(P)
    w = np.array([int(((P >> q) & 1).sum()) for q in range(n)])
    orders = {
        "identity": list(range(n)),
        "weight_desc": [int(q) for q in np.argsort(-w, kind="stable")],
        "weight_asc": [int(q) for q in np.argsort(w, kind="stable")],
        "balanced": [int(q) for q in np.argsort(np.abs(w - s / 2), kind="stable")],
    }
    rng = np.random.default_rng(ORDER_SEED)
    for t in range(N_RANDOM_ORDERS):
        orders[f"random{t}"] = [int(q) for q in rng.permutation(n)]
    return orders


def _levels(P, A, order):
    """Yield (level, qubit, ops) where ops maps each reachable prefix (tuple of bits of the first
    `level` qubits of `order`) to ('ry', theta) | ('x',) | ('id',)."""
    P = [int(x) for x in P]
    A = np.asarray(A, float)
    groups = {(): list(range(len(P)))}
    for lev, q in enumerate(order):
        ops = {}
        nxt = {}
        for pref, idx in groups.items():
            i0 = [j for j in idx if not (P[j] >> q) & 1]
            i1 = [j for j in idx if (P[j] >> q) & 1]
            if i0 and i1:
                w0 = A[i0[0]] if len(i0) == 1 else math.sqrt(float(np.sum(A[i0] ** 2)))
                w1 = A[i1[0]] if len(i1) == 1 else math.sqrt(float(np.sum(A[i1] ** 2)))
                ops[pref] = ("ry", 2 * math.atan2(w1, w0))
            elif i1:
                ops[pref] = ("x",)
            else:
                ops[pref] = ("id",)
            if i0:
                nxt[pref + (0,)] = i0
            if i1:
                nxt[pref + (1,)] = i1
        yield lev, q, ops
        groups = nxt


def _leaf_sign_fix(P, A, order):
    """Leaves reached through single-child chains keep the sign assigned by their last split; a
    support with M = 1 has a global sign only. Nothing to add: kept for clarity."""
    return []


def sgr_gates(P, A, n, order):
    gates = []
    for lev, q, ops in _levels(P, A, order):
        prefq = order[:lev]
        for pref, op in ops.items():
            cube = tuple(zip(prefq, pref))
            if op[0] == "ry":
                gates.append(("ry", q, cube, op[1]))
            elif op[0] == "x":
                gates.append(("x", q, cube))
    return gates


def _op_key(op):
    if op[0] == "ry":
        return ("ry", round(op[1], 12))
    return op


def _greedy_cubes(group, forbidden, L):
    """Cover the prefixes in `group` (ints over L prefix positions) with cubes that contain no
    prefix of `forbidden`; every group member is covered exactly once. Returns a list of
    (positions, value). Greedy hitting set per uncovered member (vectorised)."""
    G = np.asarray(group, dtype=np.int64)
    F = np.asarray(forbidden, dtype=np.int64)
    bitsL = np.arange(L, dtype=np.int64)
    uncovered = np.ones(len(G), dtype=bool)
    cubes = []
    for gi in range(len(G)):
        if not uncovered[gi]:
            continue
        p = int(G[gi])
        block = np.concatenate([F, G[~uncovered]]) if (~uncovered).any() else F
        S = []
        if block.size:
            Dm = ((block[:, None] ^ p) >> bitsL) & 1
            alive = np.ones(len(block), dtype=bool)
            while alive.any():
                cnt = Dm[alive].sum(0)
                b = int(np.argmax(cnt))
                S.append(b)
                alive &= Dm[:, b] == 0
        mask = 0
        for b in S:
            mask |= 1 << b
        mem = uncovered & (((G ^ p) & mask) == 0)
        uncovered &= ~mem
        cubes.append((sorted(S), p))
    return cubes


def _pref_int(pref):
    v = 0
    for i, bit in enumerate(pref):
        v |= bit << i
    return v


def mgr_gates(P, A, n, order):
    gates = []
    for lev, q, ops in _levels(P, A, order):
        prefq = order[:lev]
        if lev == 0:
            for pref, op in ops.items():
                if op[0] == "ry":
                    gates.append(("ry", q, (), op[1]))
                elif op[0] == "x":
                    gates.append(("x", q, ()))
            continue
        by_key = {}
        for pref, op in ops.items():
            by_key.setdefault(_op_key(op), []).append((pref, op))
        for key, items in by_key.items():
            if key[0] == "id":
                continue
            group = [_pref_int(pref) for pref, _ in items]
            forbidden = [_pref_int(pref) for pref in ops if _op_key(ops[pref]) != key]
            for S, pv in _greedy_cubes(group, forbidden, lev):
                cube = tuple((prefq[i], (pv >> i) & 1) for i in S)
                if key[0] == "ry":
                    gates.append(("ry", q, cube, items[0][1][1]))
                else:
                    gates.append(("x", q, cube))
    return gates


# ---------------------------------------------------------------------------
def _min_controls(states, a, p, n):
    """Greedy hitting set: bits S (excluding p) with the values of `a` such that no state in
    `states` other than a and a^e_p agrees with `a` on S."""
    others = np.array([s for s in states if s != a and s != (a ^ (1 << p))], dtype=np.int64)
    if not others.size:
        return []
    Dm = ((others[:, None] ^ a) >> np.arange(n, dtype=np.int64)) & 1
    Dm[:, p] = 0
    alive = np.ones(len(others), dtype=bool)
    S = []
    while alive.any():
        cnt = Dm[alive].sum(0)
        b = int(np.argmax(cnt))
        if cnt[b] == 0:
            raise RuntimeError("states not separable")
        S.append(b)
        alive &= Dm[:, b] == 0
    return S


def _transposition(gates, populated, a, b, n):
    """Swap basis states a and b (Hamming distance >= 1) and update `populated` (dict state->id)."""
    d = a ^ b
    p = (d & -d).bit_length() - 1
    others = [t for t in range(n) if t != p and (d >> t) & 1]
    for t in others:
        gates.append(("cx", p, t))
    conj = lambda s: s ^ sum(1 << t for t in others) if (s >> p) & 1 else s  # noqa: E731
    cur = [conj(s) for s in populated]
    a2 = conj(a)
    S = _min_controls(set(cur), a2, p, n)
    gates.append(("x", p, tuple((q, (a2 >> q) & 1) for q in S)))
    for t in reversed(others):
        gates.append(("cx", p, t))
    ia, ib = populated.pop(a, None), populated.pop(b, None)
    if ia is not None:
        populated[b] = ia
    if ib is not None:
        populated[a] = ib


def _dense_choices(P, n, m):
    P = np.asarray(P, dtype=np.int64)
    s = len(P)
    w = np.array([int(((P >> q) & 1).sum()) for q in range(n)])
    out = {
        "balanced": [int(q) for q in np.argsort(np.abs(w - s / 2), kind="stable")[:m]],
        "low": list(range(m)),
        "weight_desc": [int(q) for q in np.argsort(-w, kind="stable")[:m]],
    }
    return out


def pgr_gates(P, A, n, D):
    P = [int(x) for x in P]
    M = len(P)
    m = max(1, math.ceil(math.log2(M))) if M > 1 else 0
    if M == 1:
        gates = [("x", q, ()) for q in range(n) if (P[0] >> q) & 1]
        return gates
    emb = lambda i: sum(1 << q for pos, q in enumerate(D) if (i >> pos) & 1)  # noqa: E731
    # assignment: x_j -> dense index, greedy by Hamming distance (free choice)
    free_idx = list(range(2 ** m))
    assign = {}
    for j in range(M):
        dist = [bin(emb(i) ^ P[j]).count("1") for i in free_idx]
        k = int(np.argmin(dist))
        assign[j] = free_idx.pop(k)
    gates = [("dense", tuple(D), {assign[j]: float(A[j]) for j in range(M)})]
    populated = {emb(assign[j]): j for j in range(M)}        # basis state -> support index
    target = {j: P[j] for j in range(M)}
    order = sorted(range(M), key=lambda j: bin(emb(assign[j]) ^ P[j]).count("1"))
    for j in order:
        cur = next(s for s, jj in populated.items() if jj == j)
        if cur != target[j]:
            _transposition(gates, populated, cur, target[j], n)
    assert all(populated.get(P[j]) == j for j in range(M))
    return gates


# ---------------------------------------------------------------------------
def _best(P, A, n, builder, choices):
    best = None
    for name, ch in choices.items():
        g = builder(P, A, n, ch)
        c = cost_of(g, n)
        key = (c.cx, c.andg)
        if best is None or key < best[0]:
            best = (key, name, g, c)
    return best


def best_sgr(P, A, n):
    return _best(P, A, n, sgr_gates, qubit_orders(P, n))


def best_mgr(P, A, n):
    return _best(P, A, n, mgr_gates, qubit_orders(P, n))


def best_pgr(P, A, n):
    M = len(P)
    m = max(1, math.ceil(math.log2(M))) if M > 1 else 0
    return _best(P, A, n, pgr_gates, _dense_choices(P, n, m))


BUILDERS = {"SGR": best_sgr, "MGR": best_mgr, "PGR": best_pgr}
LABELS = {"SGR": "Sparse Grover-Rudolph (Ramacciotti 2024, Sec. 3)",
          "MGR": "Merged Grover-Rudolph, exact (Ramacciotti 2026)",
          "PGR": "Permutation Grover-Rudolph (Ramacciotti 2024, Sec. 4)"}


def run(key, P, A, n, simulate=True, choices=None):
    if choices is None:
        (cx, _), choice, gates, c = BUILDERS[key](P, A, n)
    else:
        builder = {"SGR": sgr_gates, "MGR": mgr_gates, "PGR": pgr_gates}[key]
        (cx, _), choice, gates, c = _best(P, A, n, builder, choices)
    d = dict(variant=LABELS[key], cnot=int(c.cx), toffoli=int(c.andg), rot=int(c.rot), anc=int(c.anc),
             simulated=False, fid=None, clean=None, notes=f"choice={choice}; gates={len(gates)}", choice=choice)
    if simulate:
        st = simulate_gates(gates, n)
        d.update(simulated=True, fid=float(fidelity(st, P, A, n)), clean=True, state=st)
    return d


simulate_gates = simulate


def cost(key, P, n, A, choices=None):
    """CNOT count used as the transform-search oracle. Rows of P keep the order of A (the
    transform permutes bits, not support elements), so the amplitudes stay attached. `choices`
    restricts the free choices (e.g. to the best qubit order of the untransformed run)."""
    if choices is None:
        return int(BUILDERS[key](P, A, n)[3].cx)
    builder = {"SGR": sgr_gates, "MGR": mgr_gates, "PGR": pgr_gates}[key]
    return int(_best(P, A, n, builder, choices)[3].cx)


def choice_dict(key, P, n, name):
    """The candidate-list entry `name` (as returned in run(...)['notes'])."""
    if key == "PGR":
        M = len(P)
        m = max(1, math.ceil(math.log2(M))) if M > 1 else 0
        return {name: _dense_choices(P, n, m)[name]}
    return {name: qubit_orders(P, n)[name]}

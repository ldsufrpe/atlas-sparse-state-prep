"""Linear reversible (CNOT-only) synthesis over GF(2) for the echelon pre-transform (MR2).

A circuit is a list of (control, target) CNOTs acting on column vectors x -> A x, with the
convention that CNOT(c, t) adds row c to row t of the matrix it is applied to (x_t ^= x_c).

Synthesizers
  pmh(A, s)            Patel–Markov–Hayes, section size s (Quant. Inf. Comput. 8, 282 (2008)).
  greedy(A, cost, ...) cost-minimising greedy: repeatedly apply the row addition that lowers the
                       cost function most (Goubault de Brugière et al., ACM TQC 2, 11 (2021)),
                       cost functions: sum of column weights ('sum'), sum of log2 column weights
                       ('log'), sum of squared column weights ('sq'); ties broken by a seeded RNG,
                       best of `restarts`.
  best_synthesis(A)    min over {pmh s=1..6, greedy x 3 costs} applied to A, A^-1, A^T, A^-T
                       (a circuit for A^T gives one for A by reversing it and swapping control and
                       target; a circuit for A^-1 gives one for A by reversing it).

Every returned circuit is checked to implement A exactly (`implements`).
"""
from __future__ import annotations

import math

import numpy as np


def gf2_inv(A):
    A = np.array(A, dtype=np.uint8) % 2
    n = A.shape[0]
    M = np.concatenate([A, np.eye(n, dtype=np.uint8)], axis=1)
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, n) if M[i, c]), None)
        if piv is None:
            raise ValueError("singular")
        M[[r, piv]] = M[[piv, r]]
        for i in range(n):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        r += 1
    return M[:, n:]


def apply_circuit(circ, n):
    """Matrix of the circuit (product of row additions, first gate applied first)."""
    A = np.eye(n, dtype=np.uint8)
    for c, t in circ:
        A[t] ^= A[c]
    return A


def implements(circ, A):
    return np.array_equal(apply_circuit(circ, A.shape[0]), np.asarray(A, dtype=np.uint8) % 2)


def _reduce_to_identity_pmh(A, s):
    """PMH: returns the row operations (c, t) that reduce A to the identity (A' = E_k...E_1 A = I)."""
    A = np.array(A, dtype=np.uint8) % 2
    n = A.shape[0]
    ops = []

    def lower(A):
        ops_l = []
        for sec in range(math.ceil(n / s)):
            c0, c1 = sec * s, min(n, (sec + 1) * s)
            patt = {}
            for r in range(c0, n):
                p = tuple(A[r, c0:c1])
                if not any(p):
                    continue
                if p in patt:
                    A[r] ^= A[patt[p]]
                    ops_l.append((patt[p], r))
                else:
                    patt[p] = r
            for c in range(c0, c1):
                diag_one = bool(A[c, c])
                for r in range(c + 1, n):
                    if A[r, c]:
                        if not diag_one:
                            A[c] ^= A[r]
                            ops_l.append((r, c))
                            diag_one = True
                        A[r] ^= A[c]
                        ops_l.append((c, r))
        return ops_l

    ops += lower(A)                      # A is now upper triangular
    At = A.T.copy()
    ops_t = lower(At)                    # reduce the transpose of the upper part
    ops += [(t, c) for (c, t) in ops_t]  # row op on A^T == column op on A, written as row ops on A
    return ops, A


def pmh(A, s=2):
    """Circuit implementing A with PMH section size s."""
    A = np.array(A, dtype=np.uint8) % 2
    n = A.shape[0]
    B = A.copy()
    ops_low = []
    # lower elimination on B
    for sec in range(math.ceil(n / s)):
        c0, c1 = sec * s, min(n, (sec + 1) * s)
        patt = {}
        for r in range(c0, n):
            p = tuple(B[r, c0:c1])
            if not any(p):
                continue
            if p in patt:
                B[r] ^= B[patt[p]]
                ops_low.append((patt[p], r))
            else:
                patt[p] = r
        for c in range(c0, c1):
            if not B[c, c]:
                r = next((r for r in range(c + 1, n) if B[r, c]), None)
                if r is None:
                    raise ValueError("singular")
                B[c] ^= B[r]
                ops_low.append((r, c))
            for r in range(c + 1, n):
                if B[r, c]:
                    B[r] ^= B[c]
                    ops_low.append((c, r))
    # B is upper triangular with unit diagonal; eliminate its transpose (lower) the same way
    C = B.T.copy()
    ops_up = []
    for sec in range(math.ceil(n / s)):
        c0, c1 = sec * s, min(n, (sec + 1) * s)
        patt = {}
        for r in range(c0, n):
            p = tuple(C[r, c0:c1])
            if not any(p):
                continue
            if p in patt:
                C[r] ^= C[patt[p]]
                ops_up.append((patt[p], r))
            else:
                patt[p] = r
        for c in range(c0, c1):
            for r in range(c + 1, n):
                if C[r, c]:
                    C[r] ^= C[c]
                    ops_up.append((c, r))
    assert np.array_equal(C, np.eye(n, dtype=np.uint8))
    # E_low B0 = B ; F C0 = I with C0 = B^T  ->  B = (F^T)^{-1}... assemble by verification below
    # Row ops on B^T are column ops on B: B * G = I where G = prod of column ops (c->r means col r ^= col c)
    # A = E_low^{-1} B, B = G^{-1}; circuit for A: apply G^{-1} then E_low^{-1}.
    circ = []
    # G^{-1} as row ops: column op "col r ^= col c" on B equals right-multiplying by (I + e_c e_r^T);
    # its inverse is itself. B = (I+e_{c_k} e_{r_k}^T) ... (I+e_{c_1} e_{r_1}^T). Acting on x: x -> B x
    # applies the factors right to left: first (c_1, r_1)^T factor, i.e. row op "x_c ^= x_r".
    for c, r in ops_up:
        circ.append((r, c))
    circ = circ[::-1]
    for c, t in reversed(ops_low):
        circ.append((c, t))
    if not implements(circ, A):
        # fall back to verified assembly order (robust to the convention): try the 4 orders
        cand = []
        up = [(r, c) for c, r in ops_up]
        lo = list(ops_low)
        for u in (up, up[::-1]):
            for l in (lo, lo[::-1]):
                for order in ((u, l), (l, u)):
                    cc = list(order[0]) + list(order[1])
                    if implements(cc, A):
                        cand.append(cc)
        if not cand:
            raise RuntimeError("PMH assembly failed")
        circ = min(cand, key=len)
    return circ


def _colw(A):
    return A.sum(axis=0).astype(np.int64)


COSTS = {
    "sum": lambda A: int(A.sum()),
    "log": lambda A: float(np.log2(np.maximum(_colw(A), 1)).sum()),
    "sq": lambda A: int((_colw(A) ** 2).sum()),
}


G_FUN = {"sum": lambda w: w.astype(float),
         "log": lambda w: np.log2(np.maximum(w, 1).astype(float)),
         "sq": lambda w: (w.astype(float)) ** 2}


def greedy(A, cost="sum", restarts=4, seed=0, max_steps=None):
    """Greedy reduction of A to the identity by row additions; returns a circuit for A.
    The cost change of every candidate (c, t) is computed at once: adding row c to row t moves
    column j's weight by +1 where r_c=1, r_t=0 and by -1 where r_c=1, r_t=1, so
    Delta[c,t] = (B*up) (1-B)^T + (B*down) B^T with up_j = g(w_j+1)-g(w_j), down_j = g(w_j-1)-g(w_j)."""
    A0 = np.array(A, dtype=np.uint8) % 2
    n = A0.shape[0]
    g = G_FUN[cost]
    best = None
    rng = np.random.default_rng(seed)
    max_steps = max_steps or 4 * n * n
    I = np.eye(n, dtype=np.uint8)
    for rs in range(restarts):
        B = A0.copy()
        ops = []
        ok = True
        while not np.array_equal(B, I):
            w = B.sum(axis=0).astype(np.int64)
            up = g(w + 1) - g(w)
            down = g(np.maximum(w - 1, 0)) - g(w)
            Bf = B.astype(float)
            D = (Bf * up) @ (1.0 - Bf).T + (Bf * down) @ Bf.T
            np.fill_diagonal(D, np.inf)
            vmin = D.min()
            if not vmin < -1e-12:
                rest = pmh(B, 1)
                circ = rest + [(c, t) for (c, t) in reversed(ops)]
                if best is None or len(circ) < len(best):
                    best = circ
                ok = False
                break
            ties = np.argwhere(D <= vmin + 1e-12)
            c, t = (ties[int(rng.integers(len(ties)))] if rs else ties[0])
            c, t = int(c), int(t)
            B[t] ^= B[c]
            ops.append((c, t))
            if len(ops) > max_steps:
                ok = False
                break
        if ok:
            circ = list(reversed(ops))
            if best is None or len(circ) < len(best):
                best = circ
    assert implements(best, A0), "greedy circuit wrong"
    return best


def variants(A):
    """Yield (label, circuit for A) over synthesizers x {A, A^-1, A^T, A^-T}."""
    A = np.array(A, dtype=np.uint8) % 2
    Ai = gf2_inv(A)
    forms = {"A": A, "Ainv": Ai, "AT": A.T.copy(), "AinvT": Ai.T.copy()}
    synths = [(f"pmh{s}", lambda X, s=s: pmh(X, s)) for s in range(1, 7)]
    synths += [(f"greedy_{c}", lambda X, c=c: greedy(X, c)) for c in COSTS]
    for fname, X in forms.items():
        for sname, fn in synths:
            circ = fn(X)
            if fname == "A":
                out = circ
            elif fname == "Ainv":
                out = list(reversed(circ))
            elif fname == "AT":
                out = [(t, c) for (c, t) in reversed(circ)]
            else:
                out = [(t, c) for (c, t) in circ]
            assert implements(out, A), (fname, sname)
            yield f"{sname}/{fname}", out


def best_synthesis(A):
    best = None
    allv = {}
    for lab, circ in variants(A):
        allv[lab] = len(circ)
        if best is None or len(circ) < len(best[1]):
            best = (lab, circ)
    return best[0], best[1], allv

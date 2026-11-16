"""GF(2) maps of the support used as pre-transforms (report Discussion; Chen et al. Sec. 3.2).

Conventions: a support is a list of ints (bit q = qubit q). A CNOT (c, t) maps every configuration
x to x with x_t ^= x_c, i.e. a column operation on the M x n support matrix. A list of CNOTs T and
an X mask b define y = L (x ^ b); the state is restored after the loader by T reversed, then X^b.

rank_reduction(P, n)   Chen et al.'s compression as reported in the report's test: XOR with the
                       configuration that minimises the total weight, then zero each of the n - r
                       linearly dependent columns with CNOTs from the pivot columns, each dependent
                       column written as the XOR of the fewest pivot columns (exhaustive over
                       subsets up to size 3, else the elimination expression).
rref_map(P, n, k=None) column-reduced echelon form of the support matrix by Gauss-Jordan on S^T,
                       returning the invertible n x n map L (y = L x) for the first k pivots
                       (k = None: full form). L is applied classically; the circuit must
                       implement L^{-1}, synthesised by linsynth.best_synthesis.
"""
from __future__ import annotations

import itertools

import numpy as np


def to_mat(P, n):
    return ((np.asarray(P, dtype=np.int64)[:, None] >> np.arange(n)) & 1).astype(np.uint8)


def from_mat(B):
    return [int(x) for x in (B.astype(np.int64) << np.arange(B.shape[1])).sum(1)]


def apply_cnots(P, T):
    Q = list(P)
    for c, t in T:
        Q = [x ^ (1 << t) if (x >> c) & 1 else x for x in Q]
    return Q


def best_reference(P, n):
    """Configuration of the support whose XOR minimises the total Hamming weight."""
    B = to_mat(P, n)
    best = None
    for i, x in enumerate(P):
        w = int((B ^ B[i]).sum())
        if best is None or w < best[0]:
            best = (w, x)
    return best[1]


def gf2_rank_cols(B):
    """Pivot columns (greedy left to right) of the M x n matrix B over GF(2)."""
    A = B.T.copy().astype(np.uint8)   # rows = columns of B
    n = A.shape[0]
    basis = []      # list of (vector as int over rows of B, column index)
    piv = []
    vecs = [int("".join(map(str, A[j][::-1])), 2) if A.shape[1] else 0 for j in range(n)]
    red = {}
    for j, v in enumerate(vecs):
        x = v
        for b, (bv, _) in sorted(red.items(), reverse=True):
            if (x >> b) & 1:
                x ^= bv
        if x:
            hb = x.bit_length() - 1
            red[hb] = (x, j)
            piv.append(j)
    return piv


def rank_reduction(P, n, max_subset=3):
    ref = best_reference(P, n)
    Q = [x ^ ref for x in P]
    B = to_mat(Q, n)
    piv = gf2_rank_cols(B)
    dep = [j for j in range(n) if j not in piv]
    T = []
    colint = lambda j: int("".join(map(str, B[:, j][::-1])), 2)  # noqa: E731
    pv = {j: colint(j) for j in piv}
    for j in dep:
        target = colint(j)
        if target == 0:
            continue
        found = None
        for k in range(1, max_subset + 1):
            for sub in itertools.combinations(piv, k):
                acc = 0
                for s in sub:
                    acc ^= pv[s]
                if acc == target:
                    found = sub
                    break
            if found:
                break
        if found is None:
            # general expression by elimination over the pivot basis
            basis = [(pv[s], (s,)) for s in piv]
            x, used = target, []
            red = {}
            for v, s in basis:
                y, comb = v, set(s)
                for hb, (bv, bc) in sorted(red.items(), reverse=True):
                    if (y >> hb) & 1:
                        y ^= bv
                        comb ^= bc
                if y:
                    red[y.bit_length() - 1] = (y, comb)
            comb = set()
            for hb, (bv, bc) in sorted(red.items(), reverse=True):
                if (x >> hb) & 1:
                    x ^= bv
                    comb ^= bc
            assert x == 0
            found = tuple(sorted(comb))
        for s in found:
            T.append((s, j))
    Q2 = apply_cnots(Q, T)
    assert all(((x >> j) & 1) == 0 for x in Q2 for j in dep)
    return Q2, ref, T, dict(rank=len(piv), dependent=len(dep))


def rref_map(P, n, k=None, xor_ref=False):
    """Return (Q, ref, L) with Q = L (P ^ ref) column-reduced (first k pivots), L invertible."""
    ref = best_reference(P, n) if xor_ref else 0
    B = to_mat([x ^ ref for x in P], n).T.copy()     # n x M ; row ops on this = CNOTs on the qubits
    nrow, M = B.shape
    L = np.eye(nrow, dtype=np.uint8)
    r = 0
    for col in range(M):
        if k is not None and r >= k:
            break
        p = next((i for i in range(r, nrow) if B[i, col]), None)
        if p is None:
            continue
        if p != r:                                   # row swap = 3 CNOTs; record as additions
            B[r] ^= B[p]; L[r] ^= L[p]
        for i in range(nrow):
            if i != r and B[i, col]:
                B[i] ^= B[r]; L[i] ^= L[r]
        r += 1
        if r == nrow:
            break
    Q = from_mat(B.T.copy())
    # check: y = L x for every configuration
    X = to_mat([x ^ ref for x in P], n).T
    assert np.array_equal((L.astype(np.int64) @ X.astype(np.int64)) % 2, B.astype(np.int64))
    return Q, ref, L, dict(pivots=r)

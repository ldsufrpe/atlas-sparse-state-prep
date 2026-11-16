"""Greedy affine transform (Algorithm 1 of the report) with a deterministic evaluation cap.

`propose_capped` is `sparse_sp_benchmark.propose` (weight objective: majority X mask, candidates
ranked by Delta_ct = N_c - 2 N_ct, the first of the k best candidates that lowers the exact cost
including the transform CNOTs is accepted) with one addition: the search stops after
`max_evals` exact-cost evaluations. With `max_evals=None` it is identical to `propose`
(checked in smoke_test.py). The report capped the plug-in searches by wall-clock time
(120–300 s), which is machine dependent; the cap here is a count.
"""
from __future__ import annotations

import numpy as np

from sparse_sp_benchmark import from_bits, to_bits


def propose_capped(P, n, loader_cost, max_try=12, max_evals=None, use_mask=True):
    B = to_bits(P, n)
    M = len(P)
    b = (B.sum(0) > M / 2).astype(np.int64) if use_mask else np.zeros(n, dtype=np.int64)
    B = B ^ b
    ops = []
    best = loader_cost(from_bits(B))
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
            cst = loader_cost(from_bits(B2)) + len(ops) + 1
            evals += 1
            if cst < best:
                B, best, acc = B2, cst, True
                ops.append((int(c), int(t)))
                break
        if capped or not acc:
            break
    return from_bits(B), b, ops, best, dict(evals=evals, capped=capped)

"""Generate independent random-support instances for the replicate study (MR5).

Protocol of the report's random control (estados_base_*.npz, 'Aleatório'): 1024 distinct basis
strings drawn uniformly from {0,1}^n, i.i.d. standard-normal amplitudes; the M-state supports are
the top-M by |c_j| (stable), renormalised (same loader rule as 2026-11-13_benchmark40).
Seeds: 2001-2004 for each n in {20, 32, 48, 60}; seed s and n determine the instance through
np.random.default_rng([s, n]). With the original instance of the report this gives five
independent instances per (n, M).
"""
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "data", "replicates.npz"))
NS = (20, 32, 48, 60)
SEEDS = (2001, 2002, 2003, 2004)
K = 1024


def instance(n, seed):
    rng = np.random.default_rng([seed, n])
    keys = set()
    out = []
    while len(out) < K:
        x = int(rng.integers(0, 2 ** n, dtype=np.int64)) if n < 63 else None
        if x not in keys:
            keys.add(x)
            out.append(x)
    amps = rng.standard_normal(K)
    return np.array(out, dtype=np.int64), amps


def main():
    arrs = {}
    for n in NS:
        for s in SEEDS:
            k, a = instance(n, s)
            arrs[f"rand{n}_s{s}|keys"] = k
            arrs[f"rand{n}_s{s}|amps"] = a
            arrs[f"rand{n}_s{s}|n"] = np.int64(n)
    np.savez(OUT, **arrs)
    print(OUT, len(arrs) // 3, "instances")


if __name__ == "__main__":
    main()

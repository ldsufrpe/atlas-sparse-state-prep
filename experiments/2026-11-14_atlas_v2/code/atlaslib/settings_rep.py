"""Support loader for the replicate instances (data/replicates.npz); same truncation rule as
2026-11-13_benchmark40 (top-M by |c_j|, stable, renormalised). Setting ids: rand<n>_s<seed>.
Installed as atlaslib/settings.py in this experiment (the vendored E1 modules import `settings`)."""
from __future__ import annotations

import hashlib
import os

import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data", "replicates.npz")
MS = (16, 64, 256, 1024)
NS = (20, 32, 48, 60)
SEEDS = (2001, 2002, 2003, 2004)
DATASETS = [(f"rand{n}_s{s}", "Random", n, "replicates", f"rand{n}_s{s}", f"Random, n={n}, seed {s}")
            for n in NS for s in SEEDS]
DATASET_BY_ID = {d[0]: d for d in DATASETS}


def all_settings():
    return [(d[0], M) for d in DATASETS for M in MS]


def raw_arrays(setting_id):
    D = np.load(DATA)
    return D[setting_id + "|keys"].astype(np.int64), D[setting_id + "|amps"].astype(float), int(D[setting_id + "|n"])


def load_support(setting_id, M, truncation="topM"):
    K, Am, n = raw_arrays(setting_id)
    if truncation != "topM":
        raise ValueError("replicates use top-M only")
    idx = np.argsort(-np.abs(Am), kind="stable")[:M]
    P = [int(x) for x in K[idx]]
    A = np.asarray(Am[idx], dtype=float)
    A = A / np.linalg.norm(A)
    assert len(set(P)) == M
    return P, A, n


def support_hash(P, A):
    h = hashlib.sha256()
    h.update(np.asarray(P, dtype=np.uint64).tobytes())
    h.update(np.asarray(A, dtype=np.float64).tobytes())
    return h.hexdigest()


def family_of(setting_id):
    return "Random"


def n_of(setting_id):
    return DATASET_BY_ID[setting_id][2]

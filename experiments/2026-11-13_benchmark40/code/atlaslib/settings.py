"""Benchmark settings of the 40-setting ATLAS benchmark.

One function, `load_support`, returns the support P (list of int, bit q of the
integer = qubit q) and the real amplitudes A (unit norm) of a setting. Every
method of the benchmark receives the support produced here, so all methods are
compared on identical inputs.

Truncation conventions
----------------------
- ``"topM"`` (canonical): the M largest |c_j|, ties broken by the stored order
  (stable sort), renormalised. This is the rule stated in the report package
  (LEIA-ME.txt: "M maiores |c_j|, renormalizar").
- ``"firstM"`` (report-reproduction only): the first M entries in stored order.
  The stored Hubbard arrays are already sorted by |c_j|, so both rules agree on
  them; the stored random arrays are not sorted, and the two rules give almost
  disjoint supports for M < 1024. Several report-package competitor drivers use
  ``K[:M]`` (= firstM) while the own-backend driver uses top-M; the conventions
  are kept apart so the port can be checked against the report CSVs.
"""
from __future__ import annotations

import hashlib
import os

import numpy as np

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "data")
NPZ_SMALL = os.path.join(DATA_DIR, "estados_base_benchmark.npz")
NPZ_LARGE = os.path.join(DATA_DIR, "estados_base_n_grande.npz")

MS = (16, 64, 256, 1024)

# (setting_id, family, n, source file, key prefix, report label)
DATASETS = [
    ("hub16", "Hubbard", 16, "small", "hub16", "Hubbard, n=16 (FCI)"),
    ("hub20", "Hubbard", 20, "small", "hub20", "Hubbard, n=20 (FCI)"),
    ("hub24", "Hubbard", 24, "large", "Hubbard 24 qubits (FCI)", "Hubbard, n=24 (FCI)"),
    ("hub32", "Hubbard", 32, "large", "Hubbard 32 qubits (MP1+T2²)", "Hubbard, n=32 (MP1+T2²)"),
    ("hub48", "Hubbard", 48, "large", "Hubbard 48 qubits (MP1+T2²)", "Hubbard, n=48 (MP1+T2²)"),
    ("hub60", "Hubbard", 60, "large", "Hubbard 60 qubits (MP1+T2²)", "Hubbard, n=60 (MP1+T2²)"),
    ("rand20", "Random", 20, "small", "rand20", "Random, n=20"),
    ("rand32", "Random", 32, "large", "Aleatório 32 qubits", "Random, n=32"),
    ("rand48", "Random", 48, "large", "Aleatório 48 qubits", "Random, n=48"),
    ("rand60", "Random", 60, "large", "Aleatório 60 qubits", "Random, n=60"),
]
DATASET_BY_ID = {d[0]: d for d in DATASETS}

# Labels used in the report-package CSVs (column `conjunto`), for the port check.
REPORT_CONJUNTO = {
    "hub16": "Hubbard 16 qubits", "hub20": "Hubbard 20 qubits", "rand20": "Aleatório 20 qubits",
    "hub24": "Hubbard 24 qubits (FCI)", "hub32": "Hubbard 32 qubits (MP1+T2²)",
    "hub48": "Hubbard 48 qubits (MP1+T2²)", "hub60": "Hubbard 60 qubits (MP1+T2²)",
    "rand32": "Aleatório 32 qubits", "rand48": "Aleatório 48 qubits", "rand60": "Aleatório 60 qubits",
}


def all_settings():
    """The 40 (setting_id, M) pairs in a fixed order."""
    return [(d[0], M) for d in DATASETS for M in MS]


def raw_arrays(setting_id: str):
    """Stored keys (int64) and amplitudes (float64) of a data set, plus n."""
    sid, fam, n, src, key, _ = DATASET_BY_ID[setting_id]
    if src == "small":
        D = np.load(NPZ_SMALL)
        return D[key + "_keys"].astype(np.int64), D[key + "_amps"].astype(float), n
    D = np.load(NPZ_LARGE)
    return D[key + "|keys"].astype(np.int64), D[key + "|amps"].astype(float), int(D[key + "|n"])


def load_support(setting_id: str, M: int, truncation: str = "topM"):
    """Return (P, A, n): support as list of python ints, unit-norm amplitudes, qubit count."""
    K, Am, n = raw_arrays(setting_id)
    if truncation == "topM":
        idx = np.argsort(-np.abs(Am), kind="stable")[:M]
    elif truncation == "firstM":
        idx = np.arange(M)
    else:
        raise ValueError(truncation)
    P = [int(x) for x in K[idx]]
    A = np.asarray(Am[idx], dtype=float)
    A = A / np.linalg.norm(A)
    assert len(set(P)) == M
    return P, A, n


def support_hash(P, A) -> str:
    """sha256 of the (support, amplitude) pair, for the run log."""
    h = hashlib.sha256()
    h.update(np.asarray(P, dtype=np.uint64).tobytes())
    h.update(np.asarray(A, dtype=np.float64).tobytes())
    return h.hexdigest()


def family_of(setting_id: str) -> str:
    return DATASET_BY_ID[setting_id][1]


def n_of(setting_id: str) -> int:
    return DATASET_BY_ID[setting_id][2]

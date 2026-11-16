"""Build the benchmark instances of Chen et al. (arXiv:2608.20593) from their published data
repository (qdk-chemistry-data/SparseStatePrep2026, copied to data/ and code/third_party/).

Bit convention: qubit q = position q of the occupation vector / bitstring (alpha block, then
beta block for the generated and F2 instances). The cost of every ATLAS backend is invariant
under a relabelling of qubits except through index-order tie-breaks, so the convention only
fixes those tie-breaks.

Instances
  chemical  eight SparseCI-24 wavefunctions (data/input_wavefunctions.json), coefficients normalised
  F2        F2 CASCI(8 orbitals, n = 16) truncated to its first d = 2..14 determinants (file order,
            which is by decreasing |c|), renormalised; '2' -> alpha and beta, 'u' -> alpha, 'd' -> beta
  random    the random protocol of estimate_random_matrix.py: half filling, d = n configurations
            sampled by random excitations from Hartree-Fock (generate_determinants_matrix, seed),
            coefficients rng(seed=[seed, n]).random(d) - 0.5, normalised. Seed 42 is the published
            instance; seeds 1000-1003 are replicates for the seed-to-seed spread.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "third_party"))
from generate_random_matrix import generate_determinants_matrix  # noqa: E402

QUBITS = [4, 8, 12, 16, 20, 30, 40, 50, 60]
SEEDS = [42, 1000, 1001, 1002, 1003]


def bits_to_int(row):
    return int(sum(int(b) << q for q, b in enumerate(row)))


def random_instance(n, seed):
    n_orb = n // 2
    n_el = n_orb
    n_a = n_el // 2
    n_b = n_el - n_a
    d = min(max(2, math.ceil(1.0 * n)), math.comb(n_orb, n_a) * math.comb(n_orb, n_b))
    mat = generate_determinants_matrix(n_electrons=n_el, n_orbitals=n_orb, n_dets=d, seed=seed)
    rng = np.random.default_rng(seed=[seed, n])
    c = rng.random(d) - 0.5
    c = c / np.linalg.norm(c)
    return [bits_to_int(r) for r in mat[:d]], [float(x) for x in c]


def f2_bits(det):
    norb = len(det)
    occ = [0] * (2 * norb)
    for i, ch in enumerate(det):
        if ch in "2u":
            occ[i] = 1
        if ch in "2d":
            occ[norb + i] = 1
    return bits_to_int(occ)


def main():
    inst = []
    wf = json.load(open(os.path.join(ROOT, "data", "input_wavefunctions.json")))
    for name, m in wf.items():
        if name == "F2":
            continue
        P = [bits_to_int([int(ch) for ch in s]) for s in m["bitstrings"]]
        c = np.asarray(m["coeffs"], float)
        c = c / np.linalg.norm(c)
        inst.append(dict(inst_id=f"chem_{name}", source="chemical", molecule=name, n=int(m["n_qubits"]),
                         d=len(P), seed=None, P=P, A=[float(x) for x in c]))
    f2 = json.load(open(os.path.join(ROOT, "data", "f2.json")))
    f2 = f2[0] if isinstance(f2, list) else f2
    dets = f2["sparse_ci_finder"]["determinants"]
    for d in range(2, len(dets) + 1):
        P = [f2_bits(e["det"]) for e in dets[:d]]
        c = np.asarray([e["coeff"] for e in dets[:d]], float)
        c = c / np.linalg.norm(c)
        assert len(set(P)) == d
        inst.append(dict(inst_id=f"F2_d{d:02d}", source="F2", molecule="F2", n=16, d=d, seed=None,
                         P=P, A=[float(x) for x in c]))
    for seed in SEEDS:
        for n in QUBITS:
            P, A = random_instance(n, seed)
            assert len(set(P)) == len(P) and all(bin(x).count("1") == n // 2 for x in P)
            inst.append(dict(inst_id=f"rand_n{n:02d}_s{seed}", source="random", molecule=None, n=n,
                             d=len(P), seed=seed, P=P, A=A))
    json.dump(inst, open(os.path.join(ROOT, "data", "instances.json"), "w"), indent=0)
    print(len(inst), "instances;", {s: sum(1 for i in inst if i["source"] == s) for s in ("chemical", "F2", "random")})


if __name__ == "__main__":
    main()

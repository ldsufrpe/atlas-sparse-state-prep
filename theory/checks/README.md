# Synthetic supports for the scaling figure

This folder holds only what `experiments/2026-11-14_atlas_v2/code/scaling_v2.py` reads from outside the experiment folders. It sits at `theory/checks/` because that script looks for the files at this path.

- `out/synthetic.csv`: the untransformed tree loader TQ-L on 110 synthetic w-excitation-bounded supports (w = 2, 4, 6, 8, with 24, 28, 30 and 28 supports; n = 12–60; M = 16, 64, 256), under both tree rules, so 220 rows. All 110 enter `results/scaling_v2.csv` and the scaling statistics; the scaling figure plots the w = 2 and w = 4 supports only.
- `out/settings_M0-256.csv`, `out/settings_M1024-1024_hub.csv`, `out/settings_M1024-1024_rand.csv`: support statistics (Hamming diameter D, number of varying qubits) and TQ-L counts of the benchmark settings. `scaling_v2.py` uses them only for a cross-check.
- `check_bounds.py`: generates these files. The supports are drawn with the fixed seed 20261113. It imports the frozen code of `experiments/2026-11-13_benchmark40/code` and does not modify it.
- `tql_instrumented.py`: a node-by-node re-derivation of the TQ-L CNOT count, used by `check_bounds.py`.

Regenerate from the repository root:

```sh
OMP_NUM_THREADS=1 .venv/bin/python theory/checks/check_bounds.py synthetic
OMP_NUM_THREADS=1 .venv/bin/python theory/checks/check_bounds.py settings 256 0
FAST=1 ONLY=hub OMP_NUM_THREADS=1 .venv/bin/python theory/checks/check_bounds.py settings 1024 1024
FAST=1 ONLY=rand OMP_NUM_THREADS=1 .venv/bin/python theory/checks/check_bounds.py settings 1024 1024
```

The two M = 1024 commands write `out/settings_M1024-1024_hub.csv` and `out/settings_M1024-1024_rand.csv`. In the code, intermediate bounds have names such as `thm1` or `Lemma 6`, which follow the authors' working notes. The paper's statements are Corollary 3 (upper bound) and Theorem 8 (lower bound).

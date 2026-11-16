# Port notes: Li–Luo nearly-optimal SQSP (`lilu`)

Method: Li & Luo, *Nearly Optimal Circuit Size for Sparse Quantum State Preparation*, arXiv:2406.16142v2
(ICALP 2025): Alg. 1 / Thm 1 (ancilla-free, sparse permutation by groups of m transpositions, Lemma 8/12) and
Alg. 2 / Thm 19 (with ancillas: Lemma 9 (n, r)-unary encoding + Lemma 18 unary→binary). Re-implementation
of the report package. The deviations it declares are listed in `main.tex`, `tab:impl`: the order of
Lemma 18 is changed and G(α, β) is replaced.

Files: `run_lilu.py` (runner, `METHOD = "Li-Luo"`), `validate_lilu.py`, `validation_lilu.csv`.

## What was patched

Nothing. `lilu_sqsp.py` and `lilu_ngrande.py` are byte-identical to the report copies after CRLF→LF.
`lilu_sqsp.py` imports `sparse_sp_benchmark`, which resolves to `code/atlaslib/sparse_sp_benchmark.py`
through `_bootstrap`. The Windows `.npz` paths (`NPZ`) are left in place. They are used only by the report's
own `run()` functions, which read the `.npz` directly. The runner calls the construction (`alg1_cost`,
`alg2`, `alg2_cost`, `sim`) with `(P, A, n)` from `settings.load_support`, and repeats the report's
variant loops (`best_alg1`, the r loops of `run()` and of `lilu_ngrande.run()`).

**Reference module version.** The report ran against a local `sparse_sp_benchmark.py`. The port uses the
report version. All counts on the report supports are equal to the report CSVs (below), so the module
version changes nothing that was checked.

## Determinism

There is no wall-clock budget. Alg. 1 tries 8 random pair orders and orientations per group
(`group_circuit`, `tries=8`) with Python's `random.Random(1)`, created inside `alg1` per call, with
`seed=1` as in the report. This is deterministic: an int seed with Mersenne Twister, and `shuffle`/`random`
are stable across Python 3 versions. **It is kept on purpose instead of `np.random.default_rng`.** Changing
the generator would change the published Alg. 1 counts, and the port is meant to reproduce them. This is the
one place where the port departs from the INTERFACE rule "every random choice uses default_rng". The
constants are `ALG1_TRIES = 8` and `ALG1_SEED = 1` in `run_lilu.py`. Two calls of `run()` on `rand20`,
M=64, firstM gave identical dicts.

## Variants (same protocol as the report)

- n ≤ 20 (`lilu_sqsp.run`):
  - `Alg.1 (Thm 1) uniform model`, swept over m ∈ {2^0..2^8} (m ≤ M) and pairing ∈ {sorted, input}, best CNOT;
  - `Alg.1 (Thm 1) ancilla-free`, the same sweep with Barenco 7.2/7.3 and Toffoli = 6 CNOT;
  - `Alg.2 (Thm 19) r=1`, `r=2`, `r=4`.
- n ≥ 24 (`lilu_ngrande.run`): `Alg.1 (Thm 1) uniform model` and `Alg.2 (Thm 19) best r`, with
  r ∈ {2, 3, 4, 5, 6}.
- Not produced: the report's `cota inferior Thm 21` rows. They are lower bounds, not circuits, and have no
  CNOT count. They remain available as `lilu_sqsp.lb_thm21`.

Dict fields: `cnot`, `toffoli` and `rot` come from `Cost.d()`. `anc` is the Alg. 1 uniform model value
max(k − 1) of the C^kX, or 0 for the ancilla-free variant. For Alg. 2 it is register M + ancilla a + any
extra clean ancillas. No flag is involved. Extra fields: `report_variant` (the CSV label) and `params`.
Simulation uses `lilu_sqsp.sim` (dict simulator), with `fid` from `fidelity()`. `clean` checks that no
amplitude lies outside the n data qubits.
Benchmark value: `min_cnot(rows)`. The min-CNOT variant is Alg. 1 for small M and Alg. 2 (r = 4, or best r)
for large M.

## Validation (`validation_lilu.csv`)

Settings: hub16, hub20, rand20 at M = 16, 64, 256, 1024, plus hub32 and rand32 at M = 16, 64, with `topM`
and `firstM`. For Hubbard the support is identical, so it is run once. Also hub60 at M = 256, a run-time probe for the n ≥ 24 protocol at the largest n.

- **firstM: 70/70 variant rows match exactly** (CNOT; Toffoli, rotations and ancillas also equal). All 17
  benchmark values equal `Li-Luo (original)` in `atlas_results_40_settings.csv`.
- **topM: Hubbard rows match. Random rows: 2/24 match.** The differences are −58…+164 CNOT (|Δ| ≤ 2.7 %):

| setting | M | min-CNOT port topM / report | worst variant Δ |
|---|---|---|---|
| rand20 | 16 | 1196 / 1174 | Alg.2 r=4 −58 (−2.7 %) |
| rand20 | 64 | 4664 / 4634 | Alg.1 ancilla-free +112 (+1.2 %) |
| rand20 | 256 | 12077 / 12065 | Alg.1 ancilla-free +162 (+0.5 %) |
| rand20 | 1024 | 40795 / 40817 | Alg.2 r=4 −22 (−0.05 %) |
| rand32 | 16 | 1678 / 1634 | Alg.1 +44 (+2.7 %) |
| rand32 | 64 | 6724 / 6560 | Alg.1 +164 (+2.5 %) |

  Cause: a different input, not a code difference. For M < 1024, topM selects other basis states. At
  M = 1024 it is the same set in another order. Alg. 1 with the winning `sorted` pairing is
  order-independent there, so the 2 Alg. 1 rows match. Alg. 2 is not order-independent (its greedy order
  starts at P[0]), so those rows differ.
- **Truncation used by the report: `firstM` (`K[:M]`)**, exactly as in `lilu_sqsp.run` and
  `lilu_ngrande.run`.
- All circuits were simulated: fidelity ≥ 1 − 1e-14, clean on every row.

## Run time per setting

Wall time of one `run(P, A, n, simulate=True)` call. The 4-core laptop was shared with other jobs (load
average about 12) and with another validation process, so expect these values to be up to ~2× pessimistic.

| n | M=16 | M=64 | M=256 | M=1024 |
|---|---|---|---|---|
| 16 | 0.4 s | 4.0 s | 30 s | 241 s |
| 20 | 0.5–0.8 s | 5.0–5.5 s | 72–77 s | 339–468 s |
| 32 (n ≥ 24 protocol) | 0.3–0.7 s | 2.8–4.8 s | — | — |
| 60 (n ≥ 24 protocol) | — | — | 91 s | not run |

Alg. 1 dominates: 2 pairings × 9 values of m × 8 tries, twice for n ≤ 20 (uniform + ancilla-free). Time
grows about 8× per 4× in M. This is the slowest of the three ports. Budget about 6–8 min per n = 20,
M = 1024 setting. At n = 60, M = 1024 (not run), extrapolating 5–8× from the 91 s at M = 256 gives
about 8–12 min.

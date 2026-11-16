# Port notes: Luo–Li–Li space–time SQSP (`lll`)

Method: Luo, Li & Li, *Space-time tradeoff for sparse quantum state preparation*, arXiv:2506.16964
(Thm 1/9: dense preparation on ceil(log d) qubits, then Phase 1 = Lemma 6 / Alg. 1 with Lemmas 7 and 8
per batch, then Phase 2 = Lemma 5 per r-bit block). Re-implementation of the report package.

Files: `run_lll.py` (runner, `METHOD = "Luo-Li-Li"`), `validate_lll.py`, `validation_lll.csv`.

## What was patched

| File | Patch | Why |
|---|---|---|
| `lll_sqsp.py` | `REF` (Windows path of `v4685e9b3_sparse_sp_benchmark.py`) → `_bootstrap.REF_PATH`, marked `# [port 2026-11-13]` | INTERFACE; the module is loaded via `import ref` (shim → `code/atlaslib/sparse_sp_benchmark.py`), so `REF` was only a fallback |
| `run_lll.py` (report driver) | renamed, unchanged, to `run_lll_report.py` | the INTERFACE needs the name `run_lll.py` for the runner. Byte-identical to `reference/.../codigo_concorrentes/run_lll.py` after CRLF→LF |

Not patched: the Windows `.npz` path `DATA` in `lll_sqsp.py` and in `run_lll_big.py`. It is used only by the
report's own sweep functions (`dataset`, `task`, `run_lll_big.load`), which read the `.npz` directly. The
runner does not call them. It takes `(P, A, n)` from `settings.load_support`. The legacy functions fail
loudly if someone calls them.

The runner reimplements the sweep of `run_lll.task` / `run_lll_big.task` line by line, without the
file I/O and the multiprocessing split, so that it accepts any `(P, A, n)`.

**Reference module version.** The report ran `lll_sqsp.py` against `v4685e9b3_sparse_sp_benchmark.py`,
which is not in the package. The port uses the report version (`code/atlaslib/sparse_sp_benchmark.py`). On
every validated setting where the support is the report's, CNOT, Toffoli, rotation and ancilla counts are
equal to the report CSV. So the version change does not alter any count that was checked. The method uses
only `Cost`, `apply_ry_cond`, `apply_xor_cond` and `fidelity` from that module.

## Determinism

There is no randomness and no wall-clock budget in the method or in the report drivers. The candidate
sweep is exhaustive over a fixed grid. Two calls of `run()` on `rand20`, M=64, firstM gave identical dicts
(checked by `validate_lll.py`).

## Variants (same protocol as the report)

Ancilla budget m = 12n and m = 6n. Sweep: r | n with (n/r)·2^r ≤ m; k = 1, 2, 4, … while k ≤ M and
ceil(log2 M) + k + (n/r)·2^r ≤ m. For each (r, k), keep the largest w ∈ {min(k, 2^e)} with wire peak ≤ m.
- n ≤ 20 (`run_lll_report.py`): `m=12n (min-CNOT)`, `m=12n (min-depth)`, `m=6n (min-CNOT)`, `m=6n (min-depth)`.
- n ≥ 24 (`run_lll_big.py`): `m=12n (min-CNOT)`, `m=6n (min-CNOT)`. Depth is computed only for candidates
  that can still win min (cnot, depth), as in `run_lll_big.py`. This gives the same candidate.

Dict fields: `cnot` is the uniform model (Margolus relative-phase AND = 4 CNOT, full Toffoli = 6).
`toffoli` counts the ANDs computed (full Toffolis + Margolus computes). `rot` is the number of Ry in the dense
preparation. `anc` is the real wire peak beyond the n data qubits. It includes the ceil(log d) label register,
the unary, B and copy registers and the AND ancillas, and there is no flag. Extra fields: `tcount`, `depth`
(ASAP over 1/2-qubit gates), `params` (r, k, w, m).
Benchmark value: `min_cnot(rows)` returns the `m=12n (min-CNOT)` row (12n ⊇ 6n budget).

## Validation (`validation_lll.csv`)

Settings: hub16, hub20, rand20 at M = 16, 64, 256, 1024, plus hub32 and rand32 at M = 16, 64, each with
`topM` and `firstM`. Also hub60 at M = 256 (run-time probe). For Hubbard, the two truncations give the identical support, so it is run once.

- **firstM: 58/58 variant rows match exactly** (CNOT; Toffoli, rotations and ancillas also equal on every
  row). All 17 benchmark values (`min-CNOT`) equal the `Luo-Li-Li (original)` column of
  `atlas_results_40_settings.csv`.
- **topM: Hubbard rows match (identical support). Random rows: 0/20 match.** The differences are +52…−8 CNOT
  (|Δ| ≤ 0.4 %):

| setting | M | min-CNOT 12n (port topM / report) | 6n min-CNOT (port / report) |
|---|---|---|---|
| rand20 | 16 | 1438 / 1434 | 1486 / 1484 |
| rand20 | 64 | 4208 / 4200 | 4648 / 4644 |
| rand20 | 256 | 13918 / 13914 | 18056 / 18044 |
| rand20 | 1024 | 53560 / 53508 | 74954 / 74908 |
| rand32 | 16 | 2318 / 2316 | 2344 / 2338 |
| rand32 | 64 | 7030 / 7026 | 7096 / 7104 |

  Cause: the input is different, not the code. For M < 1024, topM picks a different set of basis states.
  At M = 1024 it is the same set in a different order, and LLL depends on the order (strings are batched
  k at a time in input order), so even M = 1024 changes.
- **Truncation used by the report: `firstM` (`K[:M]`)**, as in `lll_sqsp.dataset` and `run_lll_big.load`.
  All circuits were simulated: fidelity ≥ 1 − 1e-15, ancillas clean on every row.

## Run time per setting

Wall time of one `run(P, A, n, simulate=True)` call (all variants, simulation of the selected circuits).
The machine was a 4-core laptop shared with other jobs, with 2 validation processes running at the same time.

| n | M=16 | M=64 | M=256 | M=1024 |
|---|---|---|---|---|
| 16 | 0.5 s | 3.1 s | 15 s | 100 s |
| 20 | 0.7–0.8 s | 4.4–5.1 s | 21–32 s | 153–170 s |
| 32 | 0.8–1.2 s | 6.0–6.9 s | — | — |
| 60 | — | — | 102 s | not run |

Cost grows about 5–7× per 4× in M. For n ≥ 24 the min-depth variants are not computed. A larger n adds
divisors r and longer strings: hub60 at M = 256 took 102 s, against 21 s for hub20. At n = 48–60, M = 1024
(not run), extrapolating from these numbers gives about 10–15 min per setting.

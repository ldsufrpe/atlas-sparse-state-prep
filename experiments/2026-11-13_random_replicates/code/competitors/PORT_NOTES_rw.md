# Port notes: Rupprecht–Wölk (`rw`)

Port of `reference/ATLAS_final_completo/codigo_concorrentes/rw_sparse_sp.py` (method) and
`rw_affine.py` (the report's plug-in search), 2026-11-13.
Files: `rw_sparse_sp.py` (unchanged), `rw_affine.py` (patched), `run_rw.py` (runner, new),
`validate_rw.py`, `validation_rw.csv`.

## Variants

| Key | Port label | Report label |
|---|---|---|
| A (**plug-in**) | `RW26 Alg.1 + UCRy` | same |
| B | `RW26 Alg.3 real (QROM)` | same |
| C | `RW26 Alg.1 generic (QROM)` | `RW26 Alg.1 genérico (QROM)` |

- Each variant is `rw_sparse_sp.best_run`: the best of the 16 column orderings (`identidade`,
  `peso_desc`, `peso_asc`, `balanceada` and `aleat0..11` from `default_rng(0)`), with key
  (CNOT, Toffoli) and the first ordering winning on ties.
- The report ran A, B and C for n ≤ 20 (`rw26_benchmark.csv`) but only A and B for n ≥ 24
  (`rw26_benchmark_n_grande.csv`). `run` runs all three for every n; the C rows for n ≥ 24 have no
  report value.
- The benchmark's competitor value ("Rupprecht-Wolk (original)" in `atlas_results_40_settings.csv`)
  is variant A in all 40 settings. B and C are never the cheapest in CNOT.

### Plug-in API

- `cost(P, n, A=None)` returns the CNOT count of variant A, the minimum over the **16** orderings.
  The count depends neither on the amplitudes (A is ignored) nor on the dense-part angles: the UCRy
  always costs 2^l − 2 CNOT. So `cost(P,n) == build(P,A,n)['cnot']`.
- The report's plug-in search (`rw_affine.cost_A`) evaluated candidates with only the **4** fast
  orderings (`identidade`, `peso_desc`, `peso_asc`, `balanceada`) and recounted the final support with
  16. That 4-ordering value is ≥ the 16-ordering one. It is available as
  `cost(P, n, order_names=run_rw.FAST_ORDERS)`, about 4× faster, but it does not agree with `build`.

## Patches

- `rw_sparse_sp.py`: none. It imports `sparse_sp_benchmark` from `sys.path`, which `_bootstrap`
  points at the report version in `code/atlaslib/`.
- `rw_affine.py` (`# [port 2026-11-13]`):
  - The wall-clock budget of `greedy` (120 s, or 300 s for M = 1024) became `max_evals=200` exact
    evaluations, counting the initial one. The report's 40 searches used at most 40 evaluations and
    none hit the time limit (`rw26_afim.csv`).
  - `tasks()` now uses `settings.load_support`, defaulting to `firstM`, instead of the Windows `.npz`
    paths. The report driver took `K[:M]`.
- `run_rw.py` memoises `rw.isometry` during one `run`/`build` call. The function is pure in
  (P, n, order, alg). With the memo, variants A and C, which are both Alg. 1, share the 16 isometries.
  The dicts and states are identical to unmemoised `best_run` (checked on hub16 M=64, rand20 M=64 topM
  and hub20 M=256), and the calls take 30–50 % less time.

## Determinism, and the report's "26 of 40" statement

There is no wall-clock budget. Every random choice is seeded:
- the orderings use `default_rng(0)`;
- the MX signs of B/C use `default_rng(12345)`. They only decide Z gates, which do not change any count.

`run` called twice gives identical dicts (hub16, M=64). Two processes with `PYTHONHASHSEED=0` and `4242` give identical outputs (rand20 M=64, hub32 M=64).

The isometry breaks ties by the first index (`np.argmin`, the first candidate column), so **the count
depends on the order of the support list P**, not only on the set. This is the only "tie dependence" in
the code, and the port removes it from the experiment by always passing P in the order that
`load_support` fixes.

The report says a re-run "reproduced the published-form CNOT count in 26 of 40 settings and differed
by at most 2 % in the other 14, through tie-dependent orderings". That re-run is
`resultados_fronteira_dn_gf2/rw_40_metrics.csv`, and **it used topM**:
- The port with topM reproduces `rw_40_metrics.csv` exactly on every validated setting (table below).
- The port with firstM reproduces `rw26_benchmark*.csv` exactly.
- The 26 matches are the 24 Hubbard settings, where topM and firstM coincide, plus rand32 M=16 (339)
  and rand48 M=256 (6683), where the two random supports happen to cost the same.
- For random M=1024 the two truncations select the same set in a different order. The differences
  there (rand20: 15999 vs 15944) come from the order dependence above.

So the 14 differences come from the truncation rule and the support order. The code has no
non-determinism to remove.

## Validation (`validation_rw.csv`)

The settings are hub16, hub20 and rand20 at M = 16, 64, 256 and 1024, plus hub32 and rand32 at
M = 16 and 64, each with both truncations.

| Comparison | firstM | topM |
|---|---|---|
| `rw26_benchmark.csv` (n ≤ 20; A, B, C), CNOT | **36/36** | 24/36 |
| `rw26_benchmark_n_grande.csv` (hub32, rand32; A, B), CNOT | **8/8** | 5/8 |
| Same rows, Toffoli, rot and anc | 44/44 | — |
| `rw_40_metrics.csv` (the report's re-run, variant A), CNOT | 11/16 | **16/16** (Toffoli, rot and anc too) |
| Plug-in search `rw_affine.instance` vs `rw26_afim.csv`, M ≤ 64 | **10/10** | 6/10 |

C for n = 32 has no report value. These are 4 rows per truncation, marked
"none (variant not run)".

- **The published-form RW column used firstM (`K[:M]`).** Every topM mismatch with the benchmark CSVs
  is a random setting:
  - rand20 at M = 16, 64, 256 and 1024 (all variants);
  - rand32 at M = 16 (B only) and M = 64 (A and B).

  The gaps run from −1.9 % to +0.34 %; for variant A: 258 vs 263, 996 vs 997, 3958 vs 3975,
  15999 vs 15944 and 1310 vs 1317.
- At random M = 1024 the set is the same and the order differs. The mismatch there shows the order
  dependence.
- Every simulated fidelity is ≥ 1 − 1e-15, and every ancilla returns to 0.
- `cost(P,n) == run(...)[A]['cnot']` holds on every validated support. For M ≤ 256 it also equals
  `build(P,A,n)['cnot']`, with build fidelity 1.
- The reference module is not an issue for RW: the report script already imported the local
  `sparse_sp_benchmark`.

## Run time (shared machine, load about 12; unmemoised timings from the validation run)

`run` covers A + B + C, simulated, 16 orderings each. The isometry (Python loops over object
arrays) dominates; one isometry takes about 0.75 s at M = 256, n = 20.

| M | n = 16 | n = 20 | n = 32 |
|---|---|---|---|
| 16 | 0.7 s | 0.9–1.2 s | 1.4 s |
| 64 | 4.5 s | 4.8–5.5 s | 5.9–6.3 s |
| 256 | 16 s | 37–43 s | — |
| 1024 | 259 s | 346–401 s | — |

- The slowest validated setting is **rand20 M=1024 firstM: 401 s** unmemoised. With the memo,
  `run` took 335 s for the same setting in a later run.
- `cost` at rand20 M=1024 takes 106 s with 16 orderings. With the 4 fast orderings it takes 23 s and
  gives 16011, against 15944 with 16.
- RW is therefore by far the most expensive plug-in. An affine search that calls the 16-ordering
  `cost` at M = 1024 costs about 100 s per evaluation on this machine. The report's search used the
  4 orderings for this reason.

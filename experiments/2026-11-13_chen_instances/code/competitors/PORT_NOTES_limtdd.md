# Port notes: LimTDD (`limtdd`)

Port of `reference/ATLAS_final_completo/codigo_concorrentes/limtdd_sp.py` (2026-11-13).
Files: `limtdd_sp.py` (report script, patched), `run_limtdd.py` (runner, new),
`validate_limtdd.py`, `validation_limtdd.csv`.

## Variants

| Port label | Report label | `compile_variant` key |
|---|---|---|
| `LimTDD no ancilla` | `LimTDD sem ancila` | `sem_ancila` |
| `LimTDD 1 ancilla` | `LimTDD 1 ancila` | `uma_ancila` |
| `LimTDD multi-ancilla` (**plug-in**) | `LimTDD multi-ancila` | `multi_ancila` |

These are the three variants that `limtdd_benchmark.csv` lists. The report package has no driver.
For each variant, `run_limtdd.py` keeps the cheapest of the 4 qubit orders of `orders_for`, with the
first order winning on ties, as `limtdd_sp.run` does. The decision diagram is built once per order and
compiled for all three variants. `DD`, `gen_abstract` and `compile_variant` are pure functions, so the
result equals calling `limtdd_sp.run` once per variant.

**API deviation:** the count depends on the amplitudes, because the diagram shares nodes with equal
canonical sub-vectors. So the signature is `cost(P, n, A)` (A in the order of P); it raises if A is
missing. `build(P, A, n)` returns the simulated state over all qubits, ancillas included.
`clean` is checked on that state. The report's plug-in search did the same: `lim_cost(S, amps, n)`.

## Patches (`# [port 2026-11-13]` in `limtdd_sp.py`)

1. The Windows path to `v4051b8ac_sparse_sp_benchmark.py` was replaced by
   `code/atlaslib/sparse_sp_benchmark.py` (= `_bootstrap.REF_PATH`). That file version is not in the
   package. On the validated settings the change has no effect: every firstM row matches the report in
   CNOT, Toffoli, rot and anc, 48/48 of each.
2. `greedy_affine`: the wall-clock budget `cap=120.0` s became `max_evals=200` exact evaluations. The
   report's 40 searches used at most 65 evaluations and never hit the time limit
   (`limtdd_afim_benchmark.csv`). The candidate sort was already `kind='stable'`.

## Determinism

There is no randomness. The only wall-clock budget was in `greedy_affine`, and it has been replaced.
Two points depend on the input order of P:
- `canon` scans its candidates in dict-insertion order and keeps the first one among equal canonical
  tuples.
- Its float sums run in that same order, and that order can move a value across the 10-decimal
  rounding used for node hashing.

So the count could depend on the order of P on exact ties. This did not happen in any check:
- On hub16 M=256 and rand20 M=256, a randomly permuted support gives the same cost.
- Random M=1024 is the same set as the report but in a different order (topM). It reproduces all 3
  report variants.

`run` called twice gives identical dicts. Two processes with `PYTHONHASHSEED=0` and `4242` give
identical outputs. The runner passes P in the order fixed by `load_support`, so nothing is left to
chance.

## Validation (`validation_limtdd.csv`)

The settings are hub16, hub20 and rand20 at M = 16, 64, 256 and 1024, plus hub32 and rand32 at
M = 16 and 64, each with both truncations.

| Comparison | firstM | topM |
|---|---|---|
| `limtdd_benchmark.csv`, 3 variants (CNOT) | **48/48** | 33/48 |
| Same rows, Toffoli, rot and anc | 48/48 | — |
| Affine search (`greedy_affine`) vs `limtdd_afim_benchmark.csv`, M ≤ 64 | **10/10** | 6/10 |

- **The report used firstM (`K[:M]`) for random supports.** All 15 topM mismatches are random M < 1024,
  where the supports differ. The gaps run from −11.2 % to +4.9 %; for the plug-in variant they run from
  −4.9 % to +2.1 % (rand20 M=16: 309 vs 325; rand20 M=256: 5408 vs 5296).
- Under firstM, the affine search reproduces every report total, including the 11-CNOT transforms of
  rand20 M=16 and M=64.
- Every simulated fidelity is ≥ 1 − 1.2e-15, and every ancilla returns to 0.
  `cost == build['cnot'] == run[plug-in]['cnot']` holds for every validated support.

## Run time (shared machine, load about 12)

`run` with all three variants plus simulation:
- ≤ 0.6 s for M ≤ 64;
- 0.9–2.1 s for M = 256;
- 9–12 s for M = 1024. The slowest is rand20 M=1024 at 12.1 s.

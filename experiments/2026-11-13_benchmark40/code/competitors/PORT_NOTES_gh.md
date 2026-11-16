# Port notes: Gleinig–Hoefler (`gh`)

Port of `reference/ATLAS_final_completo/codigo_concorrentes/gleinig_hoefler.py` (2026-11-13).
Files: `gleinig_hoefler.py` (report script, patched), `run_gh.py` (runner, new),
`validate_gh.py`, `validation_gh.csv`.

## Variants

| Port label | Report label | `gh(..., opt)` |
|---|---|---|
| `GH (paper)` | `GH (artigo)` | `opt=False`: dif = last distinguishing bit (Alg. 2) |
| `GH (optimized dif)` (**plug-in**) | `GH (dif otimizado)` | `opt=True`: dif minimising the step's CNOT cost |

The report package has no driver for this method. `run_gh.py` calls `gh()` once per variant, which is
what `gleinig_hoefler_resultados.csv` shows (15 merges for M=16, ..., 1023 for M=1024, all simulated).
`cost(P, n, A=None)` returns the CNOT count of `GH (optimized dif)`. The count depends only on the
set of basis states, not on their order and not on the amplitudes. A is accepted and ignored, so the
API matches `run_limtdd.cost`. `build` returns the simulated state over the n data qubits.
`clean` is `None`: the simulation has no ancilla qubits. The k-controlled gates are costed with
k−1 clean ancillas by the uniform model (`anc` = max(k−1)).

## Patches (`# [port 2026-11-13]` in `gleinig_hoefler.py`)

1. `sys.path.insert(0,'.')` became the script's own folder. The old line made the `from ref import`
   depend on the working directory. `ref.py` is the shim to `code/atlaslib/sparse_sp_benchmark.py`,
   the report version. The report script already imported `ref`, so no reference-module version change
   is involved here.
2. `affine_greedy`: the wall-clock budget `cap=120.0` s became `max_evals=200` exact cost
   evaluations. The report's 40 searches used at most 49 evaluations and never hit the time limit
   (`gh_afim_resultados.csv`), so the cap does not bind on them.
3. `affine_greedy`: `np.argsort(D, axis=None)` used numpy's default unstable sort, so the order of
   candidates with equal Δ was implementation-defined. The sort kind is now an explicit argument,
   `sort_kind`:
   - `'stable'` (default) is the documented rule: equal Δ are taken in row-major (c, t) order.
   - `'heapsort'` is a fixed, non-SIMD algorithm. It gave the report's candidate order on every
     setting checked (see below), so it is kept for reproducing the report.

`gh()` itself is unchanged.

## Determinism and the report's "8 of 40" statement

`gh()` has no randomness and no time budget. Its tie-breaks are fixed rules:
- `_split` takes the lowest qubit index among the bits with the smallest minority count, and on equal
  counts (c1 == c0) it narrows to the value-1 side.
- `choose(opt=True)` keeps the first candidate in narrowing order among equal step costs.

I documented these rules and did not change them. The following checks all pass:
- `run` called twice gives identical dicts.
- Two processes with `PYTHONHASHSEED=0` and `4242` give identical outputs for hub20/rand20 M=256 and
  rand32 M=64.
- Shuffling the support order leaves the cost unchanged (hub16, M=64).

The report says a re-run "changed 8 of 40 counts by 0.1–7.5 %" through data-dependent tie-breaking
(main.tex, Limitations (vii) and the app:impl table). That is **not** non-determinism.
`validate_gh.py::check_8_of_40` reads the report's own tables:
- The competitor column of `atlas_results_40_settings.csv` equals min(paper, optimized dif) in 40/40
  settings.
- The column "untransformed, plug-in run" equals `GH (optimized dif)` in 40/40.
- The two columns differ in exactly the 8 settings where `GH (paper)` is cheaper: hub16/20/24 M=16,
  hub24 M=64, hub32 M=64, rand20 M=256, rand48 M=16 and rand60 M=16. The gaps are +0.1 to +7.5 %
  (375 vs 403 = +7.5 %).

So the report compared two different variants. The appendix sentence should be corrected.

## Validation (`validation_gh.csv`)

The settings are hub16, hub20 and rand20 at M = 16, 64, 256 and 1024, plus hub32 and rand32 at
M = 16 and 64, each with both truncations.

| Comparison | firstM | topM |
|---|---|---|
| `gleinig_hoefler_resultados.csv`, both variants (CNOT) | **32/32** | 22/32 |
| Same rows, Toffoli, rot and anc | 32/32 | — |
| `atlas_results_40_settings.csv`, plug-in run column | **16/16** | 11/16 |
| Affine search vs `gh_afim_resultados.csv`, `sort_kind='heapsort'` | **10/10** (and the evaluation counts are identical) | 6/10 |
| Affine search, `sort_kind='stable'` | 8/10 | 6/10 |

- **The report used firstM (`K[:M]`) for random supports.** All 10 topM mismatches are random M < 1024,
  where the two truncations select different states. The gaps run from −4.0 % to +8.8 % (for example
  rand20 M=16 paper 185 vs 170; rand32 M=64 paper 1397 vs 1439). The Hubbard settings and random M=1024
  match under both rules: the supports are identical, and GH depends only on the set.
- Affine search with `'stable'`: two settings come out cheaper than the report, rand32 M=16 (234 vs 235)
  and rand32 M=64 (1378 vs 1385). The candidate order on ties differs. With `'heapsort'`, all 10 firstM
  totals, transform lengths and evaluation counts equal the report's.
- Every simulated fidelity is 1 to within 1e-15. `cost(P,n) == build(P,A,n)['cnot'] == run(...)[plug-in]['cnot']`
  holds for every validated support.

## Run time (validation machine shared with other jobs, load about 12)

`run` with both variants plus simulation:
- 0.02–0.2 s for M ≤ 64;
- about 1 s for M = 256;
- 6.9–7.9 s for M = 1024. The slowest is rand20 M=1024 at 7.9 s.

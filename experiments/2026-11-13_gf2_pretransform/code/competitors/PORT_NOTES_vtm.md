# Port notes: Vilmart–Ty–Mang (`vtm`)

Runner `run_vtm.py`; validation `validate_vtm.py` → `validation_vtm.csv`.
Source: `vtm_sparse_sp.py` (method) and `vtm_affine.py` (report plug-in search), copied from
`reference/ATLAS_final_completo/codigo_concorrentes/` (CRLF→LF).

## Patches (`# [port 2026-11-13]` in the source)

| File | Patch |
|---|---|
| `vtm_sparse_sp.py` | `REF` (Windows path to `v4685e9b3_sparse_sp_benchmark.py`) → `_bootstrap.REF_PATH` (report version). `DATA` (Windows `.npz` path) → `None`; the original driver `run()` is superseded by `run_vtm.py` + `settings.load_support`. |
| `vtm_affine.py` | `NPZ_A`, `NPZ_B` → `None` (its `load()` is superseded). Wall-clock cap of `greedy()` (`time.time()-t0 > cap`, 120 s / 300 s) → evaluation cap `evals >= cap`, and `instance()` passes `cap=None`. `vtm_affine.py` is not used by `run_vtm.py`. |

`REF` is used only for the sparse simulator (`apply_xor_cond`, `apply_ry_cond`, `fidelity`);
VTM computes its counts itself (`metrics`), so the module version cannot change a count. All
validated counts match (below).

## Variants and API

- `run(P, A, n)` returns two rows from one circuit: `best_circuit` picks among 2 PLUQ pivot rules
  × 9 column orders (`amp` = order of P, `sorted`, `weight`, `rand0..5` from
  `default_rng(0)`) the circuit with minimal (unitary CNOT, depth).
  - "Vilmart-Ty-Mang (unitary)": CCX = 6 CNOT, 1 Toffoli. **This is the column
    "Vilmart-Ty-Mang (original)" of `atlas_results_40_settings.csv` (40/40 settings)**, as the
    report text says ("unitary variant").
  - "Vilmart-Ty-Mang (adaptive Toffoli)": the same circuit, each CCX replaced by H + mid-circuit
    measurement + classically controlled CZ, counted 1 CNOT (worst case) and 0 Toffoli.
- `anc` = m − n with m = max(M, n) (no flag). `clean` = weight on the ancilla qubits < 1e-10.
- Plug-in: `PLUGIN_VARIANT = "Vilmart-Ty-Mang (unitary)"`; `cost(P, n)` = min unitary CNOT over
  the same 18 choices (dummy amplitudes: the count does not depend on them); `build(P, A, n)` =
  `best_circuit(P, A)` unitary circuit with `state` over n + (m − n) qubits. `cost == build['cnot']`
  always (the depth tie-break only chooses among circuits with the same CNOT count).

## Unitary vs adaptive: competitor form vs plug-in form

- Competitor column of the table: **unitary** (40/40 rows equal the unitary row of
  `vilmart_ty_mang_*.csv`; only 4/40 equal the adaptive row: random M=16 with n>=20, where the
  circuit has no CCX and the two variants coincide).
- `vtm_afim_benchmark.csv` is a plug-in run with the **adaptive** variant ("Toffoli
  adaptativo", min-CNOT). The table column "VTM + affine, incl. transform CNOTs" does **not** use
  it: it equals `vtm_unitario_afim_benchmark.csv` (**unitary** plug-in run) in 40/40 settings
  and the adaptive file in only 4/40 (the same CCX-free settings).
  So the final table is consistent (unitary on both sides); the adaptive plug-in file is a
  superseded run. Had it been used, the "plug-in" would have been compared against a different
  (measurement-based, cheaper) circuit form than the competitor column.
- The port's plug-in is the unitary variant, consistent with the table.

## Truncation

**The report used `firstM` (`K[:M]`)**, as its driver `run()` does. On random supports
`firstM` reproduces every validated count; `topM` does not (rand20 M=16: 165 vs 171; M=64: 980
vs 976; M=256: 5942 vs 5959; rand32 M=16: 269 vs 247; M=64: 1245 vs 1240). rand20 M=1024 matches
with both (same support set, different order; the minimum over the 18 choices coincides).
Hubbard: identical supports, both match.

## Validation

`validation_vtm.csv`. Settings: hub16, hub20, rand20 × M=16, 64, 256, 1024 and hub32, rand32 ×
M=16, 64.
- Published form, `firstM`: **32/32 CNOT matches** (16 settings × 2 variants); Toffoli and
  ancilla counts also equal the report in every row. `topM`: 22/32 (all Hubbard rows and rand20
  M=1024; the 10 random mismatches above are a different support, not a port error).
  Fidelity ≥ 1−8e-16 and ancillas clean (junk < 1e-10) in every simulated run, including the
  adaptive variant with measurement outcomes 0, 1 and random.
- Plug-in, report truncation: `cost(P)` on the untransformed support equals `cnot_sem_transf`
  of `vtm_unitario_afim_benchmark.csv` in **16/16** settings, and `cost(T(P)) + |T|` with the
  report's transform T (from the notes) equals `cnot_com_transf` in **11/11** settings with a
  non-empty T (e.g. hub16 M=1024: 21737 → 18001 with |T|=5; rand20 M=1024: 79452 → 75945).
- `cost == build['cnot']` (rand20 M=64: 976) and `run()` twice identical: both true.
- No mismatch to explain.

## Determinism

- No wall-clock budget in `run`/`cost`/`build`. The random column orders use
  `default_rng(0)` inside `best_circuit` (kept, seed=0).
- Adaptive-variant simulation: measurement outcomes 0, 1 and one random outcome from
  `default_rng(123)` created per `run()` call (the report shared one `rng(123)` across the whole
  run, so its random outcome depended on the setting order). Outcomes never change a count; the
  reported fidelity is the minimum over the three outcomes.
- The count depends on the order of P (order `amp` is the identity; the `rand*` permutations
  index P). `settings.load_support` fixes the order.

## Run time

This laptop, heavily loaded by other jobs (load average 12–16 on 4 cores), one process:
`run()` (both variants, with the four simulations) ≤ 3 s for M ≤ 64, 6–10 s at M=256,
245–300 s for Hubbard M=1024 and 470 s / 674 s for rand20 M=1024 topM / firstM (slowest validated
setting). One plug-in `cost()` (18 circuit syntheses, no simulation): < 1 s for M ≤ 64, 6–9 s at
M=256, 117–225 s at M=1024 (n=16, 20). The report's own plug-in search avoided the 18× factor by
fixing the free choice during the greedy search and re-optimising it only at the end.

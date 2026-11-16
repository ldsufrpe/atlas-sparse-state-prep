# Summary

On the instances published by Chen et al., ATLAS was predicted to need at most the Toffoli count of their binary-encoding method in at least 29 of 30 cases, a CNOT count below their Clifford count in all of them, and no ancilla on the molecular wavefunctions. We regenerated the instances with the authors' generator (eight molecular wavefunctions, F2 truncated to 2 through 14 determinants, and half-filled random supports on 4 to 60 qubits) and kept, per instance, the candidate with the fewest CNOTs among circuits verified by exact simulation. All three predictions hold on the 30 instances with published counts. The Toffoli count never exceeds the binary-encoding one and is strictly lower in 20 instances, the CNOT count is 0.18 to 0.70 of the published Clifford count, and the molecular wavefunctions need no ancilla. Because that Clifford count includes single-qubit Cliffords, the reduction these ratios imply is an upper bound on the CNOT saving, not a demonstrated one. ATLAS also uses more rotations than the binary-encoding method in 21 of 30 instances, by a factor of up to 2.6 against half the published count, which tallies two rotations per real R_y. Restricting ATLAS to the ancilla budget of that method raises its CNOT count by a mean factor of 1.10 (at most 1.57).

# Details

**Experiment ID:** 2026-11-13_chen_instances
**Date:** 2026-11-13 (start) → 2026-11-14 (end)
**Status:** complete (660 of 660 jobs succeeded)
**Mode:** hybrid, software (counts against the numbers published by Chen et al.) and symbolic (exact simulation of every ATLAS circuit)

## Numerical results

Instances regenerated from Chen et al.'s repository (generator copied verbatim, MIT licence): 8 SparseCI-24 molecular wavefunctions, F2 CASCI truncated to d = 2–14 (n = 16), random half-filled Jordan–Wigner supports with d = n ∈ {4, 8, 12, 16, 20, 30, 40, 50, 60} for seed 42 (published) and seeds 1000–1003 (spread). ATLAS = the pool of `2026-11-13_benchmark40` (own loaders and 8 plug-ins), CNOT criterion. Published counts are sparse + dense totals from `data/published/*.json`.

| Source | Instances with published counts | ATLAS Toffoli ≤ Chen BE | ATLAS CNOT / Chen BE Clifford count | ATLAS ancillas |
|---|---|---|---|---|
| Molecular | 8 | 8 | 0.20–0.39 | 0 |
| F2, d = 2–14 | 13 | 13 | 0.18–0.56 | 0–1 |
| Random, seed 42 | 9 | 9 | 0.32–0.70 | 0–10 |
| All | 30 | 30 | 0.18–0.70 | 0–10 |

- Toffoli: ATLAS equal to the binary-encoding (BE) method in 10 instances and below it in 20.
- Rotations: Chen et al.'s QDK estimator counts two rotations per real R_y, so their counts are compared halved. ATLAS uses more rotations than the halved BE count in 21 of 30 instances (ratio 1.0–2.6); the CNOT criterion does not target rotations.
- The Clifford count of Chen et al. includes single-qubit Cliffords and is the only two-qubit-related count they publish; ATLAS CNOT below it does not by itself mean fewer CNOTs, so the ratio column is an upper bound on the CNOT advantage.
- Ancilla budget equal to the BE ancilla count (ATLAS `anc_total`, idle data qubits not credited): a candidate within the budget exists in all 30 instances; its CNOT count equals the unconstrained ATLAS count in 19, and the mean CNOT increase is 0.10 (maximum 0.57, random n = 8).
- Ozone (n = 10, d = 6) reproduces the report: 18 CNOTs, 9 rotations, 0 Toffolis, 0 ancillas (selected candidate QW with the affine transform).
- Seed spread on random d = n (five seeds per n): ATLAS CNOT mean ± sd is 112.6 ± 6.6 at n = 16, 383.4 ± 14.7 at n = 30 and 1445.8 ± 43.0 at n = 60; the half-range over the mean is at most 0.11 (n = 8; 0.10 at n = 20).
- Selected backend on random d = n: MGR (untransformed) at n = 4; GH or QW with the transform at n = 8–20; VTM with the transform at n ≥ 20; TQ-L and CVO-P with the transform appear at n = 50, 60.
- Against the Qualtran compilations published by Chen et al.: our Rupprecht–Wölk port differs from their RW Toffoli count by −1 to +3; our permutation-GR reconstruction uses 0–0.11 of the Toffolis of their Qualtran PGR, so the reconstruction favours PGR.
- Exactness: minimum fidelity over every ATLAS candidate 1 − 8e−16.

## Hypothesis check

Supported. ATLAS has at most the Toffoli count of Chen et al.'s binary-encoding method in 30 of 30 published instances (the report claimed 29 of 30), its CNOT count is below their Clifford count in every instance, and it uses no ancilla on the molecular instances. Two qualifications: ATLAS uses more rotations than the halved BE count in 21 instances, and under the BE ancilla budget its CNOT count rises by a mean factor of 1.10.

## Figures

No manuscript figure is produced here; the comparison is a table in the paper. `results/viz_schema.json` describes three dashboard views (CNOT over Clifford ratio against n, Toffoli count on F2, CNOT count across seeds).

## Pointers

- Aggregate data: `results/aggregate.csv` (66 rows, one per instance; published columns `chen_be_*`, `chen_gf2x_*`, `rwq_*`, `pgrq_*` where Chen et al. report them), `results/aggregate.json`, `results/candidates_long.csv`, `results/viz_schema.json`.
- Instances: `data/instances.json` (built by `code/build_instances.py`); published counts `data/published/`.
- Full log: `experiment_log.json` (660 runs).
- Code: frozen copy of benchmark40's `code/` plus `chen_job.py`, `build_instances.py`, `third_party/generate_random_matrix.py`; per-run sha256 of every code file.

## Notes

- Ancilla conventions differ: Chen et al.'s zero-ancilla counts use idle data qubits as workspace; `anc_total` does not credit idle qubits, which disfavours ATLAS in the budget comparison. Stated, not corrected.
- Tree-loader ancillas reported as `anc − 1` (TQ-L never uses a_1; see `2026-11-13_benchmark40/README.md`).
- `code/run_job.py` carries one patch (`_cap_key`) so that the QW proxy oracle and the plug-in caps of benchmark40 apply to supports with 16 < d ≤ 64.
- The bit order of the regenerated instances follows Chen et al.'s generator; every own backend is invariant under qubit relabelling up to tie-breaks.

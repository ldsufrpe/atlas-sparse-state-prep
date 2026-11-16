# Summary

The CNOT ranking of ATLAS against the best published method should survive cheaper AND pairs of c = 6, 5 or 4 CNOTs instead of 8, and the measurement-based tree-loader circuits behind the cheaper constants should prepare the target state exactly. We re-optimised ATLAS on 40 settings at each cost and re-costed the published loaders, alone and behind its transform, with 8 − c fewer CNOTs per Toffoli, a rule that overstates their savings. Against unitary competitors ATLAS loses no setting at any cost (34 wins, 6 ties), and the geometric-mean ratio of best published to ATLAS CNOT count moves from 1.159 at c = 8 to 1.145 at c = 4. Each selected tree-loader circuit, simulated with every paired AND uncomputed by X-basis measurement and a classically controlled CZ, reaches fidelity within 7 × 10⁻¹⁵ of one for every tested outcome sequence, against 0.49 in a control without the correction. Once the adaptive Toffoli of Vilmart, Ty and Mang, which also measures mid-circuit, is admitted, ATLAS loses 9 of 40 settings at c = 5 and 2 at c = 4, with ratios down to 0.845 and 0.932, all but one on Hubbard settings with M ≤ 256. The hypothesis is therefore partly supported, since at the cheaper constants the ranking depends on whether competitors may also measure, and each comparison has to state its class, unitary or measurement-based.

# Details

**Experiment ID:** 2026-11-13_cost_sensitivity
**Date:** 2026-11-13 (start) → 2026-11-14 (end)
**Status:** complete (160 of 160 jobs succeeded)
**Mode:** hybrid, software (own pool re-run at four AND costs, competitors re-costed) and symbolic (exact simulation of the measurement-based tree-loader circuits)

## Numerical results

AND pair cost c = compute + uncompute CNOTs: 8 = (4, 4) unitary, the model of `2026-11-13_benchmark40`; 6 = (3, 3) unitary; 5 = (3, 2), the report's constant; 4 = (3, 1), Gidney's AND with measurement-based uncomputation. The own pool is re-run at each c (the transform search and the selection see the new costs); published and plug-in candidates are re-costed by subtracting (8 − c) CNOTs per reported Toffoli, which treats every Toffoli as a member of a pair and favours them. Ratio = best published / ATLAS, tie band ±0.01.

Two comparison classes. Unitary: published variants that use mid-circuit measurement (Vilmart–Ty–Mang "adaptive Toffoli", each CCX counted as one CNOT) are excluded. Measurement-based: those variants are admitted. The primary class at c = 8, 6 is unitary and at c = 5, 4 measurement-based.

| c | Class | Hubbard W/T/L | Random W/T/L | All W/T/L | Geometric-mean ratio | Ratio range |
|---|---|---|---|---|---|---|
| 8 | unitary | 24 / 0 / 0 | 10 / 6 / 0 | 34 / 6 / 0 | 1.159 | 1.000–1.723 |
| 6 | unitary | 24 / 0 / 0 | 10 / 6 / 0 | 34 / 6 / 0 | 1.149 | 1.000–1.629 |
| 5 | measurement-based | 13 / 3 / 8 | 9 / 6 / 1 | 22 / 9 / 9 | 1.091 | 0.845–1.595 |
| 4 | measurement-based | 21 / 1 / 2 | 10 / 6 / 0 | 31 / 7 / 2 | 1.121 | 0.932–1.581 |

- Unitary class at every c (secondary at c = 5, 4): no loss; W/T/L 34 / 6 / 0 and geometric-mean ratio 1.159, 1.149, 1.147, 1.145 for c = 8, 6, 5, 4.
- Measurement-based losses are all against the VTM adaptive variant: at c = 5, eight Hubbard settings with M ∈ {64, 256} (ratio 0.845–0.961) and random n = 20, M = 64 (0.981); at c = 4, Hubbard n = 48 and n = 60 at M = 256 (0.932 and 0.951).
- ATLAS CNOT reduction relative to c = 8: up to a factor 1.167 at c = 6, 1.291 at c = 5, 1.436 at c = 4. The selected own candidate shifts from TQ-L towards TQ (no literal selectors) as c drops (TQ+w selected in 1, 5, 8 settings at c = 6, 5, 4).
- c = 8 reproduces every ATLAS count of benchmark40 (40 of 40).
- Measurement-based uncomputation: the selected tree-loader candidates were re-simulated with every paired AND uncomputed by an X-basis measurement and a classically controlled CZ, for all-zero, all-one and three seeded random outcome sequences. Minimum fidelity 1 − 7e−15 at every c. Negative control (correction omitted) on Hubbard n = 16, M = 64: fidelity 0.49.
- Compute: 7.2 CPU-hours.

## Hypothesis check

Partly supported. In the unitary comparison the ranking survives every AND cost: no loss at c = 8, 6, 5 or 4, and the geometric-mean advantage moves from 1.159 to 1.145. Every measurement-based tree-loader circuit prepares the target state exactly, so the cheaper constants rest on verified circuits. The refutation clause holds in the measurement-based comparison: once the Vilmart–Ty–Mang adaptive variant, which also uses mid-circuit measurement, is admitted, ATLAS loses 9 of 40 settings at the report's c = 5 and 2 of 40 at c = 4, all Hubbard settings with M ≤ 256 apart from one random setting. The report's sensitivity table compares ATLAS at c = 5 with unitary competitors only; the paper must state the class of each comparison.

## Figures

No manuscript figure; the paper uses the table above. `results/viz_schema.json` describes a dashboard view of the ratio against c per setting.

## Pointers

- Aggregate data: `results/aggregate.csv` (160 rows, one per setting and c, with `*_unitary` and `*_mbu` columns and `comparison_class`), `results/aggregate.json` (W/T/L and geometric means per class and c; sha256 of the benchmark40 records used for re-costing).
- Competitor records: `../2026-11-13_benchmark40/results/candidates_long.csv` (read-only).
- Full log: `experiment_log.json` (160 runs).
- Code: frozen copy of benchmark40's `atlaslib` with the per-AND constant read from `ATLAS_AND`; `code/atlaslib/tql_mbu.py` (measurement-based uncomputation); per-run sha256 of every code file.

## Notes

- The report describes c = 5 as Margolus compute with measurement-based uncomputation and one CNOT of Clifford correction, which adds to 4; both readings are run (c = 5 as the report, c = 4 as Gidney's exact AND).
- The analysis first mixed the classes (VTM adaptive admitted at every c), which made c = 8 disagree with benchmark40; fixed before any number was recorded here.
- A measurement-based VTM plug-in (adaptive variant behind the affine transform) was not run; given the plug-in gains of benchmark40 it could recover some of the losses above. Candidate follow-up experiment.
- The re-costing of competitors is approximate in their favour (not every reported Toffoli is part of a pair).

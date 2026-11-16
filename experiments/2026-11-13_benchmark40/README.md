# Summary

We test the claim that, under the original report's uniform cost model and on a common support of the M largest amplitudes, ATLAS needs no more CNOT gates than the best published method in any of 40 settings, and strictly fewer in most structured ones. The comparison covers 15 published methods on 24 Hubbard and 16 random supports (n = 16–60), with ATLAS choosing among its tree and CVO loaders and eight published loaders, each with and without the affine transform. The report had instead truncated competitor random supports to their first M entries, so 12 of its 16 random comparisons involved different states, one reason its counts differ from ours. ATLAS is strictly cheaper in 34 settings, all 24 Hubbard ones included, and ties within a factor 1.006 in the other 6, random settings at M ≥ 256 where it selects the Rupprecht–Wölk loader itself. The ratio of the best published count to that of ATLAS has geometric mean 1.19 (range 1.02–1.72) on Hubbard supports and 1.11 (1.00–1.64) on random ones. The claim holds, with two qualifications. At small M the advantage comes from published loaders behind the affine transform, not from the tree loader, which alone and untransformed loses 28 of 40 settings. By construction the transform never raises the count of a method's plug-in variant, whereas having no losses against its best published variant is an empirical finding.

# Details

**Experiment ID:** 2026-11-13_benchmark40
**Date:** 2026-11-13 (start) → 2026-11-14 (end)
**Status:** complete (910 of 910 jobs succeeded)
**Mode:** hybrid, software (CNOT counts and run times of 15 published methods, the own loaders and 8 plug-ins) and symbolic (every circuit simulated exactly against its support)

## Numerical results

All counts use the uniform cost model of the report (relative-phase Toffoli 4 CNOTs, k-controlled R_y 8(k−1)+2, k-controlled X 8(k−1)+1) and the top-M support (largest |c_j|, stable, renormalised) for every method. Ratio = best published CNOT / ATLAS CNOT; tie band ±0.01.

| Family | Settings | Win / tie / loss | Geometric-mean ratio | Ratio range |
|---|---|---|---|---|
| Hubbard (n = 16–60) | 24 | 24 / 0 / 0 | 1.190 | 1.019–1.723 |
| Random (n = 20–60) | 16 | 10 / 6 / 0 | 1.114 | 1.000–1.638 |
| All | 40 | 34 / 6 / 0 | 1.159 | 1.000–1.723 |

- The six ties are random settings with n ≥ 32 and M ≥ 256; in all six the best published method is Rupprecht–Wölk and ATLAS selects RW itself (untransformed or behind the affine transform), with ratios 1.000–1.006.
- Restricting the published set to the 12 methods of the report (no Grover–Rudolph reconstructions) changes no outcome (`ratio12`, `outcome12`).
- Ablation over the same 40 settings (win / tie / loss against the best published method):
  - untransformed tree loaders alone: Hubbard 9 / 1 / 14, random 2 / 0 / 14 (geometric means 0.951 and 0.914);
  - own loaders (tree and CVO, with and without the transform): Hubbard 21 / 0 / 3, random 7 / 1 / 8 (1.150 and 1.071);
  - ATLAS (own loaders and the 8 plug-ins): the table above.
  The tree loader is selected in 17 settings (TQL+w 14, TQL+f 3); a published loader behind the affine transform in 19 (VTM 9, QW 6, RW 4); untransformed RW in 2; CVO+XOR in 2. At M = 16 every Hubbard win comes from a transformed published loader (QW in all six).
- Plug-in effect (untransformed / transformed CNOT, geometric mean over the settings where the plug-in ran): RW 1.043 (improved in 36 of 40), GH 1.037 (32 of 40), LimTDD 1.044 (38 of 40), QW 1.066 (28 of 30), VTM 1.144 (39 of 40), SGR 1.713, MGR 1.175, PGR 1.236 (40 of 40 each). The fallback keeps every transformed count at or below its untransformed count.
- Geometric-mean ratio of each published method to ATLAS, Hubbard: GH 1.38, VTM 1.45, QW 1.56, LimTDD 1.63, RW 1.73, Mozafari 3.41, Li–Luo 6.53, MGR 5.76, PGR 6.44, Luo–Li–Li 10.6, CVO-QRAM 14.7, Luo–Li 15.9, BE-QRAM 16.5, LT-QRAM 19.4, SGR 46.3. Random: RW 1.23, GH 1.44, QW 1.54, LimTDD 1.57, VTM 1.83, PGR 3.91, Mozafari 5.01, Li–Luo 5.21, Luo–Li–Li 6.31, Luo–Li 7.34, CVO-QRAM 9.56, MGR 10.6, BE-QRAM 11.7, LT-QRAM 33.0, SGR 121.
- Tree-loader CNOT breakdown (untransformed TQ, cohesive order; `results/breakdown.csv`): Hubbard n = 20, M = 64 total 821 = ANDs 498 + fan-out 169 + rotations 124 + sibling switches 30 (equal to Table 4 of the report); random n = 60, M = 1024 total 32883 with fan-out 22145.
- Ancilla budgets over the ATLAS pool (`anc_total`, qubits beyond the n data qubits, flag qubit counted): mean CNOT penalty relative to the unconstrained optimum is 0.18 (Hubbard, 6 feasible settings) and 0.23 (random, 4 feasible) at a_max = 0, and 0.0017 and 0 at a_max = 40. At a_max = 0, 2 and 4 some settings have no feasible candidate (feasible: 6, 12, 23 of 24 Hubbard; 4, 8, 12 of 16 random). The unconstrained ATLAS uses 1–208 ancillas on Hubbard and 0–16 on random settings.
- Non-Clifford criterion: in 29 of 40 settings the candidate with the fewest non-Clifford gates differs from the CNOT-optimal one; it saves 0.16 of the non-Clifford count on average (up to 0.34) at a mean CNOT cost of 0.35 (up to 1.06). Pareto frontier in (CNOT, non-Clifford, anc_total): 2–9 candidates per setting, mean 4.35.
- Exactness: minimum fidelity over every simulated circuit 1 − 8e−15.
- Against the report's Table 1: ATLAS CNOT equal in 19 settings, lower in 16, higher in 5; the report's 30 / 10 / 0 becomes 34 / 6 / 0 (four report ties are wins here: Hubbard n = 48, M = 256; random n = 20, M = 16; random n = 48 and 60, M = 64).
- Compute: 36.7 CPU-hours (Hubbard 16.0, random 20.7), one thread per job, AMD Ryzen 7 3700U.

## Hypothesis check

Supported. ATLAS is at or below the best published method in 40 of 40 settings with strict wins in all 24 Hubbard settings, the geometric-mean advantage is larger on Hubbard (1.19) than on random supports (1.11), and the transform lowers the cost of every plug-in in some settings without raising it anywhere. The refutation clause on the Grover–Rudolph family does not apply: on Hubbard supports their geometric-mean ratios to ATLAS are 5.8 (MGR), 6.4 (PGR) and 46 (SGR). Two qualifications belong in the paper. First, the advantage over the published methods at small M comes from the transform applied to published loaders, not from the tree loader, which alone loses 28 of 40 settings. Second, "never worse by construction" holds only against the plug-in variant of each method; against a method's best published variant it is an empirical finding of this experiment.

## Figures

The paper's figures are regenerated by the scripts in `paper/figures/` (see the top-level README). The working figures of this experiment are not included.

## Pointers

- Aggregate data: `results/aggregate.csv` (40 rows), `results/aggregate.json`, `results/candidates_long.csv` (every record), `results/breakdown.csv`, `results/job_status.csv`, `results/viz_schema.json`.
- Full log: `experiment_log.json` (910 runs; batches 2–5 were run with shard logs and merged by `code/merge_shards.py`, each merged entry keeps `shard` and `shard_run_id`).
- Code: every run records the sha256 of every file under `code/` (`inputs.code_sha256`), and `results/code_freeze_sha256.txt` holds the frozen state.

## Notes

- Truncation: the report's competitor drivers truncated random supports by the first M stored entries while the own backends used the top M, so 12 of the 16 random settings of its Table 1 compared different instances. Every method here runs on the top-M support; the first-M rule is used only to validate the ports (`code/competitors/validation_*.csv`).
- Flag qubit: CVO-QRAM, CVO-P, CVO+XOR, BE- and LT-QRAM use a flag qubit that the report's ancilla count omits; `anc_total` counts it.
- Tree-loader ancillas: TQ-L never uses the depth-1 AND ancilla a_1 (no run among 60 checked uses it; argument in the paper), so `anc_total = anc − 1` for TQ-L and `anc_reported` keeps the report convention.
- Sibling switch: the switch is exact only when the ANDs are Margolus gates (3 CNOTs); the T-gate relative-phase Toffoli leaves diag(1, 1, −i, i) on the clean ancilla (checked independently by exact simulation). The simulator treats ANDs as ideal, so the counts and fidelities here are unaffected; the exactness statement of the paper must name the Margolus gate.
- Unitary comparison: the Vilmart–Ty–Mang "adaptive Toffoli" variant (mid-circuit measurement, each CCX counted as one CNOT) is excluded here and enters the measurement-based comparison of `2026-11-13_cost_sensitivity`.
- Plug-in search caps (deterministic evaluation counts replace the report's wall-clock caps): `PLUGIN_MAX_EVALS = 400`; VTM 100 evaluations at M = 256 and 25 at M = 1024; QW 100 at M = 64 and 50 at M = 256, with a proxy oracle at M = 64; RW uses its fast ordering set as proxy oracle. Capped searches are flagged (`plug_*_capped`; VTM 3, SGR 2). The QW plug-in was not run at M = 1024 (cost oracle above 25 min per evaluation).
- `code/run_job.py` changed once, before any plug-in job ran (plug-in oracle and caps); the published and own jobs that ran earlier do not call the changed code. The batch-4 driver was killed by an operator error and restarted as batch 4b; no job of batch 4 had been recorded twice.
- Cluster Swaps (Gaidai et al.) is not reconstructed (heuristic decomposition that needs the authors' code); it stays a stated gap.
- Reconstructed Grover–Rudolph baselines (SGR, MGR, PGR) use clean-ancilla decompositions with minimal control sets, which favours them.

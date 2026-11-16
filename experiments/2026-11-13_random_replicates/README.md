# Summary

On random supports, the outcome of ATLAS against the best published method, and the CNOT ratio between them, are set by the regime (n, M), not by the single instance benchmark40 drew for each n. Four new instances per n ∈ {20, 32, 48, 60} join the original, giving five per (n, M) cell, all scored with the same methods and cost model by the ratio of best published to ATLAS CNOT count (tie band ±0.01). The outcome class is unanimous in 15 of the 16 cells, the other (n = 48, M = 256) has four ties and one win, no instance-setting is lost, and the original instance always matches the modal outcome. At M = 16 the wins are wide, with cell means of 1.15 to 1.70, standard deviations at most 0.08 and no instance below 1.065. At M = 64 every instance is a win, but cell means lie between 1.026 and 1.036 and the smallest ratio, 1.011, sits just outside the tie band. Every tie lies at n ≥ 32 and M ≥ 256, where ATLAS selects the Rupprecht–Wölk loader, itself the best published method there, so a tie is per-instance selection reproducing that method. The outcome classes of benchmark40 are therefore regime properties, and the M = 64 wins are narrow.

# Details

**Experiment ID:** 2026-11-13_random_replicates
**Date:** 2026-11-14 (start) → 2026-11-14 (end)
**Status:** complete (1311 of 1312 jobs succeeded; one published-method job failed the exactness check, see Notes)
**Mode:** hybrid, software (same job set as benchmark40 on new random instances) and symbolic (exact simulation of every circuit)

## Numerical results

Four new random instances per n ∈ {20, 32, 48, 60} (seeds 2001–2004; uniform distinct strings, standard-normal amplitudes, top-M truncation, `data/replicates.npz` regenerated bit-identically), M ∈ {16, 64, 256, 1024}, plus the original instance of benchmark40: five instances per (n, M) cell, 80 instance-settings. Same ATLAS pool, published methods and cost model as benchmark40. Ratio = best published / ATLAS; tie band ±0.01.

| n | M | Mean ratio ± sd | Range | Win / tie / loss | Best published (instances) | ATLAS backend (instances) |
|---|---|---|---|---|---|---|
| 20 | 16 | 1.148 ± 0.066 | 1.065–1.241 | 5 / 0 / 0 | VTM 5 | VTM 4; CVO+XOR 1 |
| 20 | 64 | 1.032 ± 0.014 | 1.017–1.053 | 5 / 0 / 0 | VTM 3; RW 2 | TQ-L 4; VTM 1 |
| 20 | 256 | 1.048 ± 0.006 | 1.042–1.055 | 5 / 0 / 0 | RW 5 | TQ-L 4; TQ 1 |
| 20 | 1024 | 1.116 ± 0.003 | 1.113–1.120 | 5 / 0 / 0 | RW 5 | TQ-L 5 |
| 32 | 16 | 1.480 ± 0.034 | 1.438–1.518 | 5 / 0 / 0 | VTM 3; QW 2 | CVO+XOR 5 |
| 32 | 64 | 1.036 ± 0.010 | 1.028–1.054 | 5 / 0 / 0 | VTM 5 | VTM 4; TQ-L 1 |
| 32 | 256 | 1.004 ± 0.002 | 1.000–1.006 | 0 / 5 / 0 | RW 5 | RW 5 |
| 32 | 1024 | 1.002 ± 0.002 | 1.000–1.004 | 0 / 5 / 0 | RW 5 | RW 5 |
| 48 | 16 | 1.629 ± 0.040 | 1.567–1.670 | 5 / 0 / 0 | QW 4; GH 1 | CVO+XOR 3; VTM 2 |
| 48 | 64 | 1.032 ± 0.009 | 1.025–1.044 | 5 / 0 / 0 | VTM 5 | VTM 5 |
| 48 | 256 | 1.005 ± 0.004 | 1.000–1.010 | 1 / 4 / 0 | RW 5 | RW 5 |
| 48 | 1024 | 1.001 ± 0.001 | 1.000–1.003 | 0 / 5 / 0 | RW 5 | RW 5 |
| 60 | 16 | 1.700 ± 0.080 | 1.604–1.824 | 5 / 0 / 0 | QW 5 | CVO+XOR 4; VTM 1 |
| 60 | 64 | 1.026 ± 0.009 | 1.011–1.034 | 5 / 0 / 0 | VTM 5 | VTM 5 |
| 60 | 256 | 1.003 ± 0.002 | 1.000–1.007 | 0 / 5 / 0 | RW 5 | RW 5 |
| 60 | 1024 | 1.002 ± 0.001 | 1.001–1.002 | 0 / 5 / 0 | RW 5 | RW 5 |

- Outcome over the 80 instance-settings: 51 / 29 / 0 (wins / ties / losses); over the 64 new ones: 41 / 23 / 0. No instance-setting is lost.
- Per M (win / tie / loss; geometric-mean ratio; range): M = 16: 20 / 0 / 0, 1.472, 1.065–1.824; M = 64: 20 / 0 / 0, 1.032, 1.011–1.054; M = 256: 6 / 14 / 0, 1.015, 1.000–1.055; M = 1024: 5 / 15 / 0, 1.029, 1.000–1.120.
- Outcome class: identical in all five instances in 15 of 16 cells and in at least four of five in 16 of 16; the original benchmark40 instance agrees with the modal outcome in 16 of 16 cells.
- Ties: every tie is a cell with n ≥ 32 and M ≥ 256, where Rupprecht–Wölk is the best published method in all instances and ATLAS selects RW itself (untransformed or behind the affine transform).
- Wins at M = 64 are close to the tie band: cell means 1.026–1.036, smallest instance ratio 1.011. Wins at M = 16 are wide: cell means 1.15–1.70 with standard deviations 0.03–0.08.
- ATLAS CNOT varies little between instances: relative standard deviation per cell at most 0.062 (n = 20, M = 16) and at most 0.011 for M ≥ 64.
- Ablation over the 80 instance-settings (win / tie / loss against the best published method): untransformed tree loaders alone 11 / 2 / 67; own loaders (tree and CVO, with and without the transform) 33 / 3 / 44. Selected backends: RW (with or without the transform) 30, VTM with the transform 22, TQ-L 14, CVO+XOR 13, TQ 1.
- Exactness: minimum fidelity over every simulated ATLAS circuit 1 − 3e−15.
- Compute: 27.0 CPU-hours for the 1312 new jobs.

## Hypothesis check

Supported. Across five independent instances per (n, M) the outcome class is the same in at least four of five in all 16 cells (unanimous in 15; n = 48, M = 256 has four ties and one win at ratio 1.0104), no instance-setting is lost, and the original benchmark40 instance agrees with the modal outcome in every cell. The random-support outcomes of benchmark40 are properties of the (n, M) regime, not of the single instance drawn. At M = 16 the worst instance stays far from the tie band (smallest ratio 1.065; cell means 1.15–1.70, standard deviations at most 0.080), and at M ≥ 256 every ratio lies in 1.000–1.120. At M = 64 the wins hold in every instance but lie close to the band (smallest ratio 1.011), so the paper should call them narrow wins.

## Figures

No manuscript figure; the paper reports the cell statistics in a table or as error bars on the random block of the benchmark40 figure. `results/viz_schema.json` describes three dashboard views (ratio per instance against n, mean ratio per cell, ratio spread per cell).

## Pointers

- Aggregate data: `results/aggregate.csv` (16 rows, one per (n, M) cell), `results/aggregate.json`, `results/instances_long.csv` (80 instance-settings), `results/settings_aggregate.csv` and `results/settings_summary.json` (the 64 new settings with every benchmark40 column), `results/candidates_long.csv`, `results/job_status.csv`, `results/viz_schema.json`.
- Original-instance rows: `../2026-11-13_benchmark40/results/aggregate.csv` (read-only; sha256 in `aggregate.json`).
- Full log: `experiment_log.json` (1312 runs).
- Code: frozen copy of benchmark40's `code/` (identical hashes except `atlaslib/settings.py`, replaced by `settings_replicates.py`), `results/code_freeze_sha256.txt`; `code/setting_aggregates.py` is a mechanical copy of benchmark40's per-setting analysis (report comparison and breakdown removed); uncommitted working tree on top of git `9df75d4`.

## Notes

- Stopping-criterion rule of the experiment plan applied: the ten published methods whose CNOT count is at least 1.4 times that of ATLAS in every benchmark40 random setting (CVO-QRAM, BE-QRAM, LT-QRAM, Mozafari, Li–Luo, Luo–Li–Li, Luo–Li, SGR, MGR, PGR; smallest ratio 2.84) were run on M ≤ 256 only. At M = 1024 the best published method is taken over RW, GH, LimTDD, QW and VTM. The QW plug-in is not run at M = 1024, as in benchmark40.
- Failed job: `rand32_s2003_M16_pub-luoli`. The T-count-optimised variant of Luo–Li (rotation synthesis with ε = 1e−3, angles in a phase-gradient register) reached fidelity 1 − 1.03e−8, just below the 1 − 1e−8 threshold of the job, so the job recorded no variant. The variant is approximate by design (benchmark40's largest deficit of the same variant is 9.7e−9). A diagnostic re-run outside the log gives the CNOT-optimised variant 1903 CNOTs at fidelity 1; Luo–Li is at least 5.7 times ATLAS on random supports, so the missing value cannot change the best published method. Logged as a failure, not re-run.
- The original instance is not regenerated (its generator is not in the report package); it enters each cell from the benchmark40 records. The new instances use a different RNG stream.

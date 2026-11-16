# Summary

Three changes to TQ-L, the tree loader of ATLAS, were expected to lower the ATLAS CNOT count without raising it anywhere. They are two extra GF(2) pre-transforms, a guarded direct-Toffoli rule and a toggle of the X mask. We evaluated them at AND cost 8 on 40 Hubbard and random settings, Chen et al.'s 66 instances and 64 random replicates, and the 40 settings at costs 6, 5 and 4, with all other records fixed. Because its cost steers the transform search to a worse end point, the guarded rule alone raises the count in 4 settings at cost 8, and all three changes together raise it once at each lower cost, in the same random setting. ATLAS v2 therefore also keeps the previous TQ-L candidates, so by construction it never exceeds the previous ATLAS in any of the 290 instance-settings. At cost 8 it is lower in 22 of 40 settings, with a Hubbard geometric-mean factor of 0.883 (smallest 0.795). Against the best published method the win/tie/loss record stays 34/6/0 at costs 8 and 6, while the geometric-mean ratio grows from 1.159 to 1.249 and from 1.149 to 1.238. Random supports and Chen et al.'s instances barely move. In the measurement-based class, the two cost-4 losses to the Vilmart–Ty–Mang adaptive variant become wins (31/7/2 to 34/6/0), and at cost 5 losses fall from 9 to 3 (22/9/9 to 31/6/3), two of them at ratios 0.977 and 0.983. Every circuit, measurement-based ones included, simulates exactly (minimum fidelity 1 − 8e−15).

# Details

**Experiment ID:** 2026-11-14_atlas_v2
**Date:** 2026-11-14 (plan, implementation, sanity tests) → 2026-11-15 (phases A, B and C run and analysis)
**Status:** complete; ATLAS v2 redefined on 2026-11-15 to keep the closed TQ-L candidates (analysis only, no new jobs). Phase A: 106 of 106 jobs succeeded (40 benchmark settings, 66 Chen et al. instances). Phase B: 104 of 104 jobs succeeded (64 random replicate settings, 40 benchmark settings at AND cost c = 4). Phase C: 80 of 80 jobs succeeded (40 benchmark settings at c = 6 and at c = 5).
**Mode:** hybrid, software (benchmark against unchanged published and plug-in records) and symbolic (exact simulation of every new circuit, exact count identities)

## What changed in ATLAS

Three changes to the own tree loader TQ-L only:
- **G, guarded direct-Toffoli rule.** The direct Toffoli onto a one-bit fan-out is used only when the stay child needs no AND; otherwise the generic branch (AND, one fan-out CNOT, switch, uncompute) runs. Exactly 4 CNOTs and 1 AND fewer per such node on a fixed support.
- **P, extended pre-transform pool.** Two TQ-L candidates added: rank reduction followed by the greedy weight transform (TQL+rg), and the full column-reduced echelon form after XOR with the best reference, synthesised by the cheapest of PMH s = 1..6 and greedy synthesis on A, A⁻¹, Aᵀ, A⁻ᵀ (TQL+rx).
- **F, mask flip.** Each TQ-L candidate is also loaded with its X mask toggled (removed, or the majority mask added); the cheaper is kept.

Published methods, plug-in candidates and the non-TQ-L own candidates (TQ, CVO-P, CVO+XOR) are read unchanged from the closed experiments. ATLAS(config) is the minimum over the config's TQ-L candidates and those unchanged records. "Closed ATLAS" is the configuration with none of the three changes. **"ATLAS v2"** keeps the closed TQ-L candidates and adds those with all three changes (G + P + F), so its CNOT count is min(closed ATLAS, G + P + F) by construction (asserted per instance-setting); on a CNOT tie the closed circuit is kept. G + P + F without the closed candidates is kept as an ablation, "v2-unsafe" (columns `*_GPF`), because it documents the guarded rule's search-path effect. This safe definition was adopted on 2026-11-15 on the author's order, after phase B; it changes only the analysis (both guard settings had been computed for every candidate), and no new job was run.

## Numerical results

Benchmark: the 40 settings of `2026-11-13_benchmark40` (Hubbard n = 16–60 and random n = 20–60, M = 16–1024). Ratio = best published / ATLAS (15 published methods, unitary class), tie band ±0.01. "Lower / higher" counts settings where ATLAS under the configuration is below / above the closed ATLAS.

| Configuration | Hubbard: ATLAS / closed, geometric mean (min) | Hubbard lower / higher | Random lower / higher | W/T/L (all 40) | Geometric-mean ratio, Hubbard / random / all |
|---|---|---|---|---|---|
| closed ATLAS | 1 | 0 / 0 | 0 / 0 | 34 / 6 / 0 | 1.190 / 1.115 / 1.159 |
| G only | 0.997 (0.979) | 10 / 3 | 0 / 1 | 34 / 6 / 0 | 1.193 / 1.114 / 1.161 |
| P only | 0.893 (0.809) | 21 / 0 | 1 / 0 | 34 / 6 / 0 | 1.332 / 1.115 / 1.240 |
| F only | 0.999 (0.974) | 2 / 0 | 0 / 0 | 34 / 6 / 0 | 1.191 / 1.115 / 1.160 |
| G + P | 0.884 (0.800) | 21 / 0 | 1 / 0 | 34 / 6 / 0 | 1.346 / 1.115 / 1.248 |
| G + F | 0.997 (0.972) | 10 / 3 | 0 / 1 | 34 / 6 / 0 | 1.194 / 1.114 / 1.161 |
| P + F | 0.893 (0.802) | 21 / 0 | 1 / 0 | 34 / 6 / 0 | 1.332 / 1.115 / 1.241 |
| G + P + F (v2-unsafe) | 0.883 (0.795) | 21 / 0 | 1 / 0 | 34 / 6 / 0 | 1.347 / 1.115 / 1.249 |
| **ATLAS v2** (closed pool + G + P + F) | 0.883 (0.795) | 21 / 0 | 1 / 0 | 34 / 6 / 0 | 1.347 / 1.115 / 1.249 |

- At this cost G + P + F is never above the closed ATLAS, so ATLAS v2 and v2-unsafe have the same CNOT count in all 40 settings.
- ATLAS v2 is below the closed ATLAS in 22 of 40 settings (21 of 24 Hubbard, 1 of 16 random) and above it in none. Largest reductions: Hubbard n = 16, M = 256 (2868 → 2281, factor 0.795), n = 20, M = 256 (3044 → 2453), n = 24, M = 256 (3033 → 2469), n = 24, M = 1024 (11950 → 9759). The three Hubbard settings left unchanged are n = 16, 20, 24 at M = 16, where a plug-in (QW behind the transform) stays cheapest.
- The minimum ratio over the Hubbard settings rises from 1.019 to 1.093; the maximum from 1.723 to 1.960 (Hubbard n = 16, M = 1024). No outcome class changes: the six ties (random, n ≥ 32, M ≥ 256, Rupprecht–Wölk selected) stay ties, because there TQ-L is not competitive with or without the changes. On the random settings the best TQ-L candidate falls by up to a factor 0.899, but only once (random n = 20, M = 1024: 14357 → 14341) below the plug-in that ATLAS already selected.
- Selected candidate (ATLAS v2): TQL+rg in 14 settings, TQL+rx in 8 (2 of them with the flip), TQL+w or TQL+f in 3 (the closed circuit, tied by its guarded version), plug-ins in 13, CVO+XOR in 2; closed ATLAS selected TQL+w or TQL+f in 17 settings, plug-ins in 21 and CVO+XOR in 2.
- Ablation: the extended pool accounts for almost all of the gain (geometric mean 0.893 of the closed ATLAS on Hubbard against 0.883 with all three). The guarded rule alone lowers ATLAS in 10 Hubbard settings but **raises** it in 4 settings (Hubbard n = 16, M = 256: 2868 → 2872; n = 20, M = 64: 617 → 639; n = 20, M = 1024: 10300 → 10439; random n = 20, M = 1024: 14357 → 14361): the guarded cost changes the path of the greedy transform search and ends at a worse transform. In 9 benchmark settings and 6 Chen instances a guarded search ends above the guarded loader evaluated on the unguarded search's end point (`guarded_search_worse_than_guarded_old_endpoint` in `aggregate.csv`). Combined with P the losses disappear at this cost (no setting above the closed ATLAS), but not at c = 4 (next sections); keeping the closed candidates in ATLAS v2 removes the risk. The mask flip alone lowers ATLAS in 2 settings (Hubbard n = 20, M = 256: 3044 → 2966; n = 24, M = 256: 3033 → 3028).
- Other resources of the selected circuit (ATLAS v2 against closed): Toffoli count at or below in 38 of 40 settings, non-Clifford count at or below in 38; ancillas beyond the n data qubits (`anc_total`, TQ-L counted as `anc − 1`) lower in 7 settings and higher in 9. Two large drops: Hubbard n = 48 and 60, M = 256, from 208 and 196 (VTM behind the transform) to 34 and 16 (TQ-L). Largest rise: Hubbard n = 60, M = 64, 4 → 12.
- Chen et al.'s 66 instances: the ATLAS CNOT count is unchanged on every instance. The best TQ-L candidate of ATLAS v2 falls in 22 instances (by up to a factor 0.5, random n = 4), but a plug-in stays cheaper or ties; without the closed candidates (v2-unsafe) it would rise in 4 instances (F₂ d = 9 and random n = 16, 20, 30; at most 424 → 443), again through the guarded rule's search path; on 7 instances TQ-L now ties the selected plug-in and is named first by the tie rule (same counts). The three Chen checks are unchanged: Toffoli count at or below the binary-encoding count in 30 of 30, CNOT / Clifford count 0.18–0.70, ancillas 0–10.
- Exactness: every circuit (6 TQ-L candidates × 2 guard settings × 2 flip variants per instance) simulated against the original support; minimum fidelity 1 − 8e−15 (benchmark) and 1 − 6e−16 (Chen).
- Reproduction: with none of the changes, the new code reproduces the closed TQ-L records (counts and transforms) and the closed ATLAS count in 40 of 40 benchmark settings and 66 of 66 Chen instances.
- Compute: 1.23 CPU-hours (benchmark) and 0.19 CPU-hours (Chen) for both guard settings; the guarded TQ-L candidates alone took 0.55 h on the benchmark. Wall clock 29 min on 3 workers (2026-11-15, 09:55–10:24).

## Phase B: random replicates

The 64 new random instance-settings of `2026-11-13_random_replicates` (four seeds per n ∈ {20, 32, 48, 60}, M = 16–1024), unit AND cost 8, same comparison rule.

- ATLAS v2 is below the closed ATLAS in 5 of 64 instance-settings and above it in none; all 5 are n = 20 with M ≥ 256 (smallest factor 0.995, seed 2001, M = 1024: 14371 → 14294). Win/tie/loss 41 / 23 / 0 before and after; geometric-mean ratio 1.124 before and after.
- Reproduction 64 of 64; minimum fidelity 1 − 2e−15; no guarded search ended above the guarded loader on the unguarded end point. Compute 2.38 CPU-hours.

## Phase B: AND cost c = 4 (measurement-based class)

The 40 benchmark settings with the AND pair costed (3, 1) (Gidney's AND, uncompute by X-basis measurement and a classically controlled CZ), as in `2026-11-13_cost_sensitivity`. Competitor and plug-in records are re-costed with that experiment's rule (8 − c CNOTs less per reported Toffoli). The primary comparison admits measurement-based competitor variants (Vilmart–Ty–Mang adaptive Toffoli); the unitary comparison excludes them. At (3, 1) the guarded rule also replaces the direct Toffoli at nodes whose stay child needs no AND, since the generic branch costs 5 CNOTs against 6.

| Configuration | Hubbard: ATLAS / closed, geometric mean (min) | Lower / higher (all 40) | W/T/L, measurement-based class | Geometric-mean ratio, all 40 |
|---|---|---|---|---|
| closed ATLAS | 1 | 0 / 0 | 31 / 7 / 2 | 1.121 |
| G only | 0.996 (0.970) | 15 / 3 | 31 / 7 / 2 | 1.124 |
| P only | 0.923 (0.833) | 21 / 0 | 33 / 7 / 0 | 1.181 |
| F only | 1.000 (1.000) | 0 / 0 | 31 / 7 / 2 | 1.121 |
| G + P + F (v2-unsafe) | 0.889 (0.799) | 23 / 1 | 34 / 6 / 0 | 1.208 |
| **ATLAS v2** (closed pool + G + P + F) | 0.889 (0.799) | 23 / 0 | 34 / 6 / 0 | 1.208 |

- The two settings that the closed ATLAS lost to the Vilmart–Ty–Mang adaptive variant become wins: Hubbard n = 48, M = 256 (ratio 0.932 → 1.088; 2166 → 1854 CNOTs) and n = 60, M = 256 (0.951 → 1.093; 2181 → 1898). Hubbard n = 32, M = 64 moves from tie to win (1.008 → 1.176). The extended pool alone already removes both losses (33 / 7 / 0).
- ATLAS v2 is above the closed ATLAS in no setting. Without the closed candidates, G + P + F (v2-unsafe) is above it in one: random n = 20, M = 1024 (10354 → 10404, factor 1.005), where the guarded cost steers the TQL+w search to a worse transform and the extended pool does not compensate; ATLAS v2 keeps the closed TQL+w circuit there (ratio 1.075, win, as before). Among the 210 instance-settings of phases A and B this is the only one where ATLAS v2 and v2-unsafe differ in CNOT count (phase C adds the same setting at c = 6 and c = 5); its measurement-based check is covered, since the closed best circuit is among the configuration-best circuits re-simulated below. Guarded searches end above the guarded loader on the unguarded end point in 11 of 40 settings at c = 4.
- Unitary comparison at c = 4: 34 / 6 / 0 before and after.
- Measurement-based uncomputation: every configuration-best TQ-L circuit (2–7 distinct circuits per setting, 138 in total) re-simulated with each paired AND uncomputed by measurement, for all-zero, all-one and three seeded random outcome sequences; minimum fidelity 1 − 8e−15. Unitary simulations of all candidates: minimum fidelity 1 − 8e−15.
- Reproduction 40 of 40 (closed TQ-L records and closed ATLAS count at c = 4). Compute 1.12 CPU-hours. Phase B wall clock 71 min on 3 workers (10:34–11:45).

## Frontier, ancilla budgets and non-Clifford criterion for ATLAS v2 (analysis only)

Analysis only; no new jobs. `code/frontier_v2.py` uses the definitions of `2026-11-13_benchmark40` (pool = own and plug-in candidates; `anc_total` = qubits beyond the n data qubits, flag qubit counted, TQ-L counted as anc − 1; budget penalty = cheapest candidate with `anc_total` ≤ a_max over the unconstrained optimum, minus 1, averaged over the feasible settings). Closed pool: benchmark40's candidates. v2 pool: the closed pool plus the six TQ-L candidates with all three changes, which is the set the ATLAS v2 selection draws from. Its optimum equals the ATLAS v2 count in all 40 settings (asserted). The closed columns reproduce benchmark40's frontier sizes, budget counts and non-Clifford optima in every setting (asserted).

| Quantity (40 benchmark settings) | closed ATLAS | ATLAS v2 |
|---|---|---|
| Mean CNOT penalty at a_max = 0, 2, 4, 8, 9, 40 (Hubbard) | 0.183, 0.057, 0.268, 0.304, 0.183, 0.0017 | 0.231, 0.154, 0.442, 0.463, 0.309, 0 |
| Same, random | 0.226, 0.067, 0.153, 0.206, 0.018, 0 | 0.226, 0.067, 0.153, 0.204, 0.016, 0 |
| Feasible settings at a_max = 0, 2, 4 (Hubbard; random) | 6, 12, 23; 4, 8, 12 | same |
| Ancillas of the unconstrained optimum (Hubbard; random) | 1–208; 0–16 | 1–34; 0–16 |
| Settings where the fewest-non-Clifford candidate differs from the CNOT optimum | 29 | 29 |
| Its non-Clifford saving, mean (max), over all 40 | 0.164 (0.335) | 0.151 (0.335) |
| Its CNOT cost, mean (max), over all 40 | 0.345 (1.057) | 0.456 (1.161) |
| Pareto frontier size in (CNOT, nC, anc_total), min–max (mean) | 2–9 (4.35) | 2–8 (4.23) |

- The budgeted CNOT counts move little: they are identical at a_max ≤ 2. v2 is lower in 3, 6, 9 and 22 settings at a_max = 4, 8, 9 and 40, with smallest factors 0.92, 0.83, 0.78 and 0.80 and mean factors over the 40 settings of 0.993, 0.985, 0.978 and 0.930. No setting becomes feasible that was not before.
- The relative price of an ancilla budget on Hubbard rises because the v2 optimum falls and the cheap low-ancilla candidates (plug-ins, CVO) are unchanged. The penalty at a_max = 4 goes from 0.27 to 0.44, and at a_max = 9 from 0.18 to 0.31.
- The unconstrained v2 optimum also needs far fewer ancillas: at most 34 on Hubbard, where the closed one needed up to 208.
- The non-Clifford criterion: the fewest-non-Clifford candidate differs in the same 29 settings. Its CNOT cost relative to the (lower) v2 optimum rises from 0.35 to 0.46 on average.
- A v2 tree candidate is on the frontier in 26 of 40 settings.
- **Chen et al. budget** (budget = the ancilla count of their binary-encoding method, 30 published instances, `results/chen_budget_v2.csv`): identical for closed and v2. A candidate within the budget exists in 30 of 30 instances, it equals the unconstrained count in 19, and the mean CNOT factor is 1.10 (maximum 1.57, random n = 8), as in `2026-11-13_chen_instances`. No budgeted count changes.
- The paper's frontier figure (`paper/figures/frontier.pdf`):
  - (a–d) the v2 pool in the CNOT × non-Clifford plane for the same four settings, with v2 tree candidates as black diamonds and frontier members filled;
  - (e, f) mean CNOT penalty against a_max, v2 solid and closed dotted.

## Scaling of the untransformed tree loader (Corollary 3, analysis only)

`code/scaling_v2.py` takes the untransformed TQ-L counts (TQL0, balanced and cohesive tree rules) from existing records:
- benchmark40: 40 settings, Hubbard n = 16–60 and random n = 20–60, M = 16–1024;
- chen_instances: 66 instances, F₂ d = 2–14, molecular d = 2–3, random d = n = 4–60;
- 110 synthetic excitation-bounded supports (w = 2, 4, 6, 8; n = 12–60; M = 16, 64, 256), from `theory/checks/out/synthetic.csv`; the figure plots w = 2 and w = 4 only.

These amount to 216 instances and 432 circuits. Each circuit is compared with two bounds proved in the paper:
- **Corollary 3:** CNOT ≤ (10 + max(D, 6))(M − 1) − 11, with D the Hamming diameter of the support.
- **Theorem 8:** any circuit with m ancillas needs at least max(⌈(M − 1 − 2n_var)/6⌉, ⌈(M − 1 − 2(n + m))/4⌉) CNOTs, evaluated with m = the TQ-L circuit's own ancillas.

D and n_var are recomputed from the supports, and the benchmark values match an independent computation (asserted).

- Coverage: 22 support sizes, M = 2–1024 (2.7 decades), n = 4–60, D = 4–58.
- **No circuit exceeds its Corollary 3 bound.** The largest ratio of count to bound is 0.93, on a synthetic w = 2, n = 32, M = 256 support. Per set, the cheaper rule sits at 0.41–0.70 of the bound on the benchmark, 0.19–0.79 on Chen et al.'s instances and 0.50–0.78 on the synthetic supports.
- No circuit is below its Theorem 8 lower bound. That bound is positive only for M ≥ 64, at 75 instances, where the counts are 49–651 times above it, which is the large constant of Corollary 9.
- CNOT per support term (CNOT/(M − 1)) stays between 7.6 and 19.4 on the synthetic supports for n from 12 to 60, and between 11.6 and 13.1 on the Hubbard settings for n from 16 to 60. On the 40 benchmark settings its rank correlation is 0.77 with D and 0.53 with n.
- The paper's scaling figure (`paper/figures/scaling.pdf`):
  - (a) CNOT/(M − 1) against n, with each instance's Corollary 3 bound as a dash;
  - (b) CNOT against M, log-log, with both bounds.

## Phase C: AND cost c = 6 and c = 5

The run covers the 40 benchmark settings at AND pair (3, 3), which is c = 6, and at (3, 2), which is c = 5: 80 jobs. They use the same code as phase B, with sets `c6` and `c5` added to `code/run_job.py`, `code/jobs_C.txt` listing the jobs and `results/code_freeze_sha256_phaseC.txt` pinning the code. Re-costing and comparison classes follow `2026-11-13_cost_sensitivity`. The unitary class is primary at c = 6 and the measurement-based class (Vilmart–Ty–Mang adaptive variant admitted) at c = 5; both are reported. ATLAS v2 is the safe selection, min(closed ATLAS at that c, three changes).

| | c = 6, closed | c = 6, ATLAS v2 | c = 5, closed | c = 5, ATLAS v2 |
|---|---|---|---|---|
| ATLAS / closed: Hubbard geometric mean (min) | 1 | 0.885 (0.772) | 1 | 0.892 (0.793) |
| Settings lower / higher than closed (all 40) | – | 23 / 0 | – | 23 / 0 |
| W/T/L, unitary class | 34 / 6 / 0 | 34 / 6 / 0 | 34 / 6 / 0 | 34 / 6 / 0 |
| Geometric-mean ratio, unitary class | 1.149 | 1.238 | 1.147 | 1.233 |
| W/T/L, measurement-based class | 19 / 7 / 14 | 24 / 8 / 8 | 22 / 9 / 9 | 31 / 6 / 3 |
| Geometric-mean ratio, measurement-based class | 1.059 | 1.142 | 1.091 | 1.172 |

**c = 5, primary class: measurement-based.**
- 9 losses become 3. Six losses turn into wins: Hubbard n = 16, M = 64; n = 20, M = 256; n = 32, M = 64 and 256; n = 48, M = 64; n = 60, M = 64. Three ties also become wins: Hubbard n = 16, M = 256; n = 20, M = 64; n = 24, M = 64.
- The three remaining losses are against the Vilmart–Ty–Mang adaptive variant: Hubbard n = 48, M = 256 (ratio 0.845 → 0.977) and n = 60, M = 256 (0.868 → 0.983), both close to the tie band; and random n = 20, M = 64 (0.981, unchanged).

**c = 6, primary class: unitary.**
- The record is 34 / 6 / 0 before and after, and the wins widen.
- In the secondary measurement-based class, 14 losses become 8.
  - Five Hubbard losses turn into 3 wins and 2 ties (n = 20 and 60 at M = 64), and random n = 48, M = 64 goes from tie to win.
  - The remaining 8 losses are 6 Hubbard settings (n = 16, 24, 32 at M = 64; n = 32, 48, 60 at M = 256; ratios 0.845–0.982) and random n = 20 and 32 at M = 64.

**Common to both costs.**
- ATLAS v2 is above the closed ATLAS in no setting.
- Without the closed candidates, the three changes rise once at each cost: random n = 20, M = 1024, 12302 → 12393 at c = 6 and 11328 → 11419 at c = 5. This is the same setting, and the same guarded-rule search-path effect, as at c = 4.
- Reproduction: with none of the changes, the new code reproduces the closed tree-loader records and the closed ATLAS count of `2026-11-13_cost_sensitivity` in 40 of 40 settings at both costs.
- Exactness: every unitary simulation has fidelity at least 1 − 8e−15. At c = 5, 140 configuration-best TQ-L circuits were re-simulated with measurement-based uncompute (all-zero, all-one and three seeded random outcome sequences), with minimum fidelity 1 − 8e−15.
- Compute: 1.28 CPU-hours (c = 6) and 1.34 CPU-hours (c = 5); wall clock 53 min on 3 workers (21:06–21:59).

## Sanity tests (before the run)

`code/smoke_test.py` → `results/smoke_test.txt`, all checks passed: the loader with the guard off equals the reference loader in counts and simulated state on 1040 (support, rule) pairs; with the guard on, the count equals C − 4n_τ and the AND count AND − n_τ, matching an independent node-by-node re-derivation (theory note script), with fidelity within 1e−15 of 1; at AND cost (3, 1) the identity C − 4n_τ − n_tof/none holds and measurement-based uncomputation of the guarded circuits is exact (negative control 0.43); the unguarded old candidates reproduce benchmark40 and the new candidates reproduce `2026-11-13_gf2_pretransform` on three settings.

## Hypothesis check

Supported, with ATLAS v2 defined to keep the closed TQ-L candidates. Refutation clause (ii) of the experiment plan (some setting above the closed ATLAS) is triggered by the guarded rule alone at both costs and, once, by the three changes without the closed candidates at AND cost c = 4, 5 and 6 (random n = 20, M = 1024, factors 1.005–1.008); with the closed candidates kept, ATLAS v2 is never above the closed ATLAS, in all 290 instance-settings and at all four AND costs, by construction. ATLAS v2 is strictly better on 21 of 24 Hubbard settings at cost 8, by a geometric-mean factor of 0.883 and at most 0.795. On Hubbard M = 64 the factor is 0.83–0.98 and at M = 16 with n ≥ 32 it is 0.92–0.93, as predicted from `2026-11-13_gf2_pretransform`; at M ≥ 256 it is larger than predicted (0.80–0.90). The guarded rule saves what the count identity predicts on a fixed support, but used alone it makes ATLAS worse in 4 settings, because its cost oracle steers the transform search (refutation clause (ii) of the experiment plan, for G alone). At cost 8 this never happens with all three changes together, so ATLAS v2 and v2-unsafe coincide there. No win/tie/loss outcome changes at cost 8; the gains widen existing wins. On Chen et al.'s instances the changes do not move ATLAS, and on the 64 random replicates they lower it in 5 instance-settings by at most a factor 0.995 without changing an outcome. At c = 4 (measurement-based class) ATLAS v2 turns the two losses to the Vilmart–Ty–Mang adaptive variant into wins (34 / 6 / 0) and is below the closed ATLAS in 23 of 40 settings, above in none. At c = 5 (measurement-based class) it reduces the losses from 9 to 3, the remaining ones within a factor 0.977–0.983 for two Hubbard settings; at c = 6 (unitary class) the record stays 34 / 6 / 0 with wider wins.

## Figures

The paper's figures are regenerated by the scripts in `paper/figures/` (see the top-level README). The working figures of this experiment are not included.

## Pointers

- Aggregate data: `results/aggregate.csv` (290 rows, one per set × instance-setting (`set` = bench, chen, rep, c4, c5, c6): ATLAS and best TQ-L candidate under each of the 8 configurations plus ATLAS v2 (`*_safe`; `*_GPF` is v2-unsafe), ratios, outcomes, resources of the closed, v2-unsafe and v2 selections, `safe_differs_from_GPF`, Chen checks, reproduction flags, fidelity, wall times), `results/aggregate.json` (summaries per set and family, sha256 of every closed file read), `results/candidates_long.csv` (all 3480 TQ-L records), `results/viz_schema.json`, `results/job_status.csv`; `results/frontier_v2.csv` and `.json` (frontier, budgets, non-Clifford criterion, closed and v2 per setting), `results/chen_budget_v2.csv`, `results/scaling_v2.csv` and `.json` (untransformed TQ-L against the two bounds).
- Full log: `experiment_log.json` (290 runs); raw records `results/raw/`; the per-job stdout/stderr are not included.
- Code: `code/atlaslib/tql2.py` (loader with the guard and measurement-based uncompute), `code/atlaslib/own2.py` (candidates, flip), `code/run_job.py`, `code/driver.py`, `code/analysis.py`, `code/figures.py`, `code/smoke_test.py`, vendored loaders and GF(2) code; code hashes in `results/code_freeze_sha256.txt` (phase A) and `results/code_freeze_sha256_phaseB.txt` (phase B; job code identical) and per run in the log.

## Notes

- The plug-in searches keep the weight greedy transform only; giving them the extended pool is outside this experiment.
- The closed experiments were read only; none was modified.

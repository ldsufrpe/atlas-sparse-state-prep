# Summary

The ATLAS report claims that rank reduction and the column-reduced echelon form, GF(2) maps fixed by the support's linear algebra, change the CNOT count of TQ-L or Rupprecht–Wölk by at most about 0.14 relative to the cost-guided greedy transform, and that the echelon form stays above its break-even at d = n = 60. We tested both parts on 12 Hubbard and 33 random d = n supports (n = 4 to 60), synthesising each echelon map by Patel–Markov–Hayes or greedy synthesis and adding its CNOTs to the loader's. Neither part holds. Rank reduction followed by the greedy transform lowers the TQ-L total on eight of the 12 Hubbard supports, by up to 0.22 of the greedy total (725 to 566 CNOTs at n = 32, M = 64). On the random supports the echelon form never pays for 8 ≤ n ≤ 30. At n = 60, greedy synthesis with a logarithmic cost brings the echelon map below its break-even for Rupprecht–Wölk in four of five instances, and with an XOR reference the echelon form is the cheapest pre-transform in all five, saving less than 0.05 of the greedy total. These crossings are conservative, because a stronger synthesiser would lower every echelon total. Both forms therefore extend the ATLAS candidate pool, where per-instance selection can only lower the CNOT count, and are not yet in the 40-setting comparison.

# Details

**Experiment ID:** 2026-11-13_gf2_pretransform
**Date:** 2026-11-13 (start) → 2026-11-14 (end)
**Status:** complete (45 of 45 instances, 666 loader × pre-transform records)
**Mode:** hybrid, symbolic (GF(2) maps, exact checks that each synthesised circuit implements its map) and software (CNOT totals)

## Numerical results

Instances: the 12 Hubbard supports of benchmark40 with M ∈ {16, 64}, and Chen et al.'s random d = n supports (seed 42 for n = 4–60, seeds 1000–1003 for n = 16–60). Loaders: TQ-L and Rupprecht–Wölk (RW). Pre-transforms: none; greedy (Algorithm 1 of the report); rank (Chen et al.'s rank reduction); rank + greedy (greedy started from the rank-reduced support); full column-reduced echelon form (rref), and the same after XOR with the best reference configuration (rref + XOR); partial echelon forms (RW only). Echelon maps are synthesised by Patel–Markov–Hayes (s = 1–6) and by greedy synthesis with sum, log and squared column-weight costs, each on A, A⁻¹, Aᵀ, A⁻ᵀ; the cheapest is kept. Totals = loader CNOTs + map CNOTs.

| Loader | Instances | rank + greedy below greedy | Echelon (any form) below greedy | Best total / greedy, minimum |
|---|---|---|---|---|
| TQ-L, Hubbard | 12 | 8 | 4 | 0.781 (n = 32, M = 64: 725 → 566) |
| TQ-L, random d = n | 33 | 11 | 11 | 0.500 (n = 4); 0.828 at n = 16 |
| RW, Hubbard | 12 | 4 | 0 | 0.982 (n = 48, M = 64) |
| RW, random d = n | 33 | 17 | 7 | 0.174 (n = 4); 0.954 at n = 60 |

- Hubbard, TQ-L: rank + greedy lowers the greedy total at n ≥ 32 for both M (M = 16: 117 → 105 for n = 32, 48, 60; M = 64: 725 → 566, 685 → 562, 686 → 565). The report bounded the effect of rank-start forms by roughly 0.14 of the selected cost; on these supports it is 0.22.
- Break-even of the full echelon form for RW at d = n (synthesis must cost less than the RW total without transform minus the RW cost on the echelon support): crossed at n = 60 in 4 of 5 seeds and at n = 50 in 1 of 5; never at n ≤ 40. Seed 42, n = 60: loader on the echelon support 878, synthesis 932 (greedy, log cost), break-even 986. The report quoted 1102 against a break-even of 939.
- With the XOR reference the echelon form is the cheapest pre-transform for RW at n = 60 in 5 of 5 seeds (total over greedy 0.954–0.998; best gain 1846 → 1762) and for TQ-L at n = 60 in 4 of 5 and n = 50 in 4 of 5 (0.966–0.995 at n = 60; best gain 1485 → 1434). On the random d = n supports no echelon form pays for 8 ≤ n ≤ 30. On Hubbard supports the echelon form with XOR reference beats greedy for TQ-L at n = 16 and n = 24 with M = 64 (649 → 580 and 683 → 661), never for RW.
- Synthesis: on the 90 echelon maps the best greedy synthesis is at or below the best PMH in 86; their ratio ranges from 0.79 to 1.8.
- Exactness: every circuit simulated against the original support, minimum fidelity 1 − 8e−16; every synthesised circuit implements its map exactly; the rank reduction zeroes exactly the dependent columns.
- Compute: 1.4 CPU-hours.

## Hypothesis check

Refuted in the direction that matters for the paper. The report's three claims do not hold on these instances: rank-start forms change the selected TQ-L cost by up to a factor 0.78 on Hubbard supports (claim: about 0.14); the echelon form does not pay at n ≤ 30 (this one holds on the random d = n supports for n ≥ 8, but not on two Hubbard supports with TQ-L); and at n = 60 a greedy synthesiser with a logarithmic cost brings the echelon synthesis below its break-even in four of five instances, so the echelon form with an XOR reference becomes the cheapest pre-transform for RW at n = 60. The gains at n = 60 are small (factor 0.954–0.998 of the greedy total). For ATLAS the result is an extension: adding rank + greedy and the echelon forms to the candidate pool can only lower its CNOT count, by up to a factor 0.78 on the Hubbard supports tested. That pool change is not part of the benchmark40 numbers.

## Figures

No manuscript figure yet; `results/viz_schema.json` describes four dashboard views (rank-start gain on Hubbard, echelon synthesis cost and break-even against n, best total over greedy on random supports).

## Pointers

- Aggregate data: `results/aggregate.csv` (90 rows, one per instance and loader; totals per variant, echelon loader/synthesis split, break-even against `none` and against greedy), `results/aggregate.json`, `results/records_long.csv` (all 666 records), `results/viz_schema.json`.
- Full log: `experiment_log.json` (45 runs).
- Code: `code/linsynth.py` (PMH, greedy synthesis, map check), `code/gf2maps.py` (rank reduction, echelon maps), `code/gf2_job.py`, `code/analysis.py`, plus the frozen benchmark40 loaders; per-run sha256 of every code file.

## Notes

- The synthesisers of Webster et al. (database-optimal and A*) were not re-implemented; a stronger synthesiser would move every echelon total down, so the break-even crossings here are conservative.
- The partial echelon forms (k ≈ r/4, r/2, 3r/4 pivots) never beat the full form with XOR reference at n = 60.
- The rank + greedy result is the basis of a candidate follow-up: ATLAS with the extended pre-transform pool on the 40 settings of benchmark40.

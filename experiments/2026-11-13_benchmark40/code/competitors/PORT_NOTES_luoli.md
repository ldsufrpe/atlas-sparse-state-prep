# Port notes: Luo–Li sublinear T-count SQSP (`luoli`)

Method: Luo & Li, *Sparse Quantum State Preparation with Sublinear T-Count*, arXiv:2608.00414, as
re-implemented in the report (`luo_li_sparse_sp.py`). This is **not** the published method verbatim. Lemma 6
is replaced by an own W_S. Lemma 7 is not implemented: the label state is prepared by Möttönen/UCRy
('minCNOT') or by an angle QROAM with a phase-gradient rotation ('minT'). The file's docstring and the report
appendix say so.

Files: `run_luoli.py` (runner, `METHOD = "Luo-Li (T-count)"`), `validate_luoli.py`, `validation_luoli.csv`.

## What was patched

| File | Patch | Why |
|---|---|---|
| `luo_li_sparse_sp.py` | `sys.path.insert(0, '.')` → the script's own folder, marked `# [port 2026-11-13]` | the import of the `ref` shim depended on the working directory |

The construction itself is unchanged. The report package has **no driver** for this method. `run_luoli.py`
is written from `prepare(P, A, n, eraser, obj, c_par, eps)` and from the parameters stated in the notes
column of `luoli_resultados.csv` / `luoli_n_grande.csv`:
- `eps = 1e-3`;
- eraser threshold `thr = n^1.5 log2 n` (256 for n=16, 387 for n=20, 539 for n=24, 905 for n=32);
- `minCNOT` = `obj='cnot'`, `minT` = `obj='T'`.

**Inferred from the CSVs (no code in the package):**
1. *When Lemma 11 is run.* For n ≤ 20 the Lemma 11 variants exist only for M ∈ {512, 1024}. For n ≥ 24 the
   single `Thm9` variant uses Lemma 11 at M = 1024 for n = 24 and n = 32 only. Both cases fit the rule
   **Lemma 11 iff s > thr**. The runner uses this rule. (Lemma 11 falls back to Lemma 10 when s − 1 ≤ thr,
   so the rule only decides which rows exist.)
2. *'c optimised'.* The runner sweeps c ∈ C_OPT_GRID = {1, 2, 4, 8, 16, 32}. Only r = ceil(log2(s/c)) enters
   the circuit. It keeps the c that minimises the variant's own objective, (cnot, T) for minCNOT and
   (T, cnot) for minT, with the first c winning ties. This reproduces every c the report lists, minCNOT and
   minT separately, at n = 16, 20, M = 512 and 1024: (4, 16), (2, 2), (32, 32), (2, 2), (1, 1), (2, 2).
   The grid stops at 32 for a reason. On hub20, M = 512, c = 64 (r = 3) would give 58460 CNOT (minCNOT) and
   T = 21711 (minT), which beats the report's c = 32 (62071 CNOT; T = 23647). So the report's grid did not
   include 64. The M = 512 checks were done in a separate sweep (not in the CSV). M = 512 is not a benchmark
   setting.
3. *n ≥ 24 Lemma 11 rows.* The c is optimised per objective in the same way. Check on hub24, M = 1024: see
   below.

## Determinism

There is no randomness and no wall-clock budget in the construction (the Lemma 5 λ choice and the Lemma 10
ι choice are exhaustive over small sets). The report's `eraser_total_test` (an L-as-total-function check)
uses `np.random.default_rng(0)`. It is a test, not part of the circuit, and the runner does not call it. Two
calls of `run()` on `rand20`, M=64, firstM gave identical dicts.

## Variants (same protocol as the report)

- n ≤ 20: `Thm9+Lemma10 (minCNOT)` and `Thm9+Lemma10 (minT)` for every s. When s > thr, also
  `Thm9+Lemma11 c=ceil(sqrt n)` and `Thm9+Lemma11 c optimised`, each in minCNOT and minT.
- n ≥ 24: `Thm9 (minCNOT)` and `Thm9 (minT)`, with eraser Lemma 10 if s ≤ thr, else Lemma 11 with c optimised.

Dict fields: `cnot` is `Ctx.cnot` (AND = 4, unpaired Toffoli = 6, paired CSWAP = 6, CX = 1). `toffoli` is
`Ctx.tof`. `rot` is `Ctx.rot` (label-prep rotations; for minT, 2 × gradient rotations). `anc` is `Ctx.peak`,
the peak number of allocated qubits beyond the n data qubits, label register included, with no flag. Extra
fields: `tcount`, `params`. The c sweep runs dry (`simulate=False`) and only the selected circuits are
simulated. The cost counters are the same with and without simulation. `fid` comes from `fidelity()`. The
minT variants have fid ≈ 1 − 1e-8 from the β-bit angle discretisation. `clean` is True when every ancilla
returned to |0> (the bit-matrix simulator asserts it).
Benchmark value: `min_cnot(rows)`. That is the Lemma 10 minCNOT row, or the Lemma 11 c-optimised minCNOT row
when s > thr.

## Validation (`validation_luoli.csv`)

Settings: hub16, hub20, rand20 at M = 16, 64, 256, 1024, plus hub32 and rand32 at M = 16, 64, with `topM`
and `firstM`. For Hubbard the support is identical, so it is run once.

- **firstM: 44/44 variant rows match exactly** (CNOT; Toffoli, rotations and ancillas also equal). This
  includes all Lemma 11 rows at M = 1024, both c rules and both objectives. All 16 benchmark values equal
  `Luo-Li (T-count) (original)` in `atlas_results_40_settings.csv`.
- **topM: Hubbard rows match. Random rows: 0/16 match**, with large differences because this method is very
  sensitive to the support and to its order (the label j → x^(j) and the eraser L(x) = j follow the input
  order):

| setting | M | min-CNOT port topM / report | relative |
|---|---|---|---|
| rand20 | 16 | 1339 / 1512 | −11.4 % |
| rand20 | 64 | 7554 / 7577 | −0.3 % |
| rand20 | 256 | 33406 / 29677 | +12.6 % |
| rand20 | 1024 | 86350 / 86346 | +0.005 % (other variants up to +2.7 %) |
| rand32 | 16 | 1933 / 1882 | +2.7 % |
| rand32 | 64 | 7961 / 8946 | −11.0 % |

  Cause: a different input (support, or order at M = 1024), not a code difference.
- **Truncation used by the report: `firstM`** (the first M stored entries) on the random sets.
- All circuits were simulated: fidelity ≥ 0.99999999 (minT) and 1 − 1e-15 (minCNOT), ancillas clean.

**Large-n checks (also in the CSV):** hub24 at M = 1024 (s > thr, Lemma 11): both `Thm9 (minCNOT)` (130390)
and `Thm9 (minT)` (184630) match. The per-objective c search picks c = 32 for both, as the report did, which
confirms rule 3. hub60 at M = 256 and M = 1024 (s ≤ thr, Lemma 10): all 4 rows match. Totals with these:
**firstM 50/50 variant rows and 19/19 benchmark values match.**

## Run time per setting

Wall time of one `run(P, A, n, simulate=True)` call. The 4-core laptop was shared with other jobs (load
average about 12) and another validation process.

| n | M=16 | M=64 | M=256 | M=1024 |
|---|---|---|---|---|
| 16 | 0.2 s | 0.6 s | 3.5 s | 112 s |
| 20 | 0.2–0.3 s | 0.6–1.0 s | 3.7–5.0 s | 137–152 s |
| 24 | — | — | — | 245 s (Lemma 11) |
| 32 | 0.2–0.3 s | 0.6–1.0 s | — | — |
| 60 | — | — | 7.9 s | 71 s (Lemma 10) |

The jump at M = 1024 comes from Lemma 11 (s > thr). That adds the c sweep (6 dry Lemma 11 runs per objective)
and 2 simulated Lemma 11 runs per objective. For n ≥ 48, thr > 1024, so every M uses Lemma 10 only (hub60,
M = 1024: 71 s). The slow settings are n = 24 and 32 at M = 1024 (Lemma 11, about 4 min or more).

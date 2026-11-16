# Port notes: quantum walks, Gonzales et al. (`qw`)

Runner `run_qw.py`; validation `validate_qw.py` → `validation_qw.csv`.
Source: `qwalk_sparse_sp.py` (method + report transform searches), drivers `run_afim_2026-10-31.py`,
`run_afim_v2.py` (plug-in runs) and the published-form driver, copied from
`reference/ATLAS_final_completo/codigo_concorrentes/` (CRLF→LF). The published-form driver
`run_qw.py` was **renamed `report_run_qw.py`** (content unchanged) so that the runner required by
INTERFACE.md can be called `run_qw.py`; the original is also in `reference/`.

## Patches (`# [port 2026-11-13]` in the source)

| File | Patch |
|---|---|
| `qwalk_sparse_sp.py` | `REF` (Windows path to `v4051b8ac_sparse_sp_benchmark.py`) → `_bootstrap.REF_PATH` (report version). |
| `qwalk_sparse_sp.py` | `greedy_affine(cap=120.0)` and `greedy_affine_v(cap=300.0)`: the wall-clock check `time.time()-t0 > cap` → evaluation cap `nev >= cap` (`cap=None` = no cap). These report transform searches are not used by `run_qw.py`. |
| `report_run_qw.py`, `run_afim_*.py` | not patched (Windows paths kept; superseded by `run_qw.py` + `settings.load_support`). |

The module version swap changes no validated count (`Cost.mcry/mcx`, `apply_*`, `fidelity` behave
as in the report runs).
`_all_mhs_fast` (in the module, unused by the report drivers) was checked equal to `_all_mhs` on
300 random frames and 4 real supports but is not faster here, so it is not used.

## Variants (`run`)

Labels as in `gonzales_quantum_walks_resultados.csv`:
- "QW MHS Nonlinear": Alg. 2, min CNOT over the two target rules (Alg.-2 target / re-chosen
  target); the Alg.-2 target wins ties, as `min()` in the report driver.
- "QW MHS Linear".
- "QW Greedy(MHS) Combined": Alg. 3 greedy insertion from the MHS-Linear order, kept if ≤ MHS
  Linear, else MHS Linear. **Only for M ≤ 128** (report: classical cost).
- Competitor value = min CNOT over the returned variants (`competitor_value`). The column
  "Quantum walks (original)" of `atlas_results_40_settings.csv` equals this minimum of the report
  rows in 40/40 settings (CSV check), and "Quantum walks (untransformed, plug-in run)" equals it
  in 40/40.
- `anc` = k−1 clean AND ancillas of the largest k-controlled gate (no flag); ancillas are not
  simulated (multi-controlled gates applied ideally), so `clean = None`.

## Plug-in rule (`PLUGIN_VARIANT`, `cost`, `build`)

Report appendix: "as an ATLAS plug-in, Greedy for M ≤ 64, Nonlinear for all M" (the report's
`run_afim_v2.py` searched with "GC" at M=16, 64 and "NL2" at M=256, 1024, and also kept the
earlier NL-re-chosen-target run). Port rule, one deterministic variant per M:

    cost(P, n) = min CNOT over, in this order (first minimum wins ties):
      1. MHS Nonlinear, Alg.-2 target        (all M)
      2. MHS Nonlinear, re-chosen target     (all M)
      3. Greedy(MHS) Combined                (only M <= GC_MAX_M_PLUGIN = 64)

`build(P, A, n)` constructs and simulates the same argmin, so `build()['cnot'] == cost()`.
On an untransformed support this equals the competitor value unless MHS Linear alone is the
minimum, which happens in 0/40 report settings (CSV check), so the untransformed plug-in equals
the competitor column in all 40 settings.

### Classical cost of the plug-in (important for the experiment driver)

One `cost()` evaluation on rand32 (`firstM`, n=32), this laptop under heavy load from other jobs
(load average 12–16 on 4 cores; the report machine was roughly 5–8x faster: its GC run at rand32 M=64 took 82 s):

| M | candidates evaluated | one `cost()` call | value (report) |
|---|---|---|---|
| 64 | NL ×2 + Greedy(MHS) Combined | **641 s** (nearly all of it GC) | 1486 (1486) |
| 256 | NL ×2 | **58 s** | 7898 (7898) |
| 1024 | NL ×2 | **1483 s** (≈ 25 min) | 39431 (39431) |

M=16: 2–7 s. A generic greedy transform search that calls `cost()` k times per accepted CNOT is
therefore impractical at M=64 (GC; ~10 min per call here) and M=1024 (~25 min per call). The
report capped its QW searches at 300 s (M=16, 64), 600 s (M=256) and 1200 s (M=1024) wall clock,
hit the cap in several settings (`cap_atingido` in `gonzales_qw_afim_v2.csv`), and reports those
values as upper bounds. Options for the driver (its decision, not taken here):
(a) keep the rule and cap the number of `cost()` evaluations per setting deterministically;
(b) set `run_qw.GC_MAX_M_PLUGIN = 16` (then the untransformed plug-in at M=64 differs from the
competitor column where GC wins: hub60 M=64 894 vs NL 958, rand60 M=64 2333 vs NL 2361);
(c) for M=1024 evaluate only one target rule (halves the time, but changes the variant).

## Truncation

**The report used `firstM` (`K[:M]`, as `report_run_qw.py` and `run_afim_*.py`)**. On random
supports `firstM` reproduces every validated count, `topM` none of the 14 random rows with M<1024
(e.g. rand20 M=64 NL 1147 vs 1224; rand32 M=16 GC 258 vs 255). Hubbard: identical supports.

## Validation (`validation_qw.csv`)

Settings: hub16, hub20, rand20 × M=16, 64, 256 (M=1024 skipped: > 2 min per run here, see the
cost table) and hub32, rand32 × M=16, 64, all variants, both truncations; plus rand32 M=256 and
M=1024 (MHS Nonlinear, `firstM`) from the timing run.
- Published form, `firstM`: **36/36 variant CNOT matches** (13 settings), competitor value
  (min over variants) 13/13, plus rand32 M=256 and M=1024 NL (2/2). Toffoli and ancilla counts
  equal the report in every matching row. Fidelity ≥ 1−7e-16 in every simulated run.
- `topM`: 22/36 (all Hubbard rows; the 14 random rows differ because the support differs).
- Plug-in, report truncation: `cost(P)` untransformed equals `best_sem` of
  `gonzales_qw_afim_v2.csv` in 6/6 checked settings (M=16 ×5, rand32 M=64), and
  `cost(T(P)) + |T|` with the report's transform T equals `best_com` in **5/5** M=16 settings
  (hub16 127→115, hub20 109→94, rand20 182→168, hub32 122→117, rand32 255→243).
- `cost == build['cnot']` and `run()` twice identical (hub16 M=16): both true.
- CSV-only: table column "Quantum walks (original)" = min over the report variants in 40/40;
  MHS Linear is strictly best in 0/40.
- **No mismatch** on the report truncation.

## Determinism

No randomness and no wall-clock budget in `run`/`cost`/`build` (the report's transform-search
functions now take evaluation caps). The walk orders break ties by the index of a state in P,
so the count depends on the order of P (`settings.load_support` fixes it). Run times were removed
from the `notes` strings so that `run()` twice gives identical dicts.

## Run time of `run()` (published form, with simulation; same loaded laptop)

M=16: 2–8 s. M=64 (dominated by Greedy(MHS) Combined): 205 s (hub20), 239 s (hub32), 435 s
(hub16), 443–665 s (rand20), 589–849 s (rand32, slowest validated setting). M=256 (no GC):
70–117 s. M=1024 was not run through `run()`; MHS Nonlinear alone takes ~25 min (rand32) and
MHS Linear should take about half of that, by the report's ratio (report timings: 307–407 s NL and 151–218 s L on its machine).

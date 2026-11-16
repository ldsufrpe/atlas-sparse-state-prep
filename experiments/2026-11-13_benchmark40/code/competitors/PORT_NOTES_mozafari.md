# Port notes: Mozafari, De Micheli & Yang decision diagrams (`mozafari`)

Runner `run_mozafari.py`; validation `validate_mozafari.py` → `validation_mozafari.csv`.
Source: `dd_mozafari.py`, copied from `reference/ATLAS_final_completo/codigo_concorrentes/`
(CRLF→LF). The package has **no driver** for this method (`run_case` is defined but never called);
`run_mozafari.run` is the driver, written from `run_case`, `best_order`, `candidate_orders` and
`dd_mozafari_benchmark.csv`. Not an ATLAS plug-in.

## Patches (`# [port 2026-11-13]` in the source)

| Patch | Reason |
|---|---|
| `REF` (Windows path to `v4051b8ac_sparse_sp_benchmark.py`) → `_bootstrap.REF_PATH` | file not in the package; report version used |
| `best_order(..., time_budget=20.0)` → `best_order(..., max_swaps=None)`; the wall-clock check inside the transposition pass → `nsw >= max_swaps` | determinism |
| `run_case(..., time_budget=20.0)` → `run_case(..., max_swaps=None)` | same |

The module version swap changes no count: all validated counts that are not affected by the
float tie below match (`Cost.mcry`, `Cost.mcx`, `apply_*`, `fidelity` agree with what the report used).

## Variants

| Port label | Report label | Description |
|---|---|---|
| `DD natural order` | DD-Mozafari (ordem natural) | Algorithm 1, variable order 0..n-1 |
| `DD best order` | DD-Mozafari (melhor ordem) | Algorithm 1, best of 7 candidate orders + one pass of adjacent transpositions |
| `DD best order + control pruning` | DD-Mozafari + poda de controles | same order, each control set pruned to a minimal isolating subset (report's addition) |

The column "Mozafari DD (original)" of `atlas_results_40_settings.csv` is the **pruned variant**
in 40/40 settings (0/40 natural, 0/40 best order). `competitor_value(rows)` returns it.
`anc` = qA + the k−1 clean AND ancillas of the largest multi-controlled gate (flag-like qA is
included). `clean` = qA returns to |0> in the simulation (AND ancillas are not simulated).

## Deterministic cap replacing `time_budget=20.0`

The 20 s budget (which also covered the 7 candidate evaluations) could stop the single pass of
n−1 adjacent transpositions early. `validate_mozafari.py --scan40` replays the search for all 40
settings (report truncation, paper cost only, no simulation) and records for which numbers k of
transposition evaluations the best-order CNOT **and** the order label (e.g. `p1_desc+swap`) equal
the report. In **40/40 settings the full pass (k = n−1) reproduces the report**; the smallest
reproducing k is 0–46 (column `k_reproducing`; e.g. rand60 M=1024: any k ≥ 17 of 59). So the
budget never cut the pass before its last improvement, and the deterministic cap is
**`MAX_SWAPS = None` (complete pass of n−1 transpositions)**.

## Truncation

**The report used `firstM` (`K[:M]`)**. On random supports `firstM` reproduces the report
(rand20 M=16,64,256,1024 and rand32 M=16,64: all three variants match), `topM` does not
(e.g. rand20 M=64 pruned 3215 vs 3359; rand32 M=64 5430 vs 5527). rand20 M=1024 matches with both
(same support set; the DD does not depend on the order of P). Hubbard: identical supports.

## Validation (`validation_mozafari.csv`)

Published form, settings hub16/hub20/rand20 × M=16,64,256,1024 and hub32/rand32 × M=16,64:
- `firstM`: **47/48 CNOT matches**; Toffoli and ancilla counts equal the report in every CNOT match.
  All fidelities ≥ 1−4e-16, qA clean in every run.
- `topM`: 32/48 (all Hubbard rows except the one below, and rand20 M=1024).
- **Mismatch: hub20 M=16, pruned variant: 693 vs 698 CNOT (−5, −0.7%), 102 vs 103 Toffoli**
  (natural 1248 and best order 1128 match). Cause, verified: the candidate order
  `balanced_first` sorts bits by −min(p, 1−p), p = (A²)·B computed by a BLAS matmul. Bits 2 and
  17 (particle–hole symmetric pair) differ only by round-off (~1e-16). This machine sorts 17
  before 2; swapping that pair gives the same best-order cost 1128 but pruned **698 / 103 — the
  report values** (all 32 of 64 flip patterns of the six near-tied pairs that swap (2,17) give
  698, the other 32 give 693). The report's platform rounded differently. The count is
  deterministic on one platform (run twice: identical) but platform-dependent through this tie;
  other Hubbard settings have the same symmetric near-ties, so their pruned counts can in
  principle differ across platforms too, although every other validated one matches.
  A platform-independent alternative was tested and **rejected**: treating values of p within
  1e-12 as equal and ordering them by qubit index changes the candidate orders of all 24 Hubbard
  settings and gives 3 mismatches instead of 1 (hub16 M=16 pruned 572 vs 568, hub20 M=16 pruned
  703 vs 698, hub24 M=16 best order 1327 vs 1297), so the report's platform did not break these
  ties by index either; the source is left unpatched.
- Order-search scan (all 40 settings, firstM, paper cost only): 40/40 best-order CNOT and order
  labels reproduced with the full pass.
- Determinism: `run()` twice on rand20 M=64 gives identical dicts.

## Run time (this laptop, heavily loaded: load average 12–16 on 4 cores)

Full `run()` with simulation and pruning: ≤ 1 s for M ≤ 64, 4–6 s at M=256, 32 s (hub16),
44 s (hub20) and 73 s (rand20, slowest validated) at M=1024. Order scan (paper cost only):
up to 64 s (rand60, M=1024).

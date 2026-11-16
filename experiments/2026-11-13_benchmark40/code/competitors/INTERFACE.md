# Competitor runner interface (port of the report-package re-implementations)

Every published method of the benchmark gets one module `code/competitors/run_<key>.py`.
The original report scripts (`*.py` copied verbatim from
`reference/ATLAS_final_completo/codigo_concorrentes/`, CRLF→LF) stay in this folder and are
patched only where needed (paths, imports, wall-clock budgets). Every patch is marked in the
source with a comment `# [port 2026-11-13] <reason>` and listed in `PORT_NOTES_<key>.md`.

## Imports and paths

```python
import _bootstrap            # puts code/atlaslib and code/competitors on sys.path
from _bootstrap import REF_PATH   # path of code/atlaslib/sparse_sp_benchmark.py
from sparse_sp_benchmark import Cost, apply_xor_cond, apply_ry_cond, fidelity
from settings import load_support   # code/atlaslib/settings.py
```

- Replace every hard-coded Windows path to `v4051b8ac_sparse_sp_benchmark.py` /
  `v4685e9b3_sparse_sp_benchmark.py` by `REF_PATH`. Those two file versions are not in the
  package; the port uses the report version of the module for all methods. Check against the
  report CSVs whether this changes any count, and say so in the port notes.
- Never read the `.npz` files directly: use `load_support(setting_id, M, truncation)`.

## Required API

```python
METHOD = "<canonical name>"      # e.g. "Rupprecht-Wolk"

def run(P, A, n, simulate=True) -> list[dict]:
    """Run every variant of the method that the report ran, in published form (no affine
    transform). One dict per variant."""
```

Each dict has at least:

| key | type | meaning |
|---|---|---|
| `variant` | str | variant label (English) |
| `cnot` | int | CNOT count under the uniform cost model of `sparse_sp_benchmark.Cost` |
| `toffoli` | int | AND computations / Toffolis as counted by the report (`Cost.andg` or the method's own field) |
| `rot` | int | rotation count as counted by the report (`Cost.rot` convention: 1 uncontrolled, 2 controlled) |
| `anc` | int | ancillas beyond the n data qubits (and beyond the flag, where the report excludes it — say which) |
| `simulated` | bool | whether the circuit was simulated |
| `fid` | float or None | fidelity |abs overlap| with the target, from `fidelity()` |
| `clean` | bool or None | ancillas returned to 0 |
| `notes` | str | free text (orderings, parameters) |

For the five plug-in methods (QW, RW, VTM, GH, LimTDD) also provide

```python
PLUGIN_VARIANT = "<variant label used as ATLAS plug-in>"
def cost(P, n) -> int:            # exact CNOT count of the plug-in variant on support P
def build(P, A, n, simulate=True) -> dict:   # same dict schema + key 'state' (sparse dict basis->amp over all qubits) when simulate
```

`cost` and `build` must agree: `build(P,A,n)['cnot'] == cost(P,n)` for every P.

## Determinism (hard requirement)

- No wall-clock budgets. Replace every `time_budget`/`cap` in seconds by a deterministic cap
  (number of evaluations, passes or candidates). Choose the cap so the report numbers are
  reproduced as closely as possible, and record the cap.
- Every random choice uses `np.random.default_rng(<fixed seed>)` passed explicitly.
- Running `run(P, A, n)` twice must give identical dicts (check it on one setting).

## Validation against the report

Write `code/competitors/validate_<key>.py` that runs the method on the report settings and
compares, variant by variant, with the report CSV in
`reference/ATLAS_final_completo/resultados_concorrentes/`. For each setting try both
`truncation="topM"` and `truncation="firstM"` and record which one reproduces the report.
Output a CSV `code/competitors/validation_<key>.csv` with columns
`setting_id, M, truncation, variant, cnot_port, cnot_report, match` and a short
`PORT_NOTES_<key>.md` (what was patched, which settings match, every mismatch with its size
and cause if known, run time per setting).

Keep validation runs short: all M for n=16, 20 (`hub16`, `hub20`, `rand20`) where each run
takes under ~2 min, plus at least M=16 and 64 for one n>=32 Hubbard and one n>=32 random set.
Do not launch the full 40-setting runs: the experiment driver does that.

## Python environment

`.venv/bin/python` (project virtual environment) (numpy 2.5, scipy 1.18, pandas 3.1).
Do not install packages. Run with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`.

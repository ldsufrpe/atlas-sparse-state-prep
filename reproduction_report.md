# Reproduction report

Date: 2026-11-16. A copy of this repository, without `.git`, was placed on a separate machine and the commands below were run there.

## Environment

- Linux x86_64, 16 cores; not the machine the experiments ran on.
- Python 3.12.3 (a standalone build installed by `uv` 0.5.11; the system Python was not used).
- A fresh virtual environment with exactly the 15 pinned packages of `requirements.txt`; `pip freeze` matched the file line by line.
- `OMP_NUM_THREADS=1`, as in the original runs.

## Paper numbers and figures

| Check | Command | Outcome |
|---|---|---|
| Every number of the paper | `.venv/bin/python paper/scripts/make_macros.py` | **pass**: 487 macros, `paper/experimental_macros.tex` byte-identical (1 s) |
| Figure `ratio_map` | `.venv/bin/python paper/figures/make_fig_ratio_map.py` | **pass**: 0 differing pixels at 150 dpi; `figure_manifest.json` byte-identical (3 s) |
| Figures `frontier` and `scaling` | `.venv/bin/python paper/figures/make_fig_v2_relabel.py` | **pass**: 0 differing pixels at 150 dpi for each figure (5 s) |

The PDF bytes of the figures differ from the paper's only in the creation date that matplotlib embeds.

## Analyses (results rebuilt from `results/raw/`)

Each command runs from `experiments/<id>/code/`. Each output file was compared byte by byte with the file shipped in `results/`.

| Experiment | Command | Outcome |
|---|---|---|
| `2026-11-13_benchmark40` | `analysis.py` | **pass**, with one documented exception: all files byte-identical except `aggregate.csv`, whose 110 computed columns are identical, but which lacks the 15 `report_*` columns (see below) (4 s) |
| `2026-11-13_chen_instances` | `analysis.py` | **pass**: all files byte-identical (1 s) |
| `2026-11-13_cost_sensitivity` | `analysis.py` | **pass**: all files byte-identical (2 s) |
| `2026-11-13_gf2_pretransform` | `analysis.py` | **pass**: all files byte-identical (1 s) |
| `2026-11-13_random_replicates` | `analysis.py` | **pass**: all files byte-identical (2 s) |
| `2026-11-14_atlas_v2` | `analysis.py`, `frontier_v2.py`, `scaling_v2.py` | **pass**: all files byte-identical, including `aggregate.csv`, `candidates_long.csv`, `frontier_v2.*`, `chen_budget_v2.csv` and `scaling_v2.*` (3–4 s each) |

The 15 `report_*` columns of `2026-11-13_benchmark40/results/aggregate.csv` hold the values of the original ATLAS report, for comparison. `analysis.py` adds them only when the report's table (`reference/ATLAS_final_completo/dados/atlas_results_40_settings.csv`) is present, and that table is not part of this repository. No number of the paper uses these columns.

A shorter `aggregate.csv` changes its sha256. That sha256 is recorded by `random_replicates/results/aggregate.json`, `atlas_v2/results/aggregate.json` and `atlas_v2/results/frontier_v2.json`, which is their only difference when they are rebuilt after it. The files above were compared with the shipped `aggregate.csv` restored.

## Smoke tests and synthetic supports

| Check | Command | Outcome |
|---|---|---|
| Smoke test, benchmark40 | `cd experiments/2026-11-13_benchmark40/code && ../../../.venv/bin/python smoke_test.py` | **pass** (5 s) |
| Smoke test, atlas_v2 | `cd experiments/2026-11-14_atlas_v2/code && ../../../.venv/bin/python smoke_test.py` | **pass**; `results/smoke_test.txt` byte-identical (29 s) |
| Synthetic supports | `OMP_NUM_THREADS=1 .venv/bin/python theory/checks/check_bounds.py synthetic` | **pass**: `theory/checks/out/synthetic.csv` byte-identical (25 s) |

## Re-run jobs

30 jobs that took under 60 s in the original runs were re-run. They come from all six experiments: the own pool, eight published methods and seven plug-ins. Each ran from the experiment's `code/` folder, as its driver runs it (`ATLAS_AND` for `2026-11-13_cost_sensitivity`; `run_job_phaseAB.py` for the phase A/B jobs of `2026-11-14_atlas_v2`):

- `2026-11-13_benchmark40`: `own`, and the published methods `rw`, `mozafari`, `cvoqram`, `qw`, `vtm`, `lilu` and `lll`, and the plug-ins `qw` and `sgr`; Hubbard and random, M = 16–256;
- `2026-11-13_random_replicates`: `limtdd` (published and plug-in), `gh` (plug-in) and `vtm` (published);
- `2026-11-13_cost_sensitivity`: one job at each AND cost, (4,4), (3,3), (3,2) and (3,1);
- `2026-11-13_chen_instances`: the plug-ins `mgr`, `pgr`, `vtm` and `sgr`, on molecular and random instances;
- `2026-11-13_gf2_pretransform`: two instances;
- `2026-11-14_atlas_v2`: one job from each set (`bench`, `rep`, `chen`, `c4`, `c5`, `c6`).

Each new record was compared field by field with the shipped record in `results/raw/`. Timing fields (wall, search and synthesis seconds, timestamps, memory) and the recorded code hashes were excluded; floats were compared with a relative tolerance of 1e-9.

**30 of 30 match in every remaining field**: the CNOT, T, Toffoli, rotation, non-Clifford and ancilla counts of every candidate, the fidelities, transforms and X masks.

The recorded code hashes differ only where expected:
- the seven files listed in `CODE_REDACTIONS.md`;
- `run_job.py` and `run_job_phaseAB.py` in `2026-11-14_atlas_v2` (see the README);
- files changed between batches of `2026-11-13_benchmark40`, as its per-run hashes record.

## Not re-run

- The full job sets (4 277 jobs, hours of CPU time).
- The `validate_*.py` scripts of `code/competitors/`. They compare each reimplementation with the tables of the original report, which are not part of this repository; their outputs are the shipped `validation_*.csv`.

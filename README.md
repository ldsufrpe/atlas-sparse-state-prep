# ATLAS — code and data

Reproducibility repository for the paper *ATLAS: cost-guided affine transforms and loader selection for sparse quantum state preparation*, by Tiago M. L. de Veras and Leon D. da Silva.

- Preprint: arXiv link to be added.
- Journal version: DOI to be added.

## What this is

ATLAS prepares sparse quantum states. It applies a GF(2) affine relabelling of the basis strings, accepting a CNOT of the map only when it lowers the exact CNOT count of the loader that follows. It then selects, per instance, among exactly simulated circuits of its own loaders (among them the shared-AND decision-tree loader TQ-L) and of published loaders. The selection works on the CNOT × non-Clifford × ancilla frontier.

This repository holds what is needed to check and reproduce the paper's numbers and figures:

- the code of every experiment, including our reimplementations of 15 published methods;
- the input data;
- the aggregated results;
- the per-run logs (parameters, versions, sha256 of every code file used);
- the scripts that turn the results into the paper's numbers and figures.

It is a curated export, not the working directory in which the research was done. The manuscript itself is not included.

Headline result (unitary class, AND cost c = 8): on 40 Hubbard-derived and random supports, ATLAS needs more than 1% fewer CNOTs than the best of 15 published methods in 34 settings, ties in 6 and loses none.

## Repository structure

```
README.md  LICENSE  LICENSE-data  CITATION.cff  THIRD_PARTY_NOTICES.md  requirements.txt
reproduction_report.md            # what was re-run from this repository, and the outcome
CODE_REDACTIONS.md                # lines removed from the frozen code for this release
paper/
  scripts/make_macros.py          # every number of the paper, from the CSVs below
  experimental_macros.tex         # its frozen output, as used in the paper
  figures/make_fig_ratio_map.py   # Fig. ratio_map
  figures/make_fig_v2_relabel.py  # Figs. frontier and scaling
  figures/*.pdf                   # the three figures as in the paper
theory/checks/                    # generator and CSVs of the synthetic supports of the scaling figure
experiments/<id>/
  README.md                       # summary and details of the experiment
  code/                           # frozen code of the experiment (see "Frozen code")
  data/                           # inputs, with provenance_sha256.txt
  env/                            # requirements.txt and system_info.json of the run
  experiment_log.json             # one entry per job: parameters, inputs, code sha256, outputs
  results/                        # aggregate.csv, the long tables and raw/ (one JSON record per job)
```

## Experiments

| Folder | Content | Jobs |
|---|---|---|
| `2026-11-13_benchmark40` | 40 settings (Hubbard and random supports, n = 16–60, M = 16–1024); own pool, 15 published methods and 8 published loaders behind the affine transform | 910 |
| `2026-11-13_chen_instances` | the 66 instances of Chen et al., regenerated with their generator, against their published counts | 660 |
| `2026-11-13_cost_sensitivity` | AND cost c = 8, 6, 5, 4, unitary and measurement-based comparison classes | 160 |
| `2026-11-13_gf2_pretransform` | rank-reduction and echelon starting points for the affine transform | 45 |
| `2026-11-13_random_replicates` | 4 new random instances per random setting | 1312 |
| `2026-11-14_atlas_v2` | the ATLAS of the paper: extended pre-transform pool, guarded direct-Toffoli rule and X-mask toggle, on all sets above; frontier, ancilla budgets and scaling analyses | 290 |

The ATLAS counts in the paper come from `experiments/2026-11-14_atlas_v2/results/aggregate.csv`, in the `*_safe` columns. The counts of the published methods and plug-ins come from the earlier experiments, which `2026-11-14_atlas_v2` reads without modifying them.

## Requirements

Python 3.12 and the pinned packages of `requirements.txt` (numpy, scipy, pandas, matplotlib, SciencePlots).

```sh
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

## Reproducing the paper

All commands run from the repository root. Every command in this section was re-run from a clean copy of this repository, on another machine, with the pinned environment; `reproduction_report.md` gives the outcomes. The numbers and the three figures came out identical.

| Paper item | Command | Produces |
|---|---|---|
| All numbers in the text and tables | `.venv/bin/python paper/scripts/make_macros.py` | `paper/experimental_macros.tex` |
| Figure `ratio_map` | `.venv/bin/python paper/figures/make_fig_ratio_map.py` | `paper/figures/ratio_map.pdf` |
| Figures `frontier` and `scaling` | `.venv/bin/python paper/figures/make_fig_v2_relabel.py` | `paper/figures/{frontier,scaling}.pdf` |

The first two commands read only the CSVs under `experiments/*/results/`; the third also reads `experiments/2026-11-14_atlas_v2/results/raw/`.

To rebuild the results of an experiment from its raw records, run `../../../.venv/bin/python analysis.py` from its `code/` folder (for `2026-11-14_atlas_v2`, then `frontier_v2.py` and `scaling_v2.py`). Run `2026-11-13_benchmark40` first, because later experiments read its results. One difference is expected: `2026-11-13_benchmark40/results/aggregate.csv` as shipped also carries 15 `report_*` columns, the values of the original ATLAS report, which `analysis.py` adds only when that report's table is present. That table is not part of this repository, and no number of the paper uses these columns.

To re-run the circuits themselves, use each experiment's `code/driver.py` (which calls `code/run_job.py` per job) and then its `code/analysis.py`. The job lists are in the drivers and in `code/jobs*.txt`. Circuits are simulated exactly and checked against their target states; each experiment's README states the scope of the check. Running every job takes hours of CPU time. The `smoke_test.py` scripts of `2026-11-13_benchmark40` and `2026-11-14_atlas_v2` are quick sanity checks.

## Raw records

`experiments/*/results/raw/` holds one JSON record per job (3 377 in all): every candidate circuit with its counts, fidelity, transform and X mask. Each experiment's `analysis.py` rebuilds `results/` from these records, and the frontier and scaling figures read them. The per-job stdout and stderr are not included.

## Frozen code

Each experiment carries its own copy of the code. Every run records the sha256 of every file under `code/` (`inputs.code_sha256` in `experiment_log.json`), and `results/code_freeze_sha256*.txt` lists the frozen state. The files under `code/` are kept byte-identical to the versions that produced the results, which is why they keep their original comments, some in Portuguese.

Seven files of `code/competitors/` contained file paths on the machine where the original report was prepared, in constants that no job reads; those constants were removed for this release. `CODE_REDACTIONS.md` lists the changed lines and both sha256 values of each file.

In `2026-11-14_atlas_v2`, `code/run_job.py` is the phase C version, which added the job sets `c5` and `c6`. The 210 jobs of phases A and B ran with the earlier version, kept as `code/run_job_phaseAB.py`; its sha256 is the one recorded for those jobs. `code/analysis.py` and `code/figures.py` were revised after the runs (analysis only, no new jobs), so they differ from the phase freeze lists; the versions here produced `results/aggregate.csv`.

The reimplementations in `code/competitors/` share our sparse simulator and cost model (`code/atlaslib/sparse_sp_benchmark.py`). Each file names the paper it implements. `PORT_NOTES_*.md` documents how each one was checked, and `validation_*.csv` holds the results of those checks.

## Citation

See `CITATION.cff`.

## License

- Code: MIT (`LICENSE`).
- Data, results and figures: CC-BY-4.0 (`LICENSE-data`).
- Third-party files (Chen et al.'s instance generator and published counts, MIT): see `THIRD_PARTY_NOTICES.md`.

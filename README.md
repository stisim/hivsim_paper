# hivsim_paper

This repository holds the work for decomposing disagreement between HIV models. HIV models fitted to Malawi (EMOD-HIV, Optima HIV and HIVsim, with HIV Synthesis and Thanzi la Onse in progress) are re-expressed as interchangeable components in Starsim v4 (EMOD′, Optima′ and so on: `docs/naming.md`). Swapping those components one at a time traces how much of the difference in policy-relevant outputs each modelling choice accounts for.

## Docs

[docs/README.md](docs/README.md) is the map of the docs: what to read first and where each kind of thing lives. In short:

| File | What it is |
|---|---|
| [docs/interim/README.md](docs/interim/README.md) | The interim write-up (15 Dec 2026): does the method work, with the evidence |
| [docs/plan.md](docs/plan.md) | The plan from January 2027 and the sprint reviews |
| [docs/components.md](docs/components.md) | How each model is split into parts, with the decisions of 13 Dec |
| [docs/core_question.md](docs/core_question.md) | The core question: decompose EMOD vs Optima in Bansi-Matharu 2025 Figure 3A (Malawi) |
| [docs/vision.md](docs/vision.md) | The proposal: motivation, goals and methods |
| [analyses/](analyses/) | Every result, numbered, each with a README (before running) and a SUMMARY (after) |
| [tools/swap_explorer/](tools/swap_explorer/) | The swap explorer: a one-page app over the stored hybrids |
| [stisim.org/hivsim_paper](https://stisim.org/hivsim_paper/) | The docs site, built from `site/` |

## Setup

Two conda environments are defined here:

```bash
conda env create -f envs/starsim.yml  # hp_v4: Optima′ (models/optima/v4), HIVsim, and the shared scoring and plots
conda env create -f envs/optima.yml   # Optima HIV 2.12.2, only for regenerating the references in models/optima/reference/
```

A third, `emod`, runs the EMOD-HIV binary; its setup is in `models/emod/README.md`. HIV Synthesis′ and the TLO port have their own notes in `docs/synthesis/` and `docs/tlo/`.

- `envs/starsim.yml` (env `hp_v4`) pins the released Starsim 4.0.3 and STIsim 2.0.0 from PyPI (Python 3.12 or later). Change a pin on purpose and rerun the tests (`pytest`, about 5 minutes in parallel). Analyses up to 41 were run on Starsim 4.0.1; each records its versions.
- Optima′ runs from `models/optima/reference/optima_malawi_ref.obj` (committed, 0.7 MB). The full exports that the checks against Optima need (`models/optima/v4/compare.py`, `acceptance.py`) are too large for git: make them in `raw_results/optima_ref/` with `export_ref.py` and `component_ref.py` in env `optima`.
- The Starsim wheel on PyPI comes with its kernels built. Installing Starsim from a git clone instead means compiling them (Numba and Rust); see Starsim's docs.

## Layout

Each model goes through three stages: its **reference** version (published or finalized, never tuned here), its **v4** translation into Starsim v4 components, and **swaps** of those components between models. Code and inputs live in `models/`; every figure and result lives in `analyses/`.

| Folder | What it holds |
|---|---|
| `models/<model>/reference/` | The reference model and the scripts that rerun it |
| `models/<model>/v4/` | The Starsim v4 translation (EMOD′ and Optima′). HIVsim is already v4 |
| `models/emod/reference/source/` | The calibrated EMOD-HIV Malawi model, unchanged (see `models/emod/README.md`) |
| `models/optima/reference/` | The Optima HIV Malawi project (`Malawi_20220912.prj`), the scripts that rerun it on Optima 2.12.2, and its reference outputs |
| `models/hivsim/` | HIVsim on Malawi and its bridges to the other models; its provisional parameter set (`reference/pars.json`) comes from [hivsim_malawi](https://github.com/stisim/hivsim_malawi), where it is calibrated |
| `models/synthesis/` | HIV Synthesis′ (Starsim rebuild, in progress); the TLO port is analysis 35 |
| `common/` | Shared by every model: the Malawi targets (`targets.csv`, described in `docs/targets.md`) and `targetfit.py`, which scores runs against them and draws the standard figures; `cascade/`, the condensed cascade; `transmission.py`, transmissions by the source's cascade stage; `swaps/`, the runner that builds and runs hybrids; `crn.py`, per-person random draws |
| `analyses/NN_slug/` | One per result: README before running, SUMMARY after, `outputs/`, `figures/` (files prefixed by model) |
| `docs/` | The write-ups, design, plan and inventories; `docs/README.md` is the map |
| `tools/` | The swap explorer |
| `site/` | The docs site (Quarto); `site/render` builds it |
| `tests/` | The tests (`pytest`) |
| `resources/` | Figures 1 and 3 of Bansi-Matharu et al. 2025 |
| `envs/` | Conda environments |

`raw_results/` holds large outputs, including runs of the reference models. Not committed (gitignored). Anything a figure needs is copied into the analysis's `outputs/`.

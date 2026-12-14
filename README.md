# hivsim_paper

This repository holds the work for decomposing disagreement between HIV models. HIVsim, EMOD-HIV and Optima HIV, each fitted to Malawi, are re-expressed as interchangeable components in Starsim v4. Swapping those components one at a time traces how much of the difference in policy-relevant outputs each modelling choice accounts for.

## Docs

[docs/README.md](docs/README.md) is the map of the docs: what to read first and where each kind of thing lives. In short:

| File | What it is |
|---|---|
| [docs/interim/README.md](docs/interim/README.md) | The interim write-up (15 Dec 2026): does the method work, with the evidence and what remains |
| [docs/components.md](docs/components.md) | How each model is split into parts, with Robyn's decisions of 13 Dec |
| [docs/core_question.md](docs/core_question.md) | The core question: decompose EMOD vs Optima in Bansi-Matharu 2025 Figure 3A (Malawi) |
| [docs/vision.md](docs/vision.md) | The proposal: motivation, goals and methods |
| [analyses/](analyses/) | Every result, numbered, each with a README (before running) and a SUMMARY (after) |

## Setup

There are three conda environments:

```bash
conda env create -f envs/starsim.yml  # hp_v4: Optima′ (models/optima/v4), HIVsim, and the shared scoring and plots
conda env create -f envs/optima.yml   # Optima HIV 2.12.2, only for regenerating the references in models/optima/reference/
```

The third, `emod`, runs the EMOD-HIV binary; its setup is in `models/emod/README.md`.

- `envs/starsim.yml` (env `hp_v4`) pins the released Starsim 4.0.1 and STIsim 2.0.0 from PyPI (Python 3.12 or later). Change a pin on purpose and rerun the checks, such as `models/optima/v4/acceptance.py` (about 3 minutes).
- Optima's references (`models/optima/reference/*.obj`) are committed, so the Optima′ checks run in `hp_v4` alone.
- The Starsim wheel on PyPI comes with its kernels built. Installing Starsim from a git clone instead means compiling them (Numba and Rust); see Starsim's docs.

## Layout

Each model goes through three stages: its **reference** version (published or finalized, never tuned here), its **v4** translation into Starsim v4 components, and **swaps** of those components between models. Code and inputs live in `models/`; every figure and result lives in `analyses/`.

| Folder | What it holds |
|---|---|
| `models/<model>/reference/` | The reference model and the scripts that rerun it |
| `models/<model>/v4/` | The Starsim v4 translation (EMOD′ and Optima′). HIVsim is already v4 |
| `models/emod/reference/source/` | Daniel's calibrated EMOD-HIV Malawi model, unchanged (see `models/emod/README.md`) |
| `models/optima/reference/` | The Optima HIV Malawi project (`Malawi_20220912.prj`), the scripts that rerun it on Optima 2.12.2, and its reference outputs |
| `models/hivsim/reference/` | HIVsim's finalized parameter set, once [hivsim_malawi](https://github.com/stisim/hivsim_malawi) has one; HIVsim is calibrated there |
| `common/` | Shared by every model: the Malawi targets (`targets.csv`, described in `docs/targets.md`) and `targetfit.py`, which scores runs against them and draws the standard figures; `cascade/`, the condensed cascade; `transmission.py`, transmissions by the source's cascade stage |
| `analyses/NN_slug/` | One per result: README before running, SUMMARY after, `outputs/`, `figures/` (files prefixed by model) |
| `docs/` | The write-ups, design, plan, status and inventories; `docs/README.md` is the map, and superseded docs are in `docs/archive/` |
| `resources/` | Source documents, such as survey reports |
| `envs/` | Conda environments |

`raw_results/` holds large outputs, including runs of the reference models. Not committed (gitignored). Anything a figure needs is copied into the analysis's `outputs/`.

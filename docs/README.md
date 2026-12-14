# Docs: a map

## Read first

1. [interim/README.md](interim/README.md): the interim write-up (15 Dec 2026): the question, the method, the evidence that it works, the decisions taken and what's left. Its figures are in `interim/figures/`, described in `interim/figures_fidelity.md` and `interim/figures_decomposition.md`.
2. [components.md](components.md): how each model is split into parts, where the models differ, and Robyn's decisions of 13 Dec under each question.
3. [status_2026-12-03.md](status_2026-12-03.md): the latest status doc (3 Dec). For anything newer, see the interim write-up and the latest analyses' SUMMARYs.

## Where things live

| Kind | Where |
|---|---|
| The question and the proposal | [core_question.md](core_question.md) (Figure 3A of Bansi-Matharu 2025), [vision.md](vision.md) (the proposal), [narrative_draft.md](narrative_draft.md) (draft introduction) |
| Design | [components.md](components.md) (the parts, current), [components_reference.md](components_reference.md) (code-level detail, older slot names), [swap_design.md](swap_design.md) (paths, attribution, calibration, endpoint identity; its §1 is superseded by components.md) |
| Plan and status | [plan.md](plan.md) (sprints to 15 Dec; after that, the interim write-up's "What's left"), [status_2026-12-03.md](status_2026-12-03.md), [readouts/](readouts/) (team check-ins) |
| The models as found | [emod_inventory.md](emod_inventory.md) (EMOD-HIV Malawi), [optima_inventory.md](optima_inventory.md) (Optima HIV Malawi), [targets.md](targets.md) (the common Malawi targets) |
| Decisions of October | [prompts.md](prompts.md) (the P0–P5 plan and the record of prompts to 4 Nov; cited for the decisions of 27 Oct) |
| Results | `../analyses/NN_*/`: README before running, SUMMARY after. A superseded analysis says so at the top of its SUMMARY |
| Superseded docs | [archive/](archive/): each starts with a line saying what superseded it |
| Housekeeping | [cleanup_2026-12-13.md](cleanup_2026-12-13.md): inventory of every doc and figure, and what was archived or fixed |

Code and inputs are in `../models/` and `../common/`; the setup (env `hp_v4`: Starsim 4.0.1, STIsim 2.0.0) is in the top-level [README](../README.md).

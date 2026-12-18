# Docs: a map

## Read first

1. [interim/README.md](interim/README.md): the interim write-up (15 Dec 2026): the question, the method, the evidence that it works, the decisions taken. Its figures are in `interim/figures/`, described in `interim/figures_fidelity.md` and `interim/figures_decomposition.md`.
2. [plan.md](plan.md): the plan from January 2027 (the swap explorer first) and the sprint reviews so far; [readouts/](readouts/) has the latest sprint readout.
3. [components.md](components.md): how each model is split into parts, where the models differ, and the decisions under each question.

## Where things live

| Kind | Where |
|---|---|
| The question and the proposal | [core_question.md](core_question.md) (Figure 3A of Bansi-Matharu 2025), [vision.md](vision.md) (the proposal) |
| Names | [naming.md](naming.md): EMOD′, Optima′ and the other rebuilds against the original models |
| Design | [components.md](components.md) (the parts, current), [components_reference.md](components_reference.md) (code-level detail, older slot names), [swap_design.md](swap_design.md) (paths, attribution, calibration, endpoint identity; its §1 is superseded by components.md) |
| Plan | [plan.md](plan.md), [readouts/](readouts/) |
| The models as found | [emod_inventory.md](emod_inventory.md) (EMOD-HIV Malawi), [optima_inventory.md](optima_inventory.md) (Optima HIV Malawi), [synthesis_scoping.md](synthesis_scoping.md) and [synthesis/](synthesis/) (HIV Synthesis), [tlo/](tlo/) (Thanzi la Onse), [targets.md](targets.md) (the common Malawi targets) |
| Side-by-side comparisons | `interim/art_side/`, `interim/nat_hist_side/`, `interim/transmission_side/`, `interim/networks/` |
| Results | `../analyses/NN_*/`: README before running, SUMMARY after. A superseded analysis says so at the top of its SUMMARY |
| The swap explorer | `../tools/swap_explorer/` (its README) |

Code and inputs are in `../models/` and `../common/`; the setup (env `hp_v4`: Starsim 4.0.3, STIsim 2.0.0) is in the top-level [README](../README.md).

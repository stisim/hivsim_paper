# Names used in this project

*13 Dec 2026. How we name the models and the steps of the method, in the repo, the figures, the swap explorer and the slides. The rule: a name without a prime is the original model or its published results; a name with a prime is our Starsim rebuild. Anything we measured on our own runs belongs to the model we ran.*

## The models

| Name | What it is | Checked against the original? |
|---|---|---|
| **EMOD** | IDM's EMOD-HIV program, and the published Malawi model run in it (Bansi-Matharu et al. 2025; the PLoS Med 2026 deaths paper). "Real EMOD" or "the EMOD binary" means our runs of that program. | It is the original |
| **EMOD′** | Our rebuild of that Malawi model in Starsim | Yes: against EMOD runs, within run-to-run noise (analyses 02–06, 09, 17) |
| **Optima** | Optima HIV, the original (compartmental) program, and its Malawi projects. "Our Optima project" is the 2022 Malawi project we run; it is not the calibration MIHPSA published. | It is the original |
| **Optima′** | Our rebuild of Optima HIV in Starsim. Level 0: equations; **level 1**: agents infected by Optima's average force of infection; **level 2**: agents with one-off contacts, by Optima's acts between populations (`docs/components.md`) | Yes: within 2% of our Optima project 2000–2020, except new infections in 2017 and 2020 |
| **HIVsim** | STIsim's HIV model as configured here. It is natively Starsim, so it has no prime | Not a rebuild; nothing to check against |
| **Synthesis** | UCL's HIV Synthesis (SAS), and its published results | It is the original |
| **Synthesis′** | Our first-draft translation of HIV Synthesis into Starsim parts (`models/synthesis/v4/`, from `hiv_synthesis_MLW21Jan25.sas` with the Malawi parameters) | **Not yet**: no Synthesis runs to check against; compared only with published numbers |
| **TLO** | Thanzi La Onse (UCL/TLOmodel), the original Python model, and its published results | It is the original |
| **TLO (Starsim port)** | Cliff Kerr's port of TLO to Starsim (starsimhub/TLOmodel, branch `starsim-version`), run unmodified (analysis 35). Short label where space is tight: **TLO port** | Only through TLO's published numbers |

**Why TLO (Starsim port) has no prime.** The prime marks our own rebuild, built part by part to match its original. The TLO port is neither the original nor ours: someone else's translation of TLO's whole code base, which we run as it is. "TLO (Starsim port)" says that. Don't write "TLO′", and don't write plain "TLO" for our runs of it.

**Synthesis′ is a draft.** Say "first-draft translation" (or "first draft") until it has been checked against Synthesis runs, and describe its differences from the published numbers neutrally, as differences between our draft and the published model.

**Which name, when:**
- A published number or bar (Figure 3A, the PLoS Med 2026 deaths, a paper's description): the original, without a prime: "published EMOD", "Optima's Figure 3A bar".
- A result from our runs: the rebuild, with a prime: "EMOD′ gives 35% of infections from undiagnosed people".
- What a model *is* (its structure, its parameters, as read from its code or papers): the original ("Optima's mixing matrices", "EMOD's campaign"). Once it is in a rebuild and runs, it is the rebuild's: "Optima′'s cascade", "EMOD′'s natural history".
- A part swapped between rebuilds is always the rebuild's: "Optima′'s cascade into EMOD′", not "Optima's cascade into EMOD′".

## The parts (slots)

| Slot | Name | What it contains |
|---|---|---|
| **D** | Population (demography) | Births, pregnancies, deaths from other causes, ageing; Optima's forcing of group sizes to data |
| **RN** | Risk and network | Who has sex with whom, how often, with condoms or not; risk groups and sex work. In Optima′ the populations are also its risk groups, so D and RN go together on Optima paths |
| **N** | Network (arm name) | In analysis 36, the arm that swaps only the mixing into Optima′'s one-off contacts: "N" there is EMOD′'s *measured* mixing (acts and condom use by population pair), not EMOD′'s partnership network |
| **S** | Seeding | How and when the epidemic starts |
| **T** | Transmission | Chance of infection per act (by sex, condoms, the source's infectiousness) and the calibrated transmission level |
| **H** | Natural history | CD4 and stages, HIV deaths, infectiousness by stage, ART's biology (in the rebuilds, ART's effect sizes travel with H) |
| **C** | Cascade (interventions) | Testing, linkage, ART start, stop and restart, PMTCT, VMMC, PrEP |
| **V** | Disease, whole | S + T + H together: the slot of the first HIVsim → EMOD′ path (analysis 16), before the disease was split |
| **X** | Solver | Optima's equations or agents; every Optima′ hybrid runs as agents |

## The method

- **Hybrid**: a model whose parts come from more than one model, for example EMOD′ with Optima′'s cascade. It runs on the population (D) of one model, its **base** (or host).
- **Swap**: replacing one part of the base with another model's part ("swap C", "the C swap"). Parts are swapped only between our Starsim models (rebuilds, HIVsim, and, once bridges exist, Synthesis′ and the TLO port), never with the originals.
- **Own**: a model with all of its own parts ("EMOD′ own", "Optima′ own"). The two **ends** of a comparison are the base's own run and the other model's own run.
- **Uncalibrated**: a hybrid run with each part's own parameters, no refit after the swap.
- **Compensated (refitted)**: the same hybrid refitted on two knobs (a transmission scale and an ART-uptake scale) to the same targets as the ends. Say "compensated (refitted)" on first use; not "calibrated", which is what the original models are.
- **Share of the gap closed**: (hybrid − base own) / (other own − base own), paired by cell. 0 = no change from the base; 1 = lands on the other model; above 1 overshoots; below 0 moves away. Always within one analysis, against its own two ends. Not "percentage explained" (parts interact, so shares needn't add to 1).
- **Cell**: one run of one parameter set and seed. Every hybrid of an analysis runs in the same cells (common random numbers).
- **Endpoint identity**: with every part swapped, a hybrid equals the other model's own run exactly.

## Measured on a rebuild means the rebuild's

Mixing, networks, cascade rates or any other behaviour measured on our runs belong to the model we ran: **EMOD′'s measured mixing**, **EMOD′'s network**, **Optima′'s linkage**, not EMOD's or Optima's. EMOD′ matches EMOD within noise in its outputs, but we haven't measured EMOD's own network, so "EMOD's network" would claim more than we know. Likewise, TLO numbers from our runs are **the TLO port's**, and Synthesis numbers from our runs are **Synthesis′'s**.

## Common slips

| Don't write | Write |
|---|---|
| EMOD's parts into HIVsim | EMOD′'s parts into HIVsim |
| Optima's cascade into EMOD′ | Optima′'s cascade into EMOD′ |
| EMOD's mixing (measured on our runs) | EMOD′'s measured mixing |
| TLO gives 16,600 deaths (our run) | TLO (Starsim port) gives 16,600 deaths; TLO published 17,835 |
| Synthesis gives 42k infections (our run) | Synthesis′ (first draft) gives 42k; published Synthesis 22,689 |
| TLO′ | TLO (Starsim port), or TLO port |
| the three rebuilds (EMOD′, Optima′, HIVsim) | EMOD′, Optima′ and HIVsim (HIVsim isn't a rebuild) |
| calibrated hybrid | compensated (refitted) hybrid |

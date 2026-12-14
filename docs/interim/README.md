# Interim deliverable, 15 December 2026: does the idea work?

*Draft, 13 Dec. Names as in `docs/naming.md` (a prime marks our Starsim rebuild; no prime, the original or its published results). Figures: `figures/`, described in `figures_fidelity.md` and `figures_decomposition.md`. Each claim cites the analysis it comes from (`analyses/NN_*/SUMMARY.md`).*

## The question

EMOD-HIV and Optima HIV disagree, for Malawi, on how many new infections there are and where they come from: in Figure 3A of Bansi-Matharu et al. (2025), Optima attributes 28% of 2020 sexual transmissions to people diagnosed but never treated, EMOD 4%; EMOD attributes 41% to people on ART, Optima 18%. We want to know which parts of the models cause this.

## The method

1. Rebuild each model in Starsim (**EMOD′**, **Optima′**) from the same kinds of parts: population, network, disease, interventions, measurement (`docs/components.md`).
2. Check each rebuild reproduces its original.
3. Swap parts between the rebuilds one at a time, with common random numbers. The change in output at each step is that part's contribution to the gap. A model with every part swapped must equal the other model exactly (endpoint identity).
4. Refit after each swap, to separate what a part does from what calibration would absorb.

The idea works if each of these steps can be done, and if the steps give clear, stable answers.

## Evidence that it works

**1. The rebuilds reproduce the originals.**
- EMOD′ matches EMOD within run-to-run noise, part by part and whole (analyses 02–06, 09, 17).
- Optima′ as equations matches Optima within 2% every year 2000–2020, except new infections in 2017 and 2020 (2.2%, 2.4%; the 2020 excess comes from Optima's own handling of time, analysis 19). Signed off 13 Dec.
- Optima′ as agents matches its equations (within 0.35% at 400,000 agents, analysis 20); as separate swappable modules it matches in distribution (analysis 26).

**2. The reference points are settled.**
- EMOD's published total was the open problem: we got ~35% too many infections (analysis 25). With the campaign files the published runs used, real EMOD gives the published total (median 32.8k against 30,582 in 2024) and Figure 3A's shares within 3 points (analysis 30). The gap was a campaign version.
- Our Optima project (2022) is not the calibration MIHPSA published. So the Optima end of every comparison is ours (Optima′, from that project), measured the same way as EMOD′.

**3. Swapping a part gives clear answers, both ways.**
- **Interventions (the cascade, C)** carry the split between "diagnosed never treated" and "on ART": 0.5–0.75 of the gap in each direction, and C and H together close essentially all of the diagnosed-never-treated gap (analyses 24, 27).
- **Natural history (H)** drives the number of new infections, with the same sign in both directions, 10–12 times the gap in totals as a Shapley value (analyses 27, 29).
- **Infectiousness on ART** (only parameters swapped) moves new infections by more than the whole gap either way in 2020 (1.5× and 3.5×; 0.8× and 1.7× in 2024), but the on-ART share by only ~12% of its gap (analysis 32).
- **What's left is visible too.** Going into Optima′, C and H close only about half of the on-ART gap (0.45 in 2020); the rest sits in the parts not yet swapped. Going into EMOD′ they close all of it (1.1).
- So EMOD′ and Optima′'s near-agreement on the total hides large differences that offset each other. That's a finding the method makes visible.

**4. The answers survive refitting.** Refitting each hybrid to the same targets absorbs part of the effect on infections (about 73% of H's effect on EMOD′, 28% on Optima′; ~85% of C's on EMOD′), but the share findings stay (analyses 28, 29).

**5. A full path lands exactly on the other model.** HIVsim → EMOD′, swapping every part in turn: 1,000 runs, no errors, and both ends bit-identical to the models built directly (analysis 16).

**6. Parts combine, and show where to look next.** Taking Optima′'s interventions and natural history together into EMOD′ reproduces Optima′'s Figure 3A shares within 6 points; once refitted, its new infections too (what remains: −2.2k, 95% CI −6.3k to +1.8k). The other way, into Optima′, they close "diagnosed, never treated" but leave about 20 points of "on ART" and 25 of "undiagnosed" to the parts not yet swapped: the network, population, seeding and transmission (analysis 33).

**7. The model that isn't agent-based now has a network.** Optima′ with Optima's mixing as one-off contacts between agents (level 2, built 13 Dec) reproduces Optima′'s average force of infection (level 1) within agent noise: counts within 0.14% on average, Figure 3A shares within 0.25 points, prevalence by group within 0.11 points (100,000 agents, 40 seeds; analysis 34). So the network becomes a swappable part for EMOD′, Optima′ and HIVsim, and the network swap can go through the other model's measured mixing without choosing partnership durations for Optima′.

**8. The infrastructure is on released software.** As of 13 Dec, the repo runs on Starsim 4.0.1 and STIsim 2.0.0 (all tests pass). Optima′ gives bit-identical results to the old pin; EMOD′ the same results within noise (analysis 33).

**9. The network swaps, and adds to the interventions and natural history.** Optima′'s one-off contacts were given EMOD′'s measured mixing in place of its own (acts by population pair and condom use, measured on EMOD′'s own runs; no partnership durations chosen for Optima′).
- Compensated (refitted), adding it to C+H closes 0.70 of the "on ART" gap (C+H alone 0.53) and all of "interrupted" (0.30), and cuts C+H's "undiagnosed" overshoot from 21 points to 9 (2020).
- Most of the effect is an interaction with C+H: on Optima′'s own cascade the mixing changes little in the shares.
- Uncalibrated (not refitted), EMOD′'s mixing can't sustain Optima′'s epidemic under Optima′'s transmission: EMOD′ has about a tenth of Optima′'s sex-work acts.
- About 10 points remain for partnership structure (EMOD′'s actual network), seeding, transmission and population (analysis 36; `figures/decomp5_network_swap_2020.png`).

## Decisions taken (13 Dec)

Recorded in `docs/components.md`: failure on ART belongs to the disease, re-suppression to interventions; where HIVsim lacks a feature the other models have, it's added as an intervention; Optima gets a network from its mixing matrices (level 2), and the network swap goes through the other model's measured mixing; mother-to-child transmission belongs to the disease; outputs use current sex workers and clients; Optima hybrids start in 1990; infectiousness from another model's disease is relative to its own untreated chronic stage; Optima's PMTCT, infant diagnosis and PrEP move into its interventions; Optima′ signed off. Open: where ART's effect sizes sit (disease or intervention; EMOD and HIVsim put them in the intervention, Optima in the disease).

## What's left (January to March)

- Rebuild EMOD′ on the 2023 campaign (the published reference) and recheck its fidelity.
- Complete the core path: seeding and transmission, network (via level 2), population; endpoint identity EMOD′ ↔ Optima′; the Shapley decomposition with intervals.
- HIVsim as a third model: its interventions as a table, its reference refit; HIVsim ↔ Optima′.
- The treatment-interruption scenarios (2026–2035) and the intervention ranking.
- Manuscript and submission by 31 March 2027.

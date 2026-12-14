# Interim deliverable, 15 December 2026: does the idea work?

*Draft, 13 Dec. Names as in `docs/naming.md` (a prime marks our Starsim rebuild; no prime, the original or its published results). Figures: `figures/`, described in `figures_fidelity.md` and `figures_decomposition.md`. Each claim cites the analysis it comes from (`analyses/NN_*/SUMMARY.md`).*

## The question

EMOD-HIV and Optima HIV disagree, for Malawi, on how many new infections there are and where they come from: in Figure 3A of Bansi-Matharu et al. (2025), Optima attributes 28% of 2020 sexual transmissions to people diagnosed but never treated, EMOD 4%; EMOD attributes 41% to people on ART, Optima 18%. We want to know which parts of the models cause this.

## The method

1. Rebuild each model in Starsim (**EMOD′**, **Optima′**) from the same kinds of parts: population, network, disease, interventions, measurement (`docs/components.md`).
2. Check each rebuild reproduces its original.
3. Swap parts between the rebuilds one at a time, with common random numbers. The change in output at each step is that part's contribution to the gap. A model with every part swapped must equal the other model exactly (endpoint identity).
4. Refit after each swap, to separate what a part does from what calibration would absorb.

We judge the method to work if each of these steps can be carried out and gives results that are stable across directions and refitting.

## Evidence so far

**1. The rebuilds reproduce the originals.**
- EMOD′ matches EMOD within run-to-run noise, part by part and whole (analyses 02–06, 09, 17).
- Optima′ as equations matches Optima within 2% every year 2000–2020, except new infections in 2017 and 2020 (2.2%, 2.4%; the 2020 excess comes from Optima's own handling of time, analysis 19). Signed off 13 Dec.
- Optima′ as agents matches its equations (within 0.35% at 400,000 agents, analysis 20); as separate swappable modules it matches in distribution (analysis 26).
- Limits: EMOD′'s year-by-year check against EMOD used the original input files; with the two fixes to those files there is only a one-set comparison (analyses 17, 18). EMOD′ is on the 2025 campaign, about 25–30% above the published total (analysis 30). Optima′ reproduces our Optima project, not the published Optima calibration.

**2. The reference points are settled.**
- EMOD's published total was the open problem: we got ~35% too many infections (analysis 25). With the campaign files the published runs used, real EMOD gives the published total (median 32.8k against 30,582 in 2024) and Figure 3A's shares within 3 points (analysis 30). The difference came from the campaign version.
- Our Optima project (2022) is not the calibration MIHPSA published. So the Optima end of every comparison is ours (Optima′, from that project), measured the same way as EMOD′.

**3. Swapping a part gives consistent results in both directions.**
- Interventions (the cascade, C) carry the split between "diagnosed never treated" and "on ART": about 0.5–0.75 of the gap in each direction as a single step (analysis 24); as a Shapley value, 0.55–0.68 of the diagnosed-never-treated gap and 0.38–0.56 of the on-ART gap (analysis 29). C and H together close essentially all of the diagnosed-never-treated gap (analyses 27, 29).
- Natural history (H) drives the number of new infections, in the same direction both ways (EMOD′'s H gives more infections than Optima′'s on either model's people), 10–12 times the gap in totals as a Shapley value (analyses 27, 29). The size of this effect depends on a provisional choice: infectiousness relative to each model's own untreated chronic stage (analysis 27, decision 1).
- Infectiousness on ART (only parameters swapped) moves new infections by more than the whole gap either way in 2020 (1.5× and 3.5×; 0.8× and 1.7× in 2024), but the on-ART share by only ~12% of its gap (analysis 32).
- Going into Optima′, C and H close only about half of the on-ART gap (0.45 in 2020); the rest sits in the parts not yet swapped. Going into EMOD′ they close all of it (1.1) (analysis 29, uncalibrated; analysis 33 gives 0.44 and 1.11).
- So EMOD′ and Optima′'s near-agreement on the total hides large differences that offset each other, which a comparison of outputs alone would not show.

**4. The share results persist after refitting.** Refitting each hybrid to the same targets absorbs part of the effect on infections (about 73% of H's effect on EMOD′, 28% on Optima′; ~85% of C's on EMOD′), but the share results remain (analyses 28, 29).

**5. A full path lands exactly on the other model.** HIVsim → EMOD′, swapping every part in turn: 1,000 runs, no errors, and both ends bit-identical to the models built directly (analysis 16).

**6. Swapped parts combine.** Taking Optima′'s interventions and natural history together into EMOD′ reproduces Optima′'s Figure 3A shares within 6 points; once refitted, its new infections are consistent with Optima′'s too (what remains: −2.2k, 95% CI −6.3k to +1.8k). The other way, into Optima′, they close "diagnosed, never treated" but leave about 20 points of "on ART" and 25 of "undiagnosed" to the parts not yet swapped: the network, population, seeding and transmission (analysis 33).

**7. Optima′ now has a network.** Optima′ with Optima's mixing as one-off contacts between agents (level 2, built 13 Dec) reproduces Optima′'s average force of infection (level 1) within agent noise: counts within 0.14% on average, Figure 3A shares within 0.25 points, prevalence by group within 0.11 points (100,000 agents, 40 seeds; analysis 34). So the network becomes a swappable part for EMOD′, Optima′ and HIVsim, and the network swap can go through the other model's measured mixing without choosing partnership durations for Optima′.

**8. The infrastructure is on released software.** As of 13 Dec, the repo runs on Starsim 4.0.1 and STIsim 2.0.0 (all tests pass). Optima′ gives bit-identical results to the old pin; EMOD′ the same results within noise (analysis 33).

**9. The network can be swapped, and adds to the effect of the interventions and natural history.** Optima′'s one-off contacts were given EMOD′'s measured mixing in place of its own (acts by population pair and condom use, measured on EMOD′'s own runs; no partnership durations chosen for Optima′).
- Compensated (refitted), adding it to C+H closes 0.70 of the "on ART" gap (C+H alone 0.53) and all of "interrupted" (1.03; C+H alone 0.30), and cuts C+H's "undiagnosed" overshoot from 21 points to 9 (2020).
- Most of the effect is an interaction with C+H: on Optima′'s own cascade the mixing changes little in the shares.
- Uncalibrated (not refitted), EMOD′'s mixing can't sustain Optima′'s epidemic under Optima′'s transmission: EMOD′ has about a tenth of Optima′'s sex-work acts.
- About 10 points remain for partnership structure (EMOD′'s actual network), seeding, transmission and population (analysis 36; `figures/decomp5_network_swap_2020.png`).
- In step 3 (analysis 39), EMOD′'s actual partnership network on Optima′'s people, with C+H and compensated, closes the on-ART gap (1.03) and what remained of undiagnosed (−0.6 points, within noise). However, the refit needs Optima's per-act probability at 3.7–5.7×, and new infections overshoot EMOD′ by about 7k. Uncalibrated, the network alone lets Optima′'s epidemic die away (1.0k new infections in 2020). What remains is seeding, transmission and population (`figures/decomp6_network_step3_2020.png`).
- Seeding and transmission now swap both ways (analysis 37). They move the shares by a few points at most; with every disease slot and EMOD′'s mixing swapped into Optima′ (compensated), on ART closes 0.65 of its gap and diagnosed-never-treated and interrupted close fully. Uncalibrated, swapping T alone breaks the epidemic in both directions (dies out into EMOD′, explodes into Optima′), so only refitted T arms are read. Population (D) is the one slot not yet swapped between EMOD′ and Optima′.
- The refit fits the arms with EMOD′'s mixing worst (score 4.3–5.6 against about 2.0 for Optima′ own; transmission scale 1.3–1.6).

**10. A third model can be swapped in every combination.** Between HIVsim and EMOD′, all 16 subsets of population (D), risk and network (RN), disease (V = S+T+H) and cascade (C) build and run: 768 of 768 runs, no errors, analysis 16's path reproduced step by step. Over all orders (Shapley, 2020, HIVsim → EMOD′), the network carries most of the difference in the Figure 3A shares (undiagnosed −30 points, on ART +22), the cascade carries undiagnosed −16 and interrupted +12, and population moves no share by more than 1.3 points. HIVsim's cascade also swaps with Optima′'s both ways. These results are uncalibrated and use HIVsim's provisional parameters, so they describe differences between these builds, not between the published models (analysis 38; `figures/decomp6_hivsim_emod_shapley_2020.png`).

## Decisions taken (13 Dec)

Recorded in `docs/components.md`: failure on ART belongs to the disease, re-suppression to interventions; where HIVsim lacks a feature the other models have, it's added as an intervention; Optima gets a network from its mixing matrices (level 2), and the network swap goes through the other model's measured mixing; mother-to-child transmission belongs to the disease; outputs use current sex workers and clients; Optima hybrids start in 1990; infectiousness from another model's disease is relative to its own untreated chronic stage; Optima's PMTCT, infant diagnosis and PrEP move into its interventions; Optima′ signed off. Open: where ART's effect sizes sit (disease or intervention; EMOD and HIVsim put them in the intervention, Optima in the disease).

## What's left (January to March)

- Rebuild EMOD′ on the 2023 campaign (the published reference) and recheck its fidelity.
- Complete the core path: population both ways and the network into EMOD′ (seeding, transmission and the network into Optima′ are done: analyses 36, 37, 39); endpoint identity EMOD′ ↔ Optima′; the Shapley decomposition with intervals.
- HIVsim as a third model: its interventions as a table, its reference refit; HIVsim ↔ Optima′.
- The treatment-interruption scenarios (2026–2035) and the intervention ranking.
- Manuscript and submission by 31 March 2027.

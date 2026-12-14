# Meeting brief, 15 Dec 2026: does the idea work?

*Drafted 13 Dec for Robyn from `docs/interim/README.md` and the SUMMARYs of analyses 16–40. Figure numbers refer to the pack in `~/hivsim_meeting_2026-12-15/figures/` (index there). Names as in `docs/naming.md`.*

## Summary

Each step of the method can be carried out, and the share results persist after refitting.

1. **The rebuilds reproduce what they were built from.** EMOD′ matches the EMOD binary within run-to-run noise (2020 medians 0.96–0.99; analysis 04). Optima′ matches our Optima project within 2% every year 2000–2020 except new infections in 2017 and 2020 (2.2%, 2.4%; analysis 23). [fig 03, 04]
2. **A full swap path lands exactly on the other model.** HIVsim → EMOD′: 1,000 of 1,000 runs, both ends with 0 result arrays differing from the models built on their own (analysis 16). [fig 06]
3. **The reference point is settled.** Real EMOD with the 2023 campaign gives the published total (median 32.8k against 30,582 in 2024) and Figure 3A's shares within 2.7 points (analysis 30). [fig 05]
4. **The cascade carries the split in the headline shares.** The cascade (C) carries the split between "diagnosed, never treated" and "on ART" in both directions; with natural history (H) it closes the whole diagnosed-never-treated gap (share closed 0.97 and 1.03; analyses 27, 29). [fig 07, 08]
5. **The share results persist after refitting.** Refitting absorbs about 73% of H's effect on new infections into EMOD′ and 28% into Optima′, but C's share effects stay or grow (analyses 28, 29). [fig 09]
6. **Near-agreement on the total hides large offsetting differences.** EMOD′ and Optima′ nearly agree on the total (gap −3.3k in 2020), but H alone moves new infections by −32k and +39k (Shapley), and infectiousness on ART by 1.5× and 3.5× the gap (analyses 29, 32). [fig 07, 10]
7. **The network is now a swappable part, and it moves the shares.** EMOD′'s measured mixing added to C+H in Optima′ closes 0.70 of the on-ART gap (C+H alone 0.53) and all of "interrupted", compensated (analysis 36). Between HIVsim and EMOD′, all 16 combinations of D, RN, V, C run (768 of 768), and the network carries most of the share difference (Shapley: undiagnosed −30 points, on ART +22; analysis 38). [fig 12, 13]

8. **EMOD′'s actual partnership network also swaps in.** On Optima′'s people, with C+H and compensated, it closes the on-ART gap (1.03; measured mixing 0.70) and what was left of undiagnosed (remains −0.6 points), but the refit needs Optima's per-act probability at about 5×, and new infections overshoot EMOD′ by about 7k (analysis 39). [fig 17]

9. **Seeding (S) and transmission (T) also swap both ways, so the whole disease part can be swapped.** They move the Figure 3A shares by a few points at most; the cascade gap is C+H's. Into Optima′, compensated, C+H+N+S+T closes 0.65 of the on-ART gap and all of diagnosed-never-treated and interrupted. Uncalibrated, the T swap fails first. Optima's T on EMOD′'s network dies out, and EMOD's T on one-off contacts explodes (652k new infections), so only compensated T arms can be read. The explorer now has 47 built combinations (analysis 37).

## Not done, or not yet trustworthy

- **The core path EMOD′ ↔ Optima′ is incomplete.** Seeding and transmission swap both ways (analysis 37) and EMOD′'s partnership network swaps into Optima′ (analysis 39), but population (D) is not swapped in either direction and the network does not yet go into EMOD′ (analysis 37). There is no endpoint identity on this path and no Shapley values over all parts. With C+H and EMOD′'s partnership network, compensated, the shares are within about 2 points of EMOD′ but new infections overshoot it by about 7k (analysis 39).
- **Our ends aren't the published models.** EMOD′ is built on the 2025 campaign, about 25–30% above the published total (rebuild on the 2023 files planned for January; analysis 30). The Optima end is our 2022 project, not MIHPSA's published calibration (13 points more "diagnosed, never treated"; analysis 19).
- **EMOD′'s year-by-year fidelity check used the original input files;** with the two fixes there is only a one-set comparison (analyses 17, 18).
- **H's effect on new infections depends on a provisional unit** (infectiousness relative to each model's own untreated chronic stage; analysis 27, decision 1).
- **The refit has two knobs, and some hybrids fit badly.** Optima′'s cascade on EMOD′'s people can't meet UNAIDS's ART curve at any knobs (analysis 28); the arms with EMOD′'s mixing score 4.3–5.6 against about 2.0 (analysis 36). Uncalibrated, EMOD′'s mixing lets Optima′'s epidemic fade (35k → 4k new infections).
- **HIVsim's parameters are provisional and uncalibrated** (fitted without on-ART mortality); analysis 38's results describe these builds, not the published models.
- **Synthesis′ is a first draft** not checked against Synthesis runs; **TLO (Starsim port)** gives 14,850 HIV deaths at 15+ in 2025 against TLO's published 17,835 (analysis 35). Neither is in the swaps yet.
- **The deaths decomposition has started but isn't finished.** Analysis 42 (branch `deaths-swap`, not merged) has uncalibrated tables; the refit and SUMMARY are pending.
- **Pairing by cell buys almost nothing for EMOD′'s flows** (analyses 14, 27), so intervals on EMOD′ steps are wide; EMOD′'s and Optima′'s positional random number generators aren't CRN-safe (analysis 40).

## Decisions needed

1. **Is the interim claim accepted**, and what is the bar for "reproduces" (within noise in distribution, or draw for draw)?
2. **Units of infectiousness when H is another model's**: keep relative to the untreated chronic stage (analysis 27, decision 1)?
3. **Where ART's effect sizes sit**, disease or interventions (open in `docs/components.md`; in the rebuilds they travel with H today, analysis 33).
4. **The Optima end**: stay with our 2022 project, or ask the Optima team for the calibration MIHPSA published?
5. **EMOD′ on the 2023 campaign** in January (planned), or report the campaign version as a step of its own?
6. **CRN-safe random numbers in EMOD′ and Optima′, and Starsim's newborn fix**: both change every stored run and break the identity tests (analysis 40).
7. **A third refit knob** (timing of Optima's number on ART) for Optima′'s cascade on another epidemic, or accept that limit (analyses 28, 29)?
8. **Priorities to March**: the core path first (S, T, D, partnership network, endpoint identity), or widen to HIVsim, Synthesis′ and the TLO port, and when to finish the deaths decomposition.
9. **Going public**: publishing the docs site, and how to raise the points to clarify with the other models' teams.

## Suggested storyline (12 slides)

| # | Slide | Figure |
|---|---|---|
| 1 | The question: the models disagree on where infections come from and on deaths | 01 (Figure 3A at our ends), 02 (deaths) |
| 2 | The idea: rebuild each model from swappable parts, swap one at a time, attribute | 16 (explorer) or a diagram |
| 3 | Step 1 works: the rebuilds reproduce what they were built from | 03, 04 |
| 4 | The reference point is settled: EMOD's campaign version explained the 35% excess | 05 |
| 5 | Step 2 works: a full path lands exactly on the other model | 06 |
| 6 | The cascade carries the "diagnosed, never treated" vs "on ART" split | 07 |
| 7 | Both ways, and what's left is visible | 08 |
| 8 | Near-agreement on the total hides large offsetting differences | 10 (and 14 for why H) |
| 9 | The share results persist after refitting | 09 |
| 10 | The network swaps, and adds to C+H | 11, 12 |
| 11 | A third model in every combination: the network carries the shares | 13 |
| 12 | What's not done, and the decisions needed | text (this brief); 15 as backup for the cascade |

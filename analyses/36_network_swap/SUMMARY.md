# 36: The network swap into Optima′, through the middle step — summary

**Answer: yes, but only together with C+H.** EMOD′'s measured mixing as one-off contacts (N; level 2, T kept as Optima's):
- On its own, N moves new infections a lot but barely moves the Figure 3A shares.
- Added to C+H, it closes a measurable part of what C+H left. Compensated, 2020:
  - on ART: C+H closed 0.53 of the gap, C+H+N 0.70; what remains falls from 14.9 to 9.6 points;
  - interrupted: from 0.30 to 1.03 (all of it);
  - undiagnosed: C+H's overshoot falls from 21 points to 9;
  - diagnosed never treated stays closed.
- Most of N's effect is an interaction with C+H in the 2×2 Shapley split. So the network's contribution is measurable but can't be attributed apart from C+H.

**Uncalibrated, EMOD′'s mixing doesn't sustain Optima′'s epidemic under Optima's T.** New infections in 2020 fall from 35k to 4k, PLHIV from 1.1M to 0.46M.
- EMOD′'s sex workers and clients have about a tenth of Optima's acts.
- In 2005 Optima has about 30× EMOD′'s unprotected sex-work acts (`outputs/mixing_contrast.txt`).
- Optima's per-act probabilities and its `force` and `inhomo` multipliers were fitted to its own act counts.
- So only the compensated rows support a reading of the shares.

## Method

- **The mixing** (`models/optima/v4/measured_mixing.py`, `emod_mixing.csv.gz`): acts per person-year of each of Optima's 39 populations with each partner population, by EMOD type, plus condom share, by year 1990–2024, per EMOD′ set.
  - Measured on analysis 33's 48 EMOD′ runs with an analyzer that draws no random numbers; labels from `poplabel.emod_label`.
  - Counted per act, as the whole acts EMOD′'s transmission reads (coital rate × dilution, Poisson, forced first act); each act counts once for each side.
  - Condom acts = Σ acts × the edge's condom probability. Denominator: person-years of everyone in the population. Regions and LOW/MEDIUM risk are summed over.
- **Optima′:** `OptimaActs(mixing=table)` uses each calendar year's row in place of Optima's acts and condoms (marital → regular, transitory/informal → casual, commercial → commercial); T is Optima's. Switch: `make_sim(mixing=...)` or the runner option `mixing='emod'` (the cell's set), off by default.
- **Runner:** choices may carry options (non-slot keys), passed on `ctx` and part of the hybrid's name and ID; choices without options keep their names and IDs. The refit's fit keys include every set when a choice has options.
- **Runs:** own, N, CH, CHN on level 2, 100k agents, to 2025, 48 cells (EMOD′ sets 0, 25, 50 × 16 seeds). Compensated: every arm refitted by pair (`beta`, `art_uptake`; 702 design runs). 384 analysis runs, 0 errors.

## Checks

- Labelled acts = 2 × the network's acts, exactly, in every run, year and type.
- Balance between populations: exact.
- Table × person-years reproduces EMOD′'s act totals per set, year and type (largest relative difference 3e-15).
- Noise: about 2% relative SE per (year, pair, type), acts-weighted.
- `tests/test_optima_network.py::test_measured_mixing` passes, and fails on five deliberate breaks (populations swapped, a type mapped to the wrong kind, the year off by one, Optima's condoms left in, a wrong per-step scaling).
- Level 1 and level 2 results hashes unchanged with the switch off.
- EMOD′ reference: a runner-built run equals the measurement run bit for bit.

## Results, 2020

Gap = EMOD′ − Optima′ own; share = paired Δ / gap; "–" where the gap is less than twice its 95% half-width; remains = EMOD′ − C+H+N.

| Quantity | Calibration | Optima′ own | EMOD′ own | Gap | N | C+H | C+H+N | Remains |
|---|---|---|---|---|---|---|---|---|
| New infections | uncal. | 35.2k | 38.1k | +2.9k | −31.3k (–) | +22.1k (–) | −30.9k (–) | +33.8k |
| | comp. | 25.1k | 38.1k | +13.0k | −0.81 | 2.09 | 0.20 | +10.3k (8.6, 12.1) |
| Undiagnosed | uncal. | 40.2 | 34.2 | −6.0 | 0.99 | −2.92 | 0.86 | −0.8 |
| | comp. | 32.0 | 34.2 | +2.2 | +8.8 (–) | +23.2 (–) | +11.2 (–) | −8.9 (−10.4, −7.5) |
| Diagnosed never treated | uncal. | 42.4 | 5.0 | −37.4 | 0.03 | 1.00 | 1.01 | +0.2 |
| | comp. | 45.3 | 5.0 | −40.3 | 0.17 | 1.04 | 0.99 | −0.4 |
| On ART | uncal. | 11.8 | 46.8 | +34.9 | −0.08 | 0.50 | 0.84 | +5.5 |
| | comp. | 14.9 | 46.8 | +31.8 | −0.07 | 0.53 | 0.70 | +9.6 (8.3, 10.8) |
| Interrupted | uncal. | 5.6 | 14.0 | +8.4 | 1.15 | 0.31 | 1.58 | −4.9 |
| | comp. | 7.7 | 14.0 | +6.3 | 0.04 | 0.30 | 1.03 | −0.2 |

Shapley split of C+H+N − own, compensated, 2020 (N / C+H / interaction, 95% intervals in `outputs/shapley.csv`):
- On ART: +1.6 / +20.7 / +7.6
- Undiagnosed: −1.6 / +12.8 / −20.9
- Interrupted: +2.4 / +4.1 / +4.3
- New infections: −17.5k / +20.1k / −13.9k

2024 shows the same pattern: compensated, C+H+N closes 0.72 of the on-ART gap (7.8 points left) and 1.15 of interrupted (`outputs/report.txt`).

Against analysis 33: C+H alone (on level 2) leaves 15–17 points of on ART and −21 to −23 of undiagnosed, as analysis 33 found (~20 and ~25). With N, 9.6 and −8.9 remain.

Figure: `docs/interim/figures/decomp5_network_swap_2020.png` (and 2024), made by `docs/interim/make_network_swap_figure.py`.

## Caveats

- The refit fits the N arms worst (score 4.3–5.6 against about 2.0 for own; mainly prevalence by age). N needs `beta` 1.3–1.4, C+H+N 1.5–1.6. Optima′ own for set 0 ended on its box's edge in `art_uptake`.
- One-off contacts carry no concurrency, no lasting partnerships with an already infected partner, and no regional clustering: that is step 3 (EMOD′'s actual network). About 10 points of on ART and undiagnosed, and about 10k new infections, remain for step 3, seeding, transmission and population.
- `force` and `inhomo` stay in T, now acting on EMOD′'s much smaller sex-work act counts.
- The undiagnosed gap is within noise once compensated, so only Δ and what remains mean anything there.
- Share-of-gap intervals treat the gap as fixed.
- The mixing table covers 1990–2024; the runs stop at the start of 2025.
- Run IDs hash the code in `models/` and `common/`; any later change there means `run.py tables` won't find the stored runs (`raw_results/swaps_a36`, `raw_results/a36_mixing`, not committed).

# Fidelity and swap-path figures for 15 Dec

Made by `docs/interim/make_fidelity_figures.py` (run it from the repo root; it only reads existing outputs). Figures are in `docs/interim/figures/` as PNG and SVG, sized 16:9 for slides.

**Fig 1a: EMOD′ reproduces EMOD within run-to-run noise** (`fig1a_emod_rebuild_over_time`). New infections, people with HIV and number on ART, 1990–2024, for the EMOD binary (10 runs) and EMOD′ (30 runs) on the same 10 parameter sets. The lines are medians and the bands 10–90%. 2020 medians, EMOD′/EMOD: new infections 0.99, PLHIV 0.96, on ART 0.96. Over all 345 target points the median ratios are 0.96–1.003. Source: analysis 04 (`outputs/series.csv.gz`). Caveat: this check uses the original input files, before the two fixes of analysis 17 (the background-mortality setting doubles the population, and people who drop out of ART aren't re-enrolled), so the levels aren't Malawi's. It checks the rebuild, not the model. Counts are agents × 100, not rescaled. PLHIV runs about 3% low overall because node 1's epidemic sometimes fails to start (seeding chance; see the analysis 04 summary).

**Fig 1b: EMOD′ reproduces where EMOD's infections come from** (`fig1b_emod_rebuild_sources`). The four Figure 3A shares of sexual transmissions over 2000–2024, EMOD against EMOD′, 50 runs each (median, 10–90%). 133 of 144 category-years are within 2 SE. Source: analysis 09 (`outputs/shares_coarse.csv.gz`). Caveat: this is also on the original files, so both models lack re-enrolment after ART dropout, and "interrupted" reaches 50% (the published EMOD has 17%). With Daniel's fixes, 2020 shares are 36.7 / 4.4 / 45.0 / 13.9 for the binary (analysis 18, 10 sets × 5 seeds) and 35.6 / 3.4 / 48.1 / 12.9 for EMOD′ (analysis 17, set 0 only). That's close, but it isn't a like-for-like fidelity check: there's no time-series comparison of the fixed binary and fixed EMOD′ on the same sets.

**Fig 1c: Optima′ reproduces our Optima project, as equations and as agents** (`fig1c_optima_rebuild`). Each panel gives the absolute % difference over 2000–2020 for six outputs, with a line at 2%. Left, Optima′ as equations against our Optima run (deterministic, worst year): every output is within 1.7%, except new infections at 2.4%. They pass 2% only in 2017 (2.2%) and 2020 (2.4%), from how Optima holds its cascade shares from 2020, and Optima′ is signed off (components.md, decision 9). Middle, Optima′ as 400k agents against its equations: averages ≤ 0.34%, worst year ≤ 1.6%. Right, the agent modules against Optima′ declared as one agent model (100k agents, 64 seeds each): averages ≤ 0.7%. The worst single years reach 3.3% for infections and 3.9% for deaths, but single agent years have SE ~1% for those flows, so this is mostly noise. Sources: analysis 23 `logs/acceptance_after.log` (the latest acceptance run; analysis 22's log gives the same numbers), analysis 20 `outputs/tables_400000.txt`, and analysis 26 `outputs/by_year_100000.csv`. Caveats: the reference is our Optima Malawi project (2022), not MIHPSA's. The right panel is the default modules arm, which keeps Optima's order (the cascade doesn't see people dying in the step). That ordering puts on ART +0.1% and infections +0.7% above the declared form; with it switched off, everything is within noise.

**Fig 1d: Real EMOD with the 2023 campaign gives the published answer** (`fig1d_emod_2023_campaign`). Left: 2024 new infections at ages 15–64 over all 250 calibrated sets (weighted by copies, 2 seeds each), for three campaigns. With the 2023 files as published the median is 32.8K, and with the mortality fix 30.7K. Both are close to the published 30,582. With the 2025 campaign that EMOD′ is built on, it is 40.9K, and the published total sits at its 4th percentile. Right: Figure 3A shares for 2020 and 2024, published against the 2023 files as published. The largest difference is 2.7 points. Sources: analysis 30 `outputs/{pub,mort}/sets.csv`, `pub/groups.csv` and SUMMARY; analysis 25 `outputs/sets.csv`; `common/fig3a_malawi.csv`. Caveats: the published shares were digitised to ±1–2 points. Run-to-run spread is wide (5–95% of sets 22.8–45.1K). EMOD′ has not been rebuilt on the 2023 files yet (planned for January).

**Fig 2: Figure 3A at our two ends** (`fig2_fig3a_two_ends`). Stacked shares for 2020 and 2024, with new infections at the right of each bar:
- published EMOD;
- real EMOD with the 2023 campaign (analysis 30, `pub`, all 250 sets);
- EMOD′ (analysis 32's own arm: 2025 campaign, Daniel's fixes, 3 sets × 16 seeds);
- Optima′ as agents (analysis 32's own arm);
- our Optima 2022 project (analysis 19, sexual transmissions);
- published Optima.

2020 shares (undiagnosed / diagnosed never treated / on ART / interrupted): published EMOD 38.5 / 3.7 / 40.6 / 17.1, EMOD′ 35.3 / 5.0 / 45.9 / 13.8; published Optima 45.2 / 28.2 / 17.6 / 9.0, Optima′ 41.0 / 41.6 / 12.0 / 5.4. The EMOD end is within ~5 points of the published split. The Optima end isn't: it has ~13 points more "diagnosed, never treated", and in 2024 it misses the published shift to on ART (published 36%, ours 16–17%).

Totals:

| | 2020 | 2024 | Basis |
|---|---|---|---|
| EMOD′ | 38.5K | 38.7K | all ages, agents × 100, not census-rescaled (×1/0.92 would give ~42K) |
| Optima′ | 35.3K | 30.3K | all ages |
| Our Optima (ODE) | 35.4K | 29.2K | all ages |
| Real EMOD, 2023 campaign | 33.4K | 32.8K | 15–64, median of 250 sets |
| Published | Optima ~22K (read by eye from Fig 1A, 15–64) | EMOD 30,582, Optima 8,459 (caption) | |

Caveats:
- **EMOD′ is built on the 2025 campaign**, which gives totals ~25–30% above the published figure (the binary's median 40.9K against 30.6K).
- **Our Optima project isn't the one MIHPSA published.** Its 2024 is a projection with inputs frozen at 2020.
- The published EMOD 2020 total isn't recorded in the repo (the caption gives 2024 only), and the published Optima 2020 total was read by eye from Fig 1A.
- The totals mix age bases, as marked on the figure.

**Fig 3: Swapping EMOD′'s parts into HIVsim lands on EMOD′** (`fig3_swap_path_hivsim_to_emod`). The HIVsim → EMOD′ path of analysis 16 (addendum, EMOD′ with Daniel's two fixes), one part at a time: interventions, then HIV disease, then network and risk, then population. It shows 2020 shares and new infections per step, mean of 200 runs. Both ends are exact: building HHHH and EEEE through the swap runner gives the stand-alone HIVsim and EMOD′ with 0 result arrays differing and the stored yearly table reproduced (seed 1, to 2025; `outputs/identity_fixed.csv`). The steps: HIVsim 72 / 0 / 26 / 1 (25K) → interventions 44 / 5 / 36 / 15 (30K) → HIV disease 66 / 5 / 25 / 5 (69K) → network 38 / 4 / 46 / 12 (28K) → population = EMOD′ 36 / 4 / 47 / 13 (40K). Source: analysis 16, `outputs/means_fixed.csv` (`mean_cond`), `identity_fixed.csv`. Caveats:
- The epidemic takes off in only 72% and 82% of runs at the two middle steps. The shares and totals shown are over runs that took off (the shares are near-identical over all runs, but the totals aren't).
- Tier 1, no refit. HIVsim's parameters are provisional, and EMOD′ is parameter set 0 on the 2025 campaign.
- The identity check is one seed.
- This path goes HIVsim → EMOD′, not EMOD′ ↔ Optima′. That core path has so far swapped only interventions and progression (analyses 24 and 27–29), so no full EMOD′ ↔ Optima′ path with an exact endpoint exists yet.

## Gaps

- **No fixed-EMOD fidelity time series.** There is no direct comparison over time of the fixed EMOD binary and fixed EMOD′ on the same sets. Analysis 17 (EMOD′) has set 0 only, and analysis 18 (binary) has 10 sets with shares and totals only. So figs 1a and 1b use the original-file comparison (analyses 04 and 09).
- **Optima′ against Optima, year by year.** No per-year file covers all outputs; the acceptance logs give each output's worst year, plus new infections by year. Fig 1c uses the worst year. Analysis 19 has sexual new infections by year for both models, if a time series is wanted.
- **Published 2020 totals.** No published 2020 total is recorded for EMOD, and Optima's 2020 value is approximate (read from Fig 1A).
- **Palette check.** The `dataviz` palette validator couldn't be run (no Node.js on this machine). The figures use the skill's documented reference palette unchanged (pre-validated in its order). Three of its colours are below 3:1 contrast on white, so every chart has a legend, and segment values are labelled where they fit.

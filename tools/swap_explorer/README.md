# Swap explorer

A one-page app for picking which model (EMOD′, Optima′, HIVsim, Synthesis′, TLO (Starsim port); names as in `docs/naming.md`) fills each part (D, RN, S, T, H, C) and seeing what the hybrid gives: Figure 3A shares beside the two end models and the published bars, new infections, PLHIV, on ART and HIV deaths with intervals across cells, and the share of the gap closed. Synthesis′ and TLO (Starsim port) have no swaps yet: their own runs can be viewed ("Whole model"), beside the published bars. An "HIV deaths" tab sets each model's HIV deaths beside the PLoS Med 2026 published totals for 2025, and deaths by cascade status at death where recorded. A "Lattice / attribution" tab appears for any set of hybrids that covers every subset of some parts between two models: the hybrids as a lattice (click a box to select it), coloured by an output, and each part's Shapley value for new infections, the four Figure 3A shares and HIV deaths (and deaths by status at death where a table records it), with paired 95% intervals by cell. Scenarios can be saved and compared side by side. Nothing runs live: the page looks up hybrids already run and stored in committed tables.

## Viewing

Open `index.html` in a browser (double-click; no server, no internet). The data is embedded and the charts are plain SVG, with no libraries. The address bar carries the current pick (`#D=emod,...|uncalibrated|2020`), so a view can be shared as a link. Saved scenarios stay in the browser's local storage.

For GitHub Pages, publish `tools/swap_explorer/` (or copy `index.html` anywhere); it's one file of about 600 kB.

## Rebuilding the data

```bash
python tools/swap_explorer/build_data.py                  # reads the committed tables, rewrites the data block in index.html
python tools/swap_explorer/build_data.py --trajectories   # first refreshes data/trajectories.csv from raw_results/swaps_a31, swaps_a32
python tools/swap_explorer/build_data.py --models         # first refreshes data/model_runs.csv from raw_results/synthesis/draws200_quarter (analysis 43) and analysis 35's runs (TLO_RUNS=<dir> if elsewhere)
```

Needs pandas, numpy and scipy (e.g. `conda run -n hp_v4`). The script prints what it read and what it skipped.

| Source | File | What it gives |
|---|---|---|
| Analysis 33 | `analyses/33_release_furthest/outputs/cells.csv` | EMOD′ ↔ Optima′: own, C, H, C+H both ways; uncalibrated and compensated; 48 cells; 2020 and 2024 |
| Analysis 36 | `analyses/36_network_swap/outputs/cells.csv` | Into Optima′ (level 2): own, N (EMOD′'s measured mixing), C+H, C+H+N, and EMOD′'s own runs |
| Analysis 38 | `analyses/38_hivsim_bridges/outputs/cells.csv` | HIVsim ↔ EMOD′: every subset of D, RN, V (S+T+H), C (16 hybrids), with analysis 38's bridges; uncalibrated; 48 cells; 2010, 2020 and 2024 (shown before analysis 16 where both have a hybrid) |
| Analysis 38 (Optima′) | `analyses/38_hivsim_bridges/outputs/cells_optima.csv` | HIVsim ↔ Optima′: both ends (HHHH, OOOO) and the cascade each way (HHHO, OOOH); 16 cells; uncalibrated |
| Analysis 37 | `analyses/37_more_combos/outputs/cells.csv` | S (seeding: the other model's 1990 state) and T (transmission) both ways: into EMOD′ every subset of {C+H, S, T}; into Optima′ (level 2) every subset of {C+H, N, S, T}; uncalibrated and compensated (into EMOD′ compensated is cell set 25 only) |
| Analysis 39 | `analyses/39_step3_network/outputs/cells.csv` | EMOD′'s partnership network (step 3) in Optima′, with C+H; uncalibrated and compensated |
| Analysis 16 | `analyses/16_hivsim_to_emod/outputs/means_fixed.csv` | HIVsim → EMOD′ (fixed) path: C, then V (S+T+H), then RN, then D; means and 95% CIs only (no per-cell table) |
| Figure 3A | `common/fig3a_malawi.csv` | The published shares, 2020 and 2024 |
| Synthesis′ | `data/model_runs.csv` (from `raw_results/synthesis/draws200_quarter`) | Its own runs: the 66 of 600 runs (200 draws × 3 seeds) that pass Synthesis's Malawi windows, with SAS 3321–3323 read as executed (analysis 43, `docs/synthesis/first_run.md`), yearly 1990–2024 per run; drawn (proportional) source shares; HIV deaths by status at death |
| TLO (Starsim port) | `data/model_runs.csv` (from analysis 35's `mihpsa` runs) | Its own runs: 5 seeds, yearly 2010–2025 per run; proportional (mean-field) source shares; HIV deaths 15+ by status at death |
| PLoS Med 2026 | `common/pmed2026_deaths_malawi.csv` | Published HIV deaths in 2025 (EMOD, Optima HIV, HIV Synthesis, TLO) and their split by status at death (Fig 3A, digitised) |
| Trajectories | `data/trajectories.csv` | Yearly mean and 2.5–97.5% across cells for EMOD′, Optima′ and EMOD′ + Optima′'s C (uncalibrated), from the stored runs of analyses 31–32. To be replaced in January by a yearly table for every stored hybrid (`docs/plan.md`, "The explorer in January") |

Whole models without swaps are in `MODEL_RUNS`, apart from `SOURCES`. To add a source, add an entry to `SOURCES` in `build_data.py`: its file, and a function from (direction, arm) to the slot choice. A per-cell table needs the columns of analysis 27's `tables.quantities` (`year`, `cell`, `arm`, the counts and the four shares in %); `direction` and `calibration` are optional. Each source names its two ends, and the share of the gap closed is always computed against them, paired by cell.

**Lattices** are found from the records of each per-cell source, by calibration, with no configuration: anchored at each end model, a record's swap set is the slots (and models) where it differs from the end; the parts are the minimal non-empty swap sets; when there are at least two, they are disjoint, and every union of them is a record, the set is a complete lattice. For each output and year, the Shapley value of each part is computed per cell (the weighted average of its swap's effect over every order of the parts) and given with the 95% t interval over cells, dropping cells where any hybrid's value is missing, as analysis 38 does; they sum to the difference between the ends. A new source with a complete set of hybrids shows up in the Lattice tab by itself. Current lattices: analysis 33 (D+RN+S+T, H, C between EMOD′ and Optima′, both directions together; 8 hybrids, uncalibrated and compensated), analysis 36 (RN, H+C), analysis 38 (D, RN, V, C; 16 hybrids) and analysis 38's Optima′ arms (D+RN+V, C). Analysis 38's 2020 and 2024 Shapley values for new infections and the four shares match its `outputs/shapley.csv` (all 40 values and intervals, to the 4 significant figures stored).

## What's built

47 slot combinations with five models (counting EMOD′'s measured mixing in Optima′ as its own pick), including: every subset of {C+H, S, T} into EMOD′ and of {C+H, N, S, T} into Optima′ (analysis 37); EMOD′'s partnership network in Optima′ (analysis 39); all 16 subsets of D, RN, V and C between HIVsim and EMOD′ (analysis 38) and the cascade swap between HIVsim and Optima′; and the own runs of Synthesis′ and TLO (Starsim port). The rest show as "not built yet", with the reason and the nearest built combinations.

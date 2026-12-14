# Swap explorer

A one-page app for picking which model (EMOD′, Optima′, HIVsim) fills each part (D, RN, S, T, H, C) and seeing what the hybrid gives: Figure 3A shares beside the two end models and the published bars, new infections, PLHIV, on ART and HIV deaths with intervals across cells, and the share of the gap closed. Scenarios can be saved and compared side by side. Nothing runs live: the page looks up hybrids already run and stored in committed tables.

## Viewing

Open `index.html` in a browser (double-click; no server, no internet). The data is embedded and the charts are plain SVG, with no libraries. The address bar carries the current pick (`#D=emod,...|uncalibrated|2020`), so a view can be shared as a link. Saved scenarios stay in the browser's local storage.

For GitHub Pages, publish `tools/swap_explorer/` (or copy `index.html` anywhere); it's one file of about 150 kB.

## Rebuilding the data

```bash
python tools/swap_explorer/build_data.py                  # reads the committed tables, rewrites the data block in index.html
python tools/swap_explorer/build_data.py --trajectories   # first refreshes data/trajectories.csv from raw_results/swaps_a31, swaps_a32
```

Needs pandas, numpy and scipy (e.g. `conda run -n hp_v4`). The script prints what it read and what it skipped.

| Source | File | What it gives |
|---|---|---|
| Analysis 33 | `analyses/33_release_furthest/outputs/cells.csv` | EMOD′ ↔ Optima′: own, C, H, C+H both ways; uncalibrated and compensated; 48 cells; 2020 and 2024 |
| Analysis 36 | `analyses/36_network_swap/outputs/cells.csv` | Into Optima′ (level 2): own, N (EMOD′'s measured mixing), C+H, C+H+N, and EMOD′'s own runs |
| Analysis 37 | `analyses/37_more_combos/outputs/cells.csv` | S (seeding: the other model's 1990 state) and T (transmission) both ways: into EMOD′ every subset of {C+H, S, T}; into Optima′ (level 2) every subset of {C+H, N, S, T}; uncalibrated and compensated (into EMOD′ compensated is cell set 25 only) |
| Analysis 16 | `analyses/16_hivsim_to_emod/outputs/means_fixed.csv` | HIVsim → EMOD′ (fixed) path: C, then V (S+T+H), then RN, then D; means and 95% CIs only (no per-cell table) |
| Figure 3A | `common/fig3a_malawi.csv` | The published shares, 2020 and 2024 |
| Trajectories | `data/trajectories.csv` | Yearly mean and 2.5–97.5% across cells for EMOD′, Optima′ and EMOD′ + Optima′'s C (uncalibrated), from the stored runs of analyses 31–32 |

To add a source, add an entry to `SOURCES` in `build_data.py`: its file, and a function from (direction, arm) to the slot choice. A per-cell table needs the columns of analysis 27's `tables.quantities` (`year`, `cell`, `arm`, the counts and the four shares in %); `direction` and `calibration` are optional. Each source names its two ends, and the share of the gap closed is always computed against them, paired by cell.

## What's built

32 slot combinations (28 also compensated), counting EMOD′'s measured mixing in Optima′ (N) as its own pick; analysis 37 gives every subset of {C+H, S, T} into EMOD′ and of {C+H, N, S, T} into Optima′. The rest show as "not built yet", with the reason and the nearest built combinations. A lattice of the HIVsim ↔ EMOD′ parts (D, RN, V, C) was tried on 13 Dec: only analysis 16's path builds; the other 11 subsets fail for want of bridges (HIVsim's cascade on EMOD′'s disease, HIVsim's disease on EMOD′'s network, EMOD′'s network under HIVsim's disease).

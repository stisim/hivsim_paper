# 30: EMOD with the campaign behind the published results — summary

**Answer: yes. The campaign version explains EMOD's ~35% excess.** With the files as they were at the published runs (MWI_MIHPSA at 87ebf00, November 2023), EMOD gives the published total and Figure 3A's shares:

| 2024, new infections 15–64 (all 250 sets, weighted) | Median | 5–95% | Sets ≤ 30,582 |
|---|---|---|---|
| Analysis 25: 2025 campaign, both of Daniel's fixes | 40,900 | 30,700–60,100 | 4% |
| **`pub`: 2023 files as published** | **32,800** | 22,800–45,100 | 42% |
| `mort`: 2023 files with the mortality fix | 30,700 | 21,200–46,100 | 49% |
| Published (Figure 3 caption) | 30,582 | | |

Figure 3A shares (all 250, weighted), percentage points:

| | Undiagnosed | Diagnosed never treated | On ART | Interrupted |
|---|---|---|---|---|
| 2020 `pub` / `mort` / published | 35.8 / 36.1 / 38.5 | 4.2 / 4.2 / 3.7 | 42.0 / 41.9 / 40.6 | 17.9 / 17.8 / 17.1 |
| 2024 `pub` / `mort` / published | 30.5 / 31.5 / 32.6 | 2.6 / 2.4 / 2.1 | 46.9 / 46.0 / 45.5 | 20.0 / 20.1 / 19.8 |

The largest share difference is 2.7 points (`pub`) and 2.4 (`mort`).

- The published 30,582 is close to the median of the 250 sets under either arm. No selection of sets is needed, and the counting question left open by analysis 25 (men and women averaged rather than added) doesn't arise: adding them gives the published number.
- The mortality fix (`mort`) lowers the total by about 2k and brings it closer. With it, the total no longer correlates with fit to EMOD's targets (Spearman −0.11, against −0.48 for `pub`).
- Run-to-run spread is wide: 5–95% of single runs covers about 21k–46k in both arms.

## What this means for the analysis

- **The EMOD end is reproduced:** the binary with the published files gives the published Figure 3A, total and shares.
- **EMOD′ is built on the 2025 campaign** (with Daniel's fixes), so EMOD′ is "EMOD with a later campaign", about 25–30% above the published total. For the decomposition, either EMOD′ is rebuilt on the 2023 files (inputs through `run_emod.to_v237`, the condensed cascade re-extracted from these runs, then the fidelity check of analyses 05–06 and 17 rerun), or the campaign version is reported as a step of its own. A rebuild seems right, and is planned for January.
- Analysis 25's finding stands for the 2025 campaign: none of the 250 sets gives the published total with it.

## Runs

- 129 distinct sets × seeds 1–2 per arm (258 runs each, to 2025, 150 cores), all completed (`logs/launch_*.log`). Outputs in `raw_results/emod/a30_{pub,mort}` (not committed).
- The chain's reduction failed at first (no scipy in the `emod` environment). It was rerun on 13 Dec in `hp_rc3`, after a fix to `run.py` (create `outputs/ARM` with its parents).
- Tables: `outputs/{pub,mort}/summary.txt`, `groups.csv`, `sets.csv`; figures `figures/total_vs_fit_{pub,mort}.{png,svg}`.

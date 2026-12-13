# 36: The network swap into Optima′, through the middle step

**Question:** Into Optima′, the furthest hybrid so far (C+H, EMOD′'s interventions and natural history; analysis 33) left about 20 points of the "on ART" share and 25 of "undiagnosed" to the parts not yet swappable. The network is the first of those that can now be swapped (Optima′ has a network part, level 2, analysis 34). Does swapping it, through the middle step agreed in `docs/components.md` (decision 3), move Optima′ toward EMOD′ by a measurable, attributable amount?

**The middle step.** One-off contacts (level 2, `OptimaActs`), but each act count comes from EMOD′'s mixing instead of Optima's. No partnership durations are chosen for Optima. T stays Optima's, with condom efficacy in T.
- **EMOD′'s mixing** (`models/optima/v4/measured_mixing.py`, table `emod_mixing.csv.gz`): coital acts per person-year of each Optima population with each partner population, by EMOD's relationship type, and the share of those acts with a condom, by calendar year 1990–2024.
  - Measured on EMOD′'s own runs in analysis 33's 48 cells (sets 0, 25, 50 × 16 seeds), with an analyzer that draws no random numbers (`run.py measure`).
  - Agents are labelled with `poplabel.emod_label` (sex, 5-year age band, current sex work by EMOD's Risk HIGH).
  - Counted per act, from the acts EMOD′'s transmission reads each step (Poisson at the type's coital rate × the dilution factor, first act forced). Each act counts once for each side, since each person's acts are their own. Condom acts are Σ acts × the edge's condom probability.
  - Per set; the N arms use the cell's EMOD′ set.
- **Mapping:** MARITAL to regular, TRANSITORY and INFORMAL to casual, COMMERCIAL to commercial. The kind is a label; Optima's per-act probability depends on the sexes, and condom use is per row.

**Checks of the mixing** (`run.py mixing`, `outputs/mixing_checks.txt`):
1. Every act on EMOD′'s network is labelled (labelled acts = 2 × the network's acts, each run, year, type).
2. The measured acts balance between populations.
3. The stored table × person-years reproduces EMOD′'s act totals per set, year and type.
4. Noise: run-to-run SE of the rates.
5. The test `tests/test_optima_network.py::test_measured_mixing`: in Optima′ with the table, realised acts per person-year by pair (and condom use) equal the table's. It fails on deliberately broken versions.

**Arms** (Optima′, level 2, paired by cell as analysis 33; 100,000 agents, 1990–2025, uncalibrated):
- `own`: Optima's mixing.
- `N`: EMOD′'s mixing.
- `CH`: EMOD′'s C and H (analysis 33's furthest hybrid, now on level 2).
- `CHN`: both.
- Reference: EMOD′'s own runs in the same cells (the measurement runs; their outputs are EMOD′'s own runs, built as the runner builds them).

**Measured** (`run.py tables`), 2020 and 2024: new infections and the four Figure 3A shares (undiagnosed, diagnosed never treated, on ART, interrupted).
- Each arm − own, paired by cell, 95% t interval, and as a share of the gap (EMOD′ − Optima′ own).
- What remains after C+H+N: EMOD′ − CHN.
- The 2×2 Shapley split of CHN − own between N and C+H, with the interaction, all paired by cell with intervals.
- Compared with analysis 33: C+H into Optima′ left ~20 points of "on ART" and ~25 of "undiagnosed".

**Expectations, written before the runs.** EMOD′'s sex workers and clients have far fewer acts than Optima's (about 150 against 1,000 a year for FSW; 94 against 450 for clients), and EMOD′'s condom use is lower in the general population after 2000 for older adults, higher for the young. If the shares are carried by concentration in sex work, N should move "undiagnosed" (acute and early infections concentrated in sex work). One-off contacts cannot carry partnership structure: concurrency, long partnerships with an already infected partner, and regional clustering in EMOD′'s three nodes are step 3 (EMOD′'s actual network), not this step.

    python run.py measure CORES        # EMOD′'s own runs with the mixing analyzer (raw_results/a36_mixing)
    python run.py mixing               # the table and its checks
    python run.py smoke ARM STOP       # one arm, cell p0_s1
    python run.py runs CORES [SEEDS]   # the four arms (raw_results/swaps_a36)
    python run.py tables               # outputs/

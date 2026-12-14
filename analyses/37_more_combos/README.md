# 37: More of the swap lattice between EMOD′ and Optima′

**Question.** Which further subsets of the slots {D, RN/N, S, T, H, C} can be swapped between EMOD′ and Optima′ now, both ways, and what do they give, uncalibrated and compensated, at analysis 33/36's cells? Built so far: own, C, H and C+H both ways (analysis 33); into Optima′ on level 2, N (EMOD′'s measured mixing) and C+H+N (analysis 36). The next planned step is seeding (S) and transmission (T), which complete the disease swap (`docs/components.md`, order of work 6); population (D) is last.

## 1. Feasibility, by slot and direction (13 Dec)

"Into EMOD′" is Optima′'s slot on EMOD′'s other slots; "into Optima′" is EMOD′'s slot on Optima′'s (level 2: Optima's acts as one-off contacts).

| Slot | Into EMOD′ | Into Optima′ | Missing adapter, and cost |
|---|---|---|---|
| C (interventions) | Built (analyses 24, 27, 33) | Built (27, 33, 36) | – |
| H (natural history, ART biology) | Built (27, 33) | Built (27, 33, 36) | – |
| S (seeding) | **Built here**: Optima's 1990 state placed on EMOD′'s people at 1990.0 by Optima population (`OptimaS(year=, labeller=)`); EMOD's seeding off, its traditional circumcision kept by D | **Built here**: EMOD′'s state at the end of 1989 by Optima population, CD4 band and place, measured on EMOD′'s own runs (`measured_state.py`), placed by Optima's S | Was missing: a dated, labelled `OptimaS`, and a measurement of EMOD′'s 1990 state. Small (hours) |
| T (transmission) | **Built here**: Optima's per-act transmission (level 2's `OptimaNetT`) over EMOD′'s network, both ways on each discordant edge (`st_on_emod.OptimaTOnEmod`); EMOD's mother-to-child transmission stays with its D | **Built here**, level 2 only: EmodT over Optima′'s one-off contacts, one way (`st_on_optima.EmodTOnActs`); EMOD's STI flag drawn from EMOD′'s measured prevalence by population; Optima's mother-to-child transmission stays with its D | Was missing: both adapters. Small (hours). At level 1 there are no acts for EMOD's T to read, so no T swap there |
| N (mixing, one-off contacts) | Not built: Optima's acts as one-off contacts on EMOD′'s people, keeping EMOD's R (Risk HIGH as sex work) | Built (36): EMOD′'s measured mixing | Into EMOD′: `OptimaActs` labelling EMOD′'s people (`poplabel.emod_label`, as `OptimaTOnEmod` already does) and EmodTOnActs on EMOD′'s ages and births. EMOD′'s cascade reads debut from its network (`EmodHost.post_debut`, `debuts`), which needs a replacement. Medium (about a day) |
| RN (the network itself, with risk) | Not built: Optima has no partnership network to give (its level 3 isn't built) | In progress elsewhere (step 3: EMOD′'s actual network in Optima′) | Into EMOD′ needs Optima's level 3 (durations, concurrency: new assumptions, not inherited) or N above. Large |
| D (population) | Not built | Not built | Into EMOD′: Optima's 39 populations with forcing, starting in 1990, under EMOD′'s network (which needs histories since 1960: the `EmodNetworkAt`/`EmodRiskAt`/`EmodPeople` warm-up bridges, written for HIVsim's D, would need Optima's fixed-in-band ages and population moves). Into Optima′: EMOD′'s demography from 1960.5 with Optima's populations as labels, Optima's risk transitions on EMOD′'s people, and Optima's N and T on them. Large (days each); planned last |

So S and T are now swappable both ways (T into Optima′ on level 2 only), and with C and H the whole disease part swaps.

## 2. What was built (fix at source, in the factories)

- `models/optima/v4/modules.py`: `OptimaS(shares=, year=, labeller=)`; defaults unchanged.
- `models/optima/v4/st_on_emod.py`: `OptimaTOnEmod` (Optima's T over EMOD′'s network). `components.py`: `make_T` and `make_S` on EMOD′'s D.
- `models/optima/v4/measured_state.py` and `emod_state_1990.csv`: EMOD′'s 1990 state (and STI flag share) on Optima's populations, 48 runs.
- `models/emod/v4/st_on_optima.py`: `EmodTOnActs` (EmodT over Optima′'s one-off contacts). `components.py`: `make_T`, `make_S` on Optima′'s D; `make_D` keeps traditional circumcision (EmodS without seeding) when S is another model's. `hiv.py`: `EmodT.age_years()` (no change to EMOD′).
- Runner: no change. Tests: `tests/test_st_swap.py`, and `common/swaps/tests/test_runner.py::test_emod_trivial_swap_st`.

## 3. Runs

The arms are subsets of units, each swapped from the other model: into EMOD′, {CH, S, T} (8 arms: a 2×2×2 lattice); into Optima′ (level 2), {CH, N, S, T} (16 arms: 2×2×2×2). CH is C and H together (as analyses 33 and 36). Own, CH (into EMOD′) and own, N, CH, CHN (into Optima′) were run before; they are rerun here (EMOD′: all cells; Optima′: a pilot of 3 cells) and checked identical cell by cell (`run.py check`).

- Cells: EMOD′ sets 0, 25, 50 × 16 seeds (48, paired; analysis 33's). Optima′ 100,000 agents. To 2025.
- Compensated: each arm's `beta` and `art_uptake` refitted by pair (`common/swaps/refit.py`), as analysis 36.
- Store `raw_results/swaps_a37` (not committed). ≤ 24 cores.

```
python run.py measure 24; python run.py state          # EMOD′'s 1990 state
python run.py pilot 24; python run.py check            # every arm, 3 cells; identity with analyses 33 and 36
python run.py runs emod 24; python run.py runs optima 24 S,T,ST,...
python run.py refit emod 24 [ARMS]; python run.py comp emod 24 [ARMS]   # and optima
python run.py tables                                    # outputs/cells.csv (the swap explorer's format), shapley.csv, report.txt
```

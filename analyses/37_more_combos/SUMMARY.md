# 37: More of the swap lattice between EMOD′ and Optima′ — summary

**Answer: seeding (S) and transmission (T) now swap both ways, so with C and H the whole disease part swaps.** T into Optima′ works on level 2 only (one-off contacts). The swap explorer goes from 14 built combinations to 32, 28 of them also compensated. Still not built: N into EMOD′ (medium, about a day), RN into EMOD′ (needs Optima's level 3; large), and D both ways (large, days each). RN into Optima′ is analysis 39. The feasibility table is in `README.md` §1.

**The cascade gap is C+H's.** S and T move the Figure 3A shares by a few points at most. In both directions they mainly change epidemic size, and the refit absorbs much of that.

## What S and T add, compensated, 2020
Shares are undiagnosed / diagnosed never treated / on ART / interrupted, in %.

**Into Optima′** (48 cells). With every disease slot plus EMOD′'s mixing swapped in (CHNST), the result is close to C+H+N (analysis 36):

| Arm | New infections | Shares |
|---|---|---|
| Optima′ own | 25.1k | 32.0 / 45.3 / 14.9 / 7.7 |
| C+H+N | 27.7k | 43.2 / 5.4 / 37.2 / 14.2 |
| CHNST | 26.2k | 44.4 / 5.3 / 35.7 / 14.6 |
| EMOD′ own | 38.1k | 34.2 / 5.0 / 46.8 / 14.0 |

- Against Optima′ own, CHNST closes 0.99 of diagnosed never treated, 0.65 of on ART (C+H+N: 0.70), 1.08 of interrupted, and 0.08 of new infections. Undiagnosed overshoots by 10 points.
- Shapley split (CH, N, S, T), shares: CH gives on ART +24.4 and diagnosed never treated −42.9; S gives −1.3 on ART and about 0 on the rest; T gives −2.5 on ART and +7.9 on diagnosed never treated.
- Shapley split, new infections: N −60.7k; T +70.1k, but that comes from the T arms without N, whose refit can't bring them down (see caveats).

**Into EMOD′** (set 25 only, 16 cells):

| Arm | New infections | Shares |
|---|---|---|
| EMOD′ own | 39.0k | 31.0 / 4.6 / 49.6 / 14.8 |
| CH | 33.6k | 28.0 / 50.2 / 12.9 / 8.8 |
| CHST | 17.7k | 42.4 / 36.7 / 13.4 / 7.6 |
| Optima′ own, 48 cells | 25.1k | 32.0 / 45.3 / 14.9 / 7.7 |

C+H still carries the cascade gap: in the Shapley split CH gives on ART −37.1 and diagnosed never treated +37.2, while S gives +3.6 on ART and T −2.7. T accounts for most of the drop in new infections (T −10.2k, CH −9.3k, S −1.9k).

## Uncalibrated, the T swap is what breaks first
- Optima's T on EMOD′'s network dies out: T, CHT and ST took off in 0 of 48 cells.
- EMOD's T on Optima's one-off contacts explodes: 652k new infections in 2020 and about 55% prevalence. Each one-off contact is a fresh partner, so nothing saturates, and EMOD's per-act probabilities (with the ×5.5 STI multiplier) were set for repeated acts within partnerships. With EMOD′'s mixing (NT) it is still 497k.
- Only the compensated rows support reading the shares for T arms.

## Method
- **S into EMOD′:** Optima's 1990 state is placed on EMOD′'s people at 1990.0, by Optima population (`OptimaS(year=, labeller=emod_label)`). EMOD's seeding is off; its traditional circumcision is kept.
- **S into Optima′:** EMOD′'s state at the end of 1989, measured on its own 48 runs by Optima population × Optima's 38 states (`models/optima/v4/measured_state.py`, `emod_state_1990.csv`), placed by Optima's S. EMOD′ in 1990 has 1.9% prevalence, all undiagnosed, against Optima's 4.2%; its MSM are empty.
- **T into EMOD′:** `OptimaTOnEmod` (`models/optima/v4/st_on_emod.py`) runs Optima's per-act transmission over EMOD′'s network edges, both ways. EMOD's mother-to-child transmission stays with its D.
- **T into Optima′:** `EmodTOnActs` (`models/emod/v4/st_on_optima.py`) runs EmodT over Optima′'s one-off contacts, one way, one act per edge. EMOD's STI flag is drawn once per person at 15+, from EMOD′'s measured share for their population.
- **Runs:** EMOD′ sets 0, 25, 50 × 16 seeds; 100k agents for Optima′. Into EMOD′, 8 arms (every subset of {CH, S, T}); into Optima′, 16 (every subset of {CH, N, S, T}). Uncalibrated 360 + 540 runs; compensated (refit of `beta` and `art_uptake` by pair) 384 + 192 + 384 runs; 0 errors.
- **Identity:** into EMOD′, own and CH equal analysis 33 on all 48 cells. Into Optima′, own, N, CH and CHN equal analysis 36 on 3 pilot cells (`outputs/prior_check.txt`) and are taken from analysis 36's cells and fits.

## Checks
- `tests/test_st_swap.py` (5 tests), each failing on a deliberate break: Optima's T reading one way only; EMOD's T reading both ways; STI flag never drawn; states shifted; S placed a year late; shares misordered.
- `common/swaps/tests/test_runner.py::test_emod_trivial_swap_st`: S and T from EMOD′'s alias equal EMOD′ exactly; it fails when EMOD′'s own-seeding guard is removed.

## Caveats
- **S is the 1990 state, so it carries the other model's 1980s.** Into Optima′, EMOD′'s smaller, younger 1990 epidemic gives −10.7k new infections uncalibrated and +2.5k compensated.
- **Refit bounds bind for T arms.**
  - Into EMOD′, the T fits sit at `beta` about 4, the upper bound. Arm T failed to fit in sets 0 and 50 (every design run died out, NaN score), so compensated into EMOD′ uses set 25 only, for every arm, to keep the lattice paired.
  - Into Optima′, T, ST, CHT and CHST without N stay at `beta` = 1/4, the lower bound, and remain far above the targets (scores 19–160, against 8–16 for the arms with N). Their compensated rows (e.g. T: 246k new infections) are not fits, and they drive T's +70k Shapley value for new infections. The arms with N fit well.
- Into Optima′, EMOD's STI flag is drawn by population, not linked to sex work within a population. Optima's T ignores per-person PrEP. EMOD′ has no MSM, so S into Optima′ seeds none.
- T into Optima′ exists on level 2 only (level 1 has no acts for EMOD's T to read).

## Files
- `outputs/cells.csv` (explorer format; source `a37`), `outputs/shapley.csv`, `outputs/report.txt`, `outputs/fits_emod.json`, `outputs/fits_optima.json`, `outputs/state_checks.txt`, `outputs/prior_check.txt`.
- Runs: `raw_results/swaps_a37`, `raw_results/a37_state` (not committed).

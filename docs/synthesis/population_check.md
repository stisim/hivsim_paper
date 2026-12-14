# Synthesis′ population: build notes and checks without HIV

*13 Dec 2026, branch `synth-pop`. Code: `models/synthesis/v4/population.py` (`SynthPop`, `SynthConception`), `components.py` (`make_sim`), `check_population.py` (the numbers below, 5 seeds), `test_population.py`. Target: `hiv_synthesis_MLW21Jan25.sas` (MLW); its line numbers are in the module's docstring.*

## Design

- **People under 15 don't exist yet.** The cohort (100,000, ages −75 to 65 from Malawi's `inc` table) is drawn when `SynthPop` is made. The sim starts with those aged 15+ (6,919 of 100,000 at seed 1), and each later one is added with `people.grow()` in the step in which they reach 15. Synthesis does nothing to under-15s except age them (no deaths, MLW 3366 `goto xx55`), so this is equivalent, and no other module or Starsim result needs an "active" flag. `make_sim` sets `n_agents` to `SynthPop.n_start`.
- **Ages:** Synthesis adds 0.25 at the top of every step, the first included, so agents start at the drawn age + 0.25 and Starsim's end-of-step ageing does the rest. Entrants are exactly 15.
- **Pregnancy runs after the networks**, since it reads this step's `newp` and `ep` (Synthesis computes partners before pregnancy in the same step). Starsim's loop has no slot for a demographics step after networks, so `SynthConception`, an intervention placed first among the interventions, calls `SynthPop.step_pregnancy()`. The states stay on SynthPop as the contract says.
- **Other-cause deaths** use MLW21Jan25's constant table. Each module with a `rel_death_other(uids)` method multiplies it (HIV's multipliers; the cascade could give PrEP's). Non-HIV TB, CVD and COVID are kept as competing deaths, because the table has had them removed (× 0.93, × 0.97/0.90).

## Findings from the target code (MLW21Jan25 differs from `core`)

1. **The other-cause table has no calendar trend in MLW21Jan25.** It is SA 1997 throughout (12777-12809, 13201-13233). Core's linear 1989 → GBD 2019 version (core 13721-13800) isn't in the Malawi file. So there's no 1989 interpolation or backward extrapolation to do for the target. Core's version is there as `ac_table='core'`, and it barely changes the 15+ trajectory (relative to 2022.5: 0.354, 0.495, 0.679 in 1990, 2000, 2010, against 0.366, 0.510, 0.692).
2. **The HIV-positive table has no × 0.93** (non-HIV TB applies only to HIV-negatives). SynthPop applies the TB factor only to people who are not `hiv.infected`.
3. **`prob_stop_breastfeeding_yr2` is not assigned a value in the files we have.** Line 199 samples into `_yr1` a second time, so `_yr1` ∈ {0.07, 0.13, 0.20} and `_yr2` is missing. As we read it, nobody stops in year 2, and everyone still breastfeeding stops at 2 years. Followed here. To clarify with UCL: is `_yr2` set elsewhere, or is line 199 meant to sample `_yr2`?
4. **With 2 or more new partners, our reading gives pregnancy one draw fewer than the number of partners:** the extra-partner loop starts at partner 2 and the single-partner clause needs `newp = 1` (4484-4496). Followed here. To clarify with UCL: is this by design?
5. **The fertility × 1.75 doesn't apply to Malawi.** It is tied to `inc_cat = 1`; Malawi sets `inc_cat = 5` (956-958).
6. **About 1.5% of the cohort is dropped at the start** (ages below −74, 1473-1476). The cohort is 98.5k, not 100k.
7. **For SBP ≥ 180 the slow-down doesn't apply in our reading:** that branch reads `abp`, which we don't find assigned (3206). Followed here. To clarify with UCL: is `abp` set elsewhere, or is another variable intended?
8. **A woman can conceive again 5 steps after conceiving**, i.e. 2 steps after the birth. The start date is cleared after the conception check (4557), and the step right after a birth is blocked (4482).

## Checks (no HIV, stub partners)

**15+ population against WPP Malawi** (`models/hivsim/malawi/data/malawi_population.csv`), each relative to 2022.5, the year Synthesis's Malawi outputs are scaled to (`sf` = 11.85M / modelled 15+):

| year | model 15+ (agents) | model rel. | WPP rel. | model % women | WPP % women | model 50+ % | WPP 50+ % |
|---|---|---|---|---|---|---|---|
| 1984.5 | 7,195 | 0.292 | 0.348 (1985) | 50.2 | 52.4 | 20.0 | 19.7 |
| 1990.5 | 9,030 | 0.367 | 0.436 | 50.6 | 52.5 | 19.4 | 19.5 |
| 2000.5 | 12,563 | 0.510 | 0.510 | 50.9 | 52.2 | 18.3 | 17.9 |
| 2010.5 | 17,033 | 0.691 | 0.668 | 51.1 | 52.4 | 17.1 | 16.4 |
| 2020.5 | 23,304 | 0.946 | 0.930 | 51.2 | 52.1 | 16.6 | 14.2 |
| 2024.5 | 26,096 | 1.059 | 1.075 | 51.2 | 52.0 | 17.4 | 14.0 |

- From 2000 on, growth without HIV matches WPP's growth with HIV. Once HIV deaths are added, the 15+ population will grow more slowly than WPP's unless the `inc` table already allows for them. Check this when SynthHIV is in.
- Before 2000 the model is below WPP. WPP's 1985-1993 figures include the Mozambican refugees, and the cohort's starting pyramid has a different shape (next bullet).
- **The 1984 pyramid has almost nobody over 65** (1.2% against WPP's 6.9%) and too many at 55-64 (13.2% against 7.7%). The cohort's top band, 55-65, carries more weight than 45-55 (`inc14` 0.00979 > `inc13` 0.00821), which looks like the over-65s were folded into it. By 2000 the age distribution is within about 1.5 points of WPP in every band.
- Men are over-represented by about 1 point: sex is 50/50 at entry and only mortality differs. Synthesis has no sex ratio in its `inc` table either.
- Other-cause rates (the table × 0.93, per 1,000 a year) against WPP's non-AIDS rates (`malawi_deaths.csv`):
  - at 15-24 they sit between WPP's 2000 and 2020 values (men aged 17: 1.9 against 3.2 and 1.7);
  - at 30-64 they are close to 2000 and above 2020 (men aged 32: 7.0 against 6.3 and 4.0);
  - at 70+ they are well below both (men aged 72: 46 against 72 and 65), which CVD deaths only partly make up.

**Pregnancy per woman-year at risk** (not pregnant, not blocked), 1995-2024:

| | 15-19 | 20-24 | 25-29 | 30-34 | 35-39 | 40-44 | 45-49 |
|---|---|---|---|---|---|---|---|
| all women (stub: `ep` with probability 0.6, `newp` Poisson 0.05) | 0.336 | 0.326 | 0.300 | 0.261 | 0.107 | 0.080 | 0.017 |
| `ep` = 1, `newp` = 0 | 0.626 | 0.621 | 0.561 | 0.476 | 0.176 | 0.127 | 0.027 |
| … not low-risk, wanting more, < 10 children | 0.677 | 0.674 | 0.641 | 0.640 | 0.327 | 0.318 | 0.067 |
| expected for that row (base × age factor per step) | 0.678 | 0.677 | 0.644 | 0.639 | 0.328 | 0.322 | 0.065 |
| WPP ASFR 2000 (births per woman, for context) | 0.157 | 0.273 | 0.253 | 0.215 | 0.158 | 0.096 | 0.036 |

- The formula is reproduced: the last two rows agree.
- With a long-term partner, conception is fast (about 0.6 per woman-year at risk under 35). Women with a long-term partner from 15 reach 10 children by their late 30s; that cap and "wants no more" halve the rate at 35-44.
- What the population produces therefore depends on `ep` prevalence by age from the real network. The stub's flat 60% gives about 0.18-0.20 births per woman 15-49 a year, close to WPP's level but with a different age shape (too high at 15-19). Recheck with SynthPartners.

## Open

- Anti-hypertensive treatment isn't modelled, so blood pressure, and CVD deaths with it, run slightly high late on. Also left out: the toxicity terms (`c_neph`, `c_lac`) and the dolutegravir/TAF multipliers, which are for the disease to give through `rel_death_other`.
- HIV deaths and other-cause deaths compete through `request_death` in the same step. Synthesis takes HIV deaths first. The total probability of dying is the same; only the attribution within a step differs.
- Non-HIV TB events (`non_hiv_tb`) are drawn at the end of the step, as in Synthesis. If the cascade's symptom-driven testing reads them, check whether Synthesis reads this step's or the previous step's value.
- Pregnancy, MTCT and ANC: `mothers` (births this step) and `new_pregnant` are exposed. ANC attendance (`anc`, decided at conception) is left to the cascade.

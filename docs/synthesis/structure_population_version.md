# HIV Synthesis inventory: structure, population, version, other conditions

*13 Dec 2026, for `docs/synthesis_scoping.md`. Code: github.com/UCL/hiv-modelling. Line numbers refer to `hiv_synthesis.sas` on `core` at 1252894c unless another file is named; other branches are read with `git show origin/<branch>:<file>`. Read, not run.*

## Three findings that change the plan

1. **Core can't produce Figure 3A.**
   - Core outputs only whether the source was diagnosed and whether they were ever on ART (`s_inf_diag`, `s_inf_naive`; 15934–15942, 19075). That gives undiagnosed and diagnosed-never-treated, but not on ART vs interrupted.
   - The split is on branch **`Deaths-cascade`**, in blocks marked `*LBMApr24`:
     - files `Malawi/hiv_synthesis_mlw12Jun24.sas` (block 7237–7530), `mlw18Jul24`, `MLW04Dec24`, `MLW21Jan25`, `MLW27Feb25`;
     - they give `I_undiag`, `I_diag_naive`, `I_onart`, `I_offart`, summed as `s_I_*` (MLW27Feb25 8096–8100, 19454);
     - `create_wide_file_malawi_27Feb25.sas` turns them into `n_I_undiag = s_I_undiag*sf*4` etc. (1257–1735).
2. **Sources aren't real individuals.** When someone is infected, the source's VL group and resistance are drawn first. Then diagnosed, ever on ART and on vs off ART are drawn from the previous step's population proportions, by VL group (6) × resistance (2) (`t_prop_vlg*_rm*_diag/naive`, core 8119–8155; `t_p_onart` etc. in the `Deaths-cascade` code).
   - The long-term partner is virtual, its state stored on the person (`epdiag_tm1`, `epart_tm1`). Even there "the ep's naive status is not tracked" (8148–8154).
   - In the `Deaths-cascade` code, a long-term partner known to be on ART is still split at random between on and off ART (MLW27Feb25 ~8050–8060).
   - So the "network" is like Optima′'s level 2 plus a stored virtual partner, not EMOD's partner agents.
3. **The population is a closed cohort, and births add nobody.** 100,000 people are created at the start with ages from −76 to +65 (1499–1597); those with negative ages enter at 15. Pregnancies and births exist only for MTCT, ANC testing and costs. Children are never agents, and infected children are only counted (`birth_with_inf_child`, ~13690).

## 1. Program structure

**Time step: 3 months** (2471, 2474, 22976–22993). Sim `dt = 0.25`. S.
- `ts1m` comments offer a 1-month version, commented out.
- In SAS a `* …` comment runs to the next semicolon, so `* change this line to:` swallows the statement on the next line (2402–2403, 2472–2475). Any translation, automatic or not, must parse SAS comments correctly.

**Driver** (22976–23011). S.
- `%run_update_r1` calls `%update_r1` once per quarter, from `caldate1` to `year_interv − 0.25` (core 2026; Malawi files 2024).
- The state is saved, then options 0 and 1 run 50 more years each. Data sets r1/r2 alternate.
- For Malawi to 2024–25, only the first stretch matters.

**Each quarter** (sections 3A–7, 2374–22946): one DATA step pass, **one row per person**. M.
- 3A updates all rows; 3B from 3518 only people aged 15+ (under-15s `goto xx55`).
- 3_HIV (7571–14057): people with HIV.
- Deaths in the uninfected: 13695–14054. The loop ends at `xx55:` (14059).
- Section 4 (14070; a second `do until` at 14087): indicators.
- Section 5 (18990): running `s_x + x` sums over people alive aged 15+ (19007).
- Section 6 (20382): reads the totals from row `serial_no = &population`.
- Section 7 (21860–21869): appends them to the output (`cum_l`) and merges them back onto every row.
- **Everything between people goes through last quarter's totals merged onto each row (a one-step lag):** partner prevalence and VL mix, the balancing of partnerships between the sexes, and the source proportions. A Starsim version must reproduce the lag to match.

**People** (1377–1384, 1389–2339): one row per person, a few hundred variables. M.
- Person-level draws here: sex, MSM, sexual-risk propensities, `low_preg_risk`, `hard_reach`, HBV/HCV (1932–1936), blood-pressure risk (1979–1981).
- A sliding calendar array `caldate{8}` (2382); `caldate{t}` becomes missing at death.
- **The dead stay in the data set**, and their age keeps rising.

**Initialisation** (1389–2339). S–M.
- Ages from the `inc` tables; Malawi uses `inc1–14` (1544–1559) over 11 bands, −76 to +65 (1599–1616).
- Parity of women 15+ (1621–1650), starting partner numbers, sex work.
- Seeding at `startyr`: people with `newp` ≥ `newp_seed` (7) (7560).
- **Malawi starts in 1984 (`caldate1`), but `startyr` stays 1989.25** (139); neither Malawi parameter file overrides it.

**Population size:** `%let population = 100000` (12). The `fixed_seed` copy uses 7,000. Every agent has weight 1.

**Parameter draws** (125–1186). M (volume).
- **Each run is one draw from the prior:** about 222 macro draws (66 `%sample`, 156 `%sample_uniform`, both discrete) plus about 15 continuous `rand()` draws (e.g. `prob_pregnancy_base` U(0.06, 0.11) at 179; `eprate` lognormal at 210; betas at 525–527).
- Blocks: demography 155, pregnancy 168, sex 194, MSM 241, PWID 253, transmission 263, progression 293, testing 350, cascade/ART 409, sex workers 648, programmes 712–971, adherence 972, hypertension/CVD 1009–1156, non-HIV TB 1158. Country adjustments 1173–1182.
- The sampled values are written to the output (keep list, e.g. 23063, 23071).

**Malawi overrides** (`Malawi_parameters.sas`). S.
- `country = 'Malawi'`, `caldate1` = 1984.
- Testing: start 2005, `test_targeting`, `an_lin_incr_test` (resampled), plateau 2019.
- Progression: `fold_decr_hivdeath` = 0.15, `fx` = 0.85.
- Cascade: `prob_loss_at_diag` = 0.05, `reg_option_104` = 1, `rate_ch_art_init_str_9` = 0.1, `rate_int_choice` = 0.003.
- Circumcision: `circ_inc_rate` = 0.001, `prob_birth_circ` = 0.2. PrEP strategy from {1, 3}.
- **Core HEAD never includes the file:** only SA and Zim includes appear, both commented out (1165–1167). The Malawi run files include it (~913).
- Other Malawi switches are inline: fertility ×1.75 (1179), age tables (1544, 1599), rejection (21809–21816).
- The `Deaths-cascade` copy `Malawi/malawi_parameters.sas` also sets `inc_cat` = 5.

**Calibration** (21808–21816): **rejection, by aborting the run** (`abort abend`). S. A run is rejected if:
- prevalence at 15–49 is outside 0.08–0.19 in 1998.5 and 1999.5, 0.07–0.20 in 2004.5, or 0.07–0.13 in 2016.5, or
- `p_vl1000` < 0.75 in 2020.

The rules are reapplied after the fact in `create_wide_file_malawi_27Feb25.sas` (24–29), which lists accepted run IDs. It is close to history matching with fixed windows; there's no likelihood.

**Random numbers:** `rand()` with **no seed** (SAS seeds from the clock), so runs can't be reproduced. `run` = round(U × 1e9) is only a label.
- `hiv_synthesis_fixed_seed.sas` (Nov 2026) adds `call streaminit` (`_hiv_seed` = 12345, a per-step offset) at 7,000 people.
- There's one sequential stream: removing any module shifts every later draw. Only distributional checks against UCL's runs are possible.

**Outputs** (23049–24054). S.
- `a.&tmpfilename&dataset_id`: one row per quarter per option, about 3,309 `s_` sums (alive 15+, plus those who died this step), plus the run's parameters.
- Post-processing (`create_wide_file*.sas`) scales by `sf` = 10M/`s_alive` (2023) in core (line 19). **Malawi uses `sf` = 20.4M × 0.581 / `s_alive` at 2022.5** (cwf_27Feb25 585).
- Annual values are quarterly averages per year (`proc means … where y ≤ cald < y+1`, 2105), × 4 for flows.

**Source of infection** (core 15934–15942; `Deaths-cascade` as above). M.
- Core: `inf_primary`, `inf_vlsupp`, `inf_newp`, `inf_ep`, `inf_diag`, `inf_naive`, for those in primary infection.
- `Deaths-cascade`: `I_undiag`, `I_diag_naive`, `I_onart`, `I_offart`, with sub-splits (< 6 months on ART, not suppressed, first vs later interruption).
- Computed inside the disease's infection step.

## 2. Population and demography

**Ages and entry** (1456–1616; docx Table S1). Population: a "cohort entry at 15" module (inflow from a table), not `ss.Births`. No equivalent elsewhere. S to build; M to make swappable.
- A fixed entry schedule. Growth comes from the starting age distribution, chosen so that without HIV the pyramid matches data.
- Only age is updated below 15. There's no child mortality, so entry at 15 is already net of it. Ageing is +0.25 a year per step (2474).
- **Fertility and AIDS deaths don't affect the number of later 15-year-olds.**

**Age range** (3518–3525, 19007): adults 15+, no upper limit (bands to 85+). Sexual behaviour only at 15–64. S.

**Other-cause deaths, HIV-negative** (13695–13856). Population. Like EMOD's table, with a PrEP adjustment. S.
- Annual rate by sex and 5-year band: linear from 1989 values (SA 1997 based) to GBD 2019, then constant.
- ×0.93 to remove non-HIV TB; ×0.90 or ×0.97 at older ages to remove CVD.
- × `fold_change_ac_death_rate_m/w` (= 1, 312); × `rr_mort_tdf_prep` after more than 5 years of oral PrEP (deaths read an intervention).
- Probability per step 1 − exp(−0.25·rate). Before 1989 (Malawi from 1984) the formula extrapolates backwards.

**Same, HIV-positive** (~13160–13190): the same table inside the HIV section (`dcause = 2`). Order: HIV death first, then other causes. S.

**COVID** (13202–13210 HIV+, 13826–13844): 20% infected 2020.25–2021.75; age-specific death risk × `cov_death_risk_mult` {1, 2, 3} (989). The testing/PrEP/ART disruption switches (996, 3000, 5203, 9192) default to off (testing checked: 0). S.

**Pregnancy** (3199–3222, 4648–4729). Population (pregnancy), **with no newborn agent**. M.
- Needs a condomless partner.
- Per quarter: `prob_pregnancy_base` × age factor (2, 1.9, 1, 0.2, 0 for 15–24 … 55–64) for a long-term partner, × `fold_tr_newp` per short-term partner (each partner draws again, 4660).
- ÷5 once the woman wants no more children (0.005 per quarter from age 25 to 54); 0 at 10+ children; 5% never pregnant.
- Lasts 0.75 years. No time trend; no HIV effect on fertility.
- Coupled to the network (partner state); ANC testing and PMTCT read `pregnant`. In EMOD and HIVsim, pregnancies create babies.

**Breastfeeding** (168–189, 4731–4743). S.
- Starts at birth. Quarterly stopping, drawn per run: year 1 {0.01, 0.02, 0.05}, year 2 {0.07, 0.13, 0.20}; stops by 2 years.
- Feeds breastfeeding MTCT and the `plw` flag (pregnant or breastfeeding).

**Migration:** none. Short-term migration appears only as a partner-VL adjustment in 20% of runs (`external_exp_factor`, 221–224).

**Scaling** (cwf 583–586): 11.85M people 15+ in 2022.5 / modelled 15+.

## 3. The version behind the MIHPSA Malawi results

- **Not** 331db107 (May 2023: Zimbabwe changes), and **not** d94b2bdf / 9142b44a (2024: adding and removing future-scenario options; no effect to 2024).
- **Not** branch `MIHPSA-Malawi`: `hiv_synthesis_malawi_mihpsa_options_a…m` (Aug 2024), `control_malawi` (Apr 2025), PEPFAR files, `MW_parameters_MW_calibration_20thNov23.sas`. That is the policy-options work, with no on/off-ART source variables.
- **Most likely: branch `Deaths-cascade`** (by the paper's first author). Its Malawi files are mid-2024 core snapshots with the April 2024 source code: `mlw12Jun24` (a0b60c61), `mlw18Jul24` (bf2a4097), `MLW04Dec24`, `MLW21Jan25`, `MLW27Feb25` (65dc1147), with `create_wide_file_malawi_27Feb25.sas` (Mar 2025).
  - Guess: June/July 2024 for the first submission, Feb 2025 for revisions or the PLoS Med deaths paper. **Not confirmed.**
  - `MLW21Jan25`'s header says the Malawi age categories were missing before: the age distribution changed between versions.
  - `mlw24Jun24`, in the copy on the public branch, contains unresolved merge markers (Malawi vs SA include); we used MLW21Jan25 instead. To clarify with UCL: which file produced the published Malawi runs?
  - Zimbabwe has a `*_Figshare.sas` copy, so code may be deposited on Figshare.
- **Ask UCL for:**
  - the file and commit behind the published Malawi Figure 3A, with its parameter include;
  - the accepted runs' output data sets (e.g. `malawi_27Feb25`, `mlw_27feb25`, sas7bdat or CSV): every sampled parameter, the quarterly `s_*` sums and `s_I_*`;
  - the accepted run IDs, and how many runs were tried;
  - ideally, a few fixed-seed runs (`hiv_synthesis_fixed_seed.sas`) at the Malawi settings, with summaries at 100k people.
- **Running it:**
  - There's no Python port.
  - `tests/test_sas_code.py` is a static check only: each `%sample` has matching value and probability lists, and probabilities sum to 1.
  - `hiv_synthesis_reworked.sas` (Oct–Nov 2026) is an I/O-optimised SAS version: random calls and formulas preserved, with no scientific changes (per its header). `compare_output_with_reworked.sas` checks the two against each other exactly.
  - **SAS OnDemand for Academics** (free, in the browser) should run it: base SAS DATA steps, macros, `%sysfunc`. Expect slow runs and storage limits (guess: hours per 100k run). A smaller `&population` is the practical route.
  - **Altair SLC (WPS)** runs most base SAS, but `abort abend`, `call streaminit` and `rand('beta')` are untested, and licensing is unclear.

## 4. Other conditions modelled alongside HIV

**Hypertension and CVD** (params 1009–1156; blood pressure 3240–3460; events 13216–13345 HIV+, 13858–13966 HIV−). S to drop; L to port.
- HIV raises CVD risk: `risk_cvd_hiv` = 1.2 to the power 1, 2 or 4 by VL ≥ 1000 and CD4 < 500 (13239–13294).
- The only effect back on HIV is competing deaths (`dcause` = 4). It shares the `hard_reach` testing propensity (2300). Integrated visits affect cost only (`integration` = 0, 1102).
- No flag: setting `base_ihd_risk` and `base_cva_risk` to 0 removes the deaths but still consumes random draws.

**Non-HIV TB** (1158–1161, 13970–13993): competing death in HIV-negatives (`dcause` = 5). Off with `non_hiv_tb_risk` = 0. S.

**HIV-related TB, cryptococcal meningitis, SBI, other ADC, WHO3:** throughout 3_HIV; part of the disease (see `natural_history.md`).

**HBV/HCV liver death** (1932–1936, 13059–13067): extra death in HIV+ (3% HBV, 2% HCV). Off by setting prevalences to 0. S.

**ART toxicity, DTG neural-tube and other birth effects, TDF kidney/bone on PrEP** (`c_tox` etc.; 4668–4674; ~13832). Toxicity drives switching (interventions); PrEP raises other-cause death. Mostly parameters. M (with interventions).

**Costs, DALYs, utilities** (1240–1360, ~13600–13700, 17372): no effect on epidemiology; can be ignored.

Cancer, diabetes and kidney disease are negligible (cancer appears once, in a comment).

## Mapping to the parts

- **Population:** a new cohort-entry module, pregnancy without births, and other-cause deaths from a table. No counterpart in EMOD′, Optima′ or HIVsim. Swapping it changes how growth is driven (fixed entry schedule vs fertility).
- **Decision 4 (MTCT in the disease, over a mother–child link)** has no child agent to link to. The disease would count infant infections without agents, or Synthesis′ would get babies it doesn't have.
- **Network:** short-term partners as one-off draws from population totals; the long-term partner as a virtual partner on the person. Closest to Optima′'s level 2, with the one-step lag on totals.
- **Measurement:** the Figure 3A categories are assigned by chance from population proportions at infection. A Starsim network would trace sources exactly. For equivalence, Synthesis′ needs a proportional-attribution analyzer alongside true tracing, and the gap between the two is a result.

## Risks

1. **Figure 3A needs non-core code** (`Deaths-cascade`), with points to clarify with the Synthesis team:
   - the reset at mlw12Jun24 6686, mlw18Jul24 6652 and MLW27Feb25 7208 reads `undiag_newp=0`, where our reading expected `I_undiag_newp=0`. To clarify: is `I_undiag_newp` reset elsewhere?
   - the over-6-months long-term-partner draw uses `t_p_onart_lt6m_nvs` (MLW27Feb25 8076; sub-categories only). To clarify: is the < 6 months share intended there?
   - a long-term partner recorded as on ART (`epart_tm1`) is still split at random between on and off ART. To clarify: is this by design?
   - the `s_I_*` sums aren't limited to `primary = 1` (19239, 19454). Whether flags from earlier steps carry over depends on whether the block is inside `if caldate{t}=infection` (7307), which our reading couldn't settle. To clarify: which applies?

   We would want these answered before taking 22,689 and the shares as the target.
2. **The version isn't confirmed:** several Malawi files, one with merge-conflict markers; the Malawi age distribution fixed in Jan 2025; seeding in 1989.25 though the run starts in 1984.
3. **No exact check possible:** no SAS here, unseeded random numbers, prior-plus-rejection. Validation compares distributions against UCL's accepted runs.
4. **Population:** the closed cohort (no births; entry independent of AIDS deaths) and pregnancy that needs a partner don't fit Starsim's population part or decision 4 without new modules.
5. **The one-step lag and fixed order:** HIV deaths before other causes; sums include those dying this step. A different ordering or lag would bias incidence systematically.
6. **Scale:** about 24k lines, about 240 run-level draws, about 3,300 output sums. Hypertension/CVD is about 1,000 lines with little HIV effect: drop it and keep it as competing mortality (costing only exact random-number matching).
7. **SAS comment rules** (`*…;` runs to the next semicolon): some lines that look live are commented out (the `ts1m` lines). Any automatic or AI-assisted translation must handle this.

# HIV Synthesis inventory: interventions (the cascade)

*13 Dec 2026, for `docs/synthesis_scoping.md`. Code: github.com/UCL/hiv-modelling, `core` at 1252894c, `hiv_synthesis.sas` (line refs) and `Malawi_parameters.sas` (`MW:`). Read, not run. Time step 3 months: every "rate" is a probability per quarter.*

## Caveats

- **Version:** HEAD has edits from Feb 2026 on. The run behind Bansi-Matharu et al. 2025 may differ.
- **How the Malawi file is included is unclear:** only the SA and Zimbabwe `%include` lines exist, both commented out (1164–1167). `MW:` overrides:
  - testing: start 2005, `test_targeting`, `an_lin_incr_test`, plateau in 2019;
  - `prob_loss_at_diag` = 0.05;
  - `rate_ch_art_init_str_9` = 0.1;
  - `rate_int_choice` = 0.003;
  - `circ_inc_rate` = 0.001, `prob_birth_circ` = 0.2;
  - `prep_any_strategy` ∈ {1, 3}.
- `reg_option_104` is sampled (414) and set by `MW:`, but nothing reads it.
- Most cascade parameters are sampled per run. A Synthesis cascade table would be per parameter set, like EMOD's sets.

## 1. What drives ART numbers

**Individual-level rates, as in EMOD. There's no target or forcing of the number on ART.**
- The only fitting is rejection. For Malawi, a run is aborted if:
  - prevalence at ages 15–49 is outside windows in 1998.5, 1999.5, 2004.5 and 2016.5, or
  - the share with VL < 1000 in 2020 is below 0.75 (21809–21816).
- The older `keep_going_*` filters are commented out (22880–22940).
- The number on ART comes out of: testing → loss at diagnosis → loss before ART and return → eligibility and `pr_art_init` → interruption, loss and restart.

## 2. Mechanisms

Part: interventions unless stated. Difficulty S/M/L.

**Testing**

**General testing (from 2010.5 for Malawi).** M.
- Starts at `date_start_testing` + 5.5, i.e. 2010.5 with `MW:`'s 2005 (gate 4927; rates 2983–2996; test 4936–4977).
- First-test (`rate_1sttest`) and repeat-test (`rate_reptest`) probabilities rise linearly by `an_lin_incr_test` (`MW:` 0.002–0.01 per year) to 2019. They are ×1.5 for women and ×0.8 from 2022.
- Repeat tests need at least a year since the last (`max_freq_testing`).
- Targeting: the draw is divided by `test_targeting` (1–1.5) if the person had new partners since their last test, and multiplied by it otherwise. Targeting ×1.5 from 2022.
- Only the undiagnosed (`registd` ≠ 1) are tested; HIV-negative people too.
- `hard_reach` people never test this way: 5–20% of women, plus 0–10% more of men (158–162, 2299). Cf. EMOD's "never in the loop".
- Couplings: the network (new partners); per-person test history from before infection.

**Symptom-triggered testing (from 2005).** M.
- Triggers: WHO4/ADC, new TB, WHO3 (8710–8728), from the disease.
- Starting rates 0.10 / 0.10 / 0.05 per quarter, each × `incr_test_rate_sympt` (1.05–1.25) per quarter 2005–2015, capped at 0.9 / 0.8 / 0.7 (2964–2967).
- Non-HIV symptoms (`rate_non_hiv_symptoms` 0.01) lead to testing for everyone (4451–4466); so does non-HIV TB (2968–2977).
- The strongest coupling to natural history: the disease must emit ADC, TB and WHO3 events.

**ANC testing (from 2005).** S–M.
- ANC attendance rises by `rate_anc_inc` (0.005–0.10) per quarter 2005–2015, then stays fixed (3024–3028). Drawn once per pregnancy (4686).
- Tests: trimester 1 with probability 0.5; trimester 2 with `prob_test_2ndtrim` (0.7–1); delivery 0.1. Postpartum retest 0.95 for women tested in the last 3 quarters (4690–4718).
- Needs pregnancy timing by quarter from the population part.

**Other testing.** S each.
- Self-testing from 2018: `rate_self_test` 0.01–0.10, targeted; a positive is confirmed with probability 0.8 × sensitivity 0.93 (4887–4915). It may matter for diagnosis in 2018–25.
- Sex workers in the SW programme test every 6 months (4928–4932).
- VMMC comes with a test (3159–3166).
- PrEP-related testing (4983–5160).

**Before ART**

**Linkage and loss at diagnosis.** S.
- No linkage delay: the newly diagnosed are in care (`visit` = 1) the same quarter.
- A share are lost at diagnosis, `prob_loss_at_diag` (`MW:` 0.05):
  - beta(5,95) if diagnosed with ADC or TB, beta(15,85) with WHO3;
  - higher for SW, MSM and PWID;
  - ×1.5 for several new partners if a flag is on (8743–8806; primary infection 8244–8249).

**Loss before ART.** S.
- `rate_lost` 0.20 / 0.35 / 0.50 per quarter, for everyone off ART and not lost (8829–8834). That includes interrupted people still in care.
- ×1.5 if average adherence (`adhav`) is 0.5–0.8; ×2 if below 0.5.

**Return to care.** S–M.
- `rate_return` from 0.05 / 0.10 / 0.30 / 0.60 per quarter, /2 or /3 for lower adherence (8836–8870).
- An ADC event returns the person with `prob_return_adc` (0.7–0.9).
- Pregnancy returns them with certainty once their policy is B+ (strategies 3, 9, 10; 8882–8884).
- `return_interventions_off` (default 0; added for MIHPSA Malawi) can divide return by 5.

**Starting ART**

**Eligibility and initiation.** M.
- **Policy per person, adopted gradually** (`art_initiation_strategy`, 2695–2722):
  - TB or WHO4 before 2008;
  - from 2008: CD4 < 200 or WHO4, with 6-monthly CD4, adopted at 0.4/quarter;
  - from 2011.5: CD4 < 350 + B+, adopted at `MW:` 0.1;
  - from 2014: CD4 < 500 + B+, at 0.4;
  - from 2016.5: everyone diagnosed, at 0.4.
- **Measured CD4, not true CD4:** measured with probability 0.85 a quarter, error SD 1.7 on the √CD4 scale, any of the last 3 values counts (8953–8963, 8992–9058).
- **Initiation:**
  - strategies 1–5: `pr_art_init` (0.5–1/quarter); the draw is halved for WHO4 or recent TB, and quartered for pregnant women under strategy 3;
  - CD4-eligible people under strategies 6, 9 and 10, and pregnant women under B+, start at once.
- ART available from 2004 (`art_intro_date`).
- Couplings: CD4, WHO4, TB.

**Stopping and restarting ART**

**Interruption by choice.** M.
- Base `rate_int_choice`, `MW:` 0.003 per quarter (9147–9182). Multipliers:
  - adherence: 1.5 × `incr_rate_int_low_adh` (1, 2 or 5) at 0.5–0.8, twice that below 0.5;
  - toxicity: `rr_int_tox` (1.5–10);
  - pregnancy: /100;
  - ≥1 year on ART: /2;
  - sex workers: `sw_higher_int`.
- After interrupting, a share `prob_lost_art` (0.5–0.9, ×1.5/×2 by adherence) are also lost from care; the rest stay in care off ART (9235–9241).
- Some interruptions go unnoticed by the clinic (`clinic_not_aw_int_frac` 0.1–0.9): a VL test then declares failure, since the clinic doesn't know the person stopped.

**Supply interruption.** S. 0.003 per quarter; resumes with 0.8 per quarter (9184–9190, 9262–9265).

**Restart.** S–M.
- In care off ART: `rate_restart` 0.8–0.95 per quarter (9248–9260). ×10 after a VL alert, ×3 with WHO3, ×5 with ADC, ×3 if pregnant; certain on return from loss.
- The person restarts the last regimen, with that year's substitutions (9266–9292).

**Monitoring, switching, regimens**

**VL monitoring and its consequences.** L.
- **Before 2016.25: clinical monitoring** (strategy 1). WHO3 (diagnosed with probability 0.5) or WHO4 (0.8) after a year on first line counts as failure (12757, 12907).
- **From 2016.25: strategy 150, dried blood spot** (2724–2735; 11795–11845):
  - tests at 6 and 12 months, then yearly;
  - each indicated test is done with `prob_vl_meas_done`: 0 / 0.1 / 0.7 / 1, drawn with probabilities 0.05 / 0.3 / 0.5 / 0.15;
  - with measurement error.
- **VL > 1000 sets an alert** (`date_v_alert`):
  - with probability `adh_effect_of_meas_alert` (0.2–0.8), adherence becomes 0.9, for 6 months, or permanently for a share `prop_v_alert_perm` 0.3–0.7 (2196–2204, 9932–9938);
  - restart ×10.
- **A confirmed second VL > 1000** (3–12 months later) sets failure; switch to second line with `pr_switch_line` (0.1–0.75/quarter) (9381–9393).
- Without VL tests, CD4 monitoring (strategy 8) from 2016.5 in half of runs.

**Regimens by year.** L with Synthesis's disease; S if collapsed to arms.
- First line (9348–9372):
  - before 2010.5: ZDV/3TC/EFV;
  - 2010.5: TDF/3TC/EFV;
  - 2019.5: TLD (`reg_option` 120);
  - 2021: everyone to TLD whatever their VL (`reg_option` 125; 2789–2791, 9481–9546).
- People on ZDV who haven't failed move to TDF in 2010.5–12.5.
- Second line: ZDV/3TC + LPV or ATV (9671–9790); PIs → DRV from 2024.5.
- Switches for toxicity only if `switch_for_tox` = 1 (20% of runs; 9590).
- **Suppression isn't chosen at the start:** it comes from adherence × regimen × resistance in the disease.

**PMTCT.** S, coupled to the disease.
- `prob_pmtct` rises at 0.2 a year from 2004 (3031). It is used only for single-dose NVP (≤ 2010.5) or dual NVP (2010.5–12.5) for ANC attenders not on ART. Its only effect is NNRTI resistance (0.35 / 0.045) (9061–9081).
- Mother-to-child transmission falls only through the mother's VL (11108–11134 at birth, 11135–11155 in breastfeeding), and B+.
- No PMTCT efficacy parameter. It's unclear whether infected children become agents or are only counted.

**VMMC.** S.
- Probability per quarter by age band, rising linearly from 2008 at `circ_inc_rate` (`MW:` 0.001), × `rel_incr_circ_post_2013` (0.8–7) from 2013; frozen 2019–23; a new age pattern after 2023 (3039–3071).
- Each VMMC comes with an HIV test: HIV+ men are tested, not circumcised. Men just tested are circumcised with probability 0.05.
- Birth circumcision `MW:` 0.2 (3118–3131, 3152–3172).
- Hard-to-reach men are excluded.

**SW programme (from 2010, in 90% of runs).** M.
- Engagement and disengagement rates.
- Effects: 6-monthly testing, lower interruption, lower loss at diagnosis, higher adherence, PrEP willingness (2826–2898).

**Oral PrEP (from 2018.25).** M; S as coverage.
- `MW:` strategy 1 or 3: FSW and/or women 15–24 (4765–4884).
- Eligibility by behaviour and partner state: new partners; a partner diagnosed but not on ART; or a partner with HIV at random.
- Willingness from a preference threshold (2610–2635).
- Uptake: on testing, 0.05–0.1, scaled up over 4 years (2543–2547); or testing in order to start PrEP (0.05–0.15).
- Stopping 0.05–0.3 per quarter. Efficacy 0.90–0.95 × adherence.
- Malawi uptake to 2024 was small: a coverage row is probably enough.

**Off for 1984–2025** (dates 3000/2100 or flags 0):
- CAB/LEN PrEP, dapivirine ring, LEN/CAB treatment (`lencab_available` = 0);
- population-wide TLD;
- COVID disruptions;
- `year_interv` options;
- point-of-care VL;
- the condom programme;
- post-2025 VL monitoring.

## 3. As a condensed cascade table?

**Mostly, as rate rows (Optima's form) acting per agent (EMOD's form), with these extensions:**
1. **Places:**
   - Optima's places lack "off ART but in care" (interrupted but not lost; supply interruptions).
   - Synthesis has no "diagnosed, not in care" place: lost at diagnosis goes straight to lost.
   - Synthesis's "lost" mixes never-on-ART and after-ART people, and Figure 3A needs that split.
   - Proposed: undiagnosed, in care (never on ART), lost (never on ART), on ART, off ART in care, lost (after ART).
2. **A per-person trait as a group column: adherence band** (≥ 0.8, 0.5–0.8, < 0.5). It sets loss, return and interruption, and the disease uses it for VL and resistance. **The key extension:** the same trait drives non-suppression and dropout, which correlates the on-ART and interrupted shares of Figure 3A.
3. **State modifiers on rows** (multiplier columns): toxicity, ≥ 1 year on ART, pregnant, SW, SW programme, new partners last period, recent ADC/WHO3.
4. **Testing rows keep per-person history:**
   - first vs repeat probability;
   - minimum interval;
   - targeting by new partners since the last test (the host must expose a network count);
   - a hard-to-reach share by sex.

   EMOD's per-person loop is closer than Optima's single `hivtest` rate.
5. **Eligibility:**
   - a policy-adoption rate per person per guideline;
   - measured CD4 (probability measured, error, last 3 values);
   - an immediate vs `pr_art_init` flag per guideline.
6. **A new monitoring pathway:**
   - inputs: VL schedule, probability done, error, threshold, confirmation;
   - consequences: an adherence change (written into the disease), a restart multiplier, a switch probability;
   - clinical monitoring on WHO3/4.

   Optima's `regainvs` is only a crude analogue.
7. **Regimen rows** (first line by year, transitions, second line) and `start_art(uids, regimen)` instead of `arm`.
   - Synthesis has no `p_suppressive`.
   - Synthesis's C on another disease needs a regimen + adherence → arm mapping; another C on Synthesis's disease needs arm → adherence.
   - This is on decision 2's boundary.
8. **PMTCT:** efficacy 0, plus a resistance side effect (a host call). Decision 4 already puts MTCT in the disease.
9. **VMMC:** rate rows tied to testing (the table has numbers by group as flows), or numbers read from Synthesis's runs.
10. **Order and time step:** one quarter can chain test → loss at diagnosis → loss/return → start ART. At Starsim's dt these become sequential; convert with −ln(1 − p)/0.25 and check against the source.

## 4. Couplings with natural history

- **Adherence:** the `adhav` trait and per-period `adh`, built from pill burden, NNRTI half-life, toxicity, TB/ADC, age and sex, SW (9927–10031).
- **Symptom events:** ADC, TB, WHO3 (testing, return, restart, clinical failure).
- **Disease states:**
  - true VL (VL tests);
  - CD4 (measured CD4);
  - resistance (NVP for PMTCT; NNRTI resistance off ART; second-line choice);
  - toxicity (interruption, switching).
- **The network:** partner states, for PrEP.

## 5. Risks

1. **Adherence spans both parts.** The cascade and the disease share it, and VL alerts write into it. Swapping interventions without it breaks the link between non-suppression and dropout. The main design question: who owns adherence (alongside decision 2).
2. **No `p_suppressive`.** Suppression on ART comes from adherence, resistance and regimen over time (ZDV/TDF/EFV → TLD). Swapping interventions with EMOD′, Optima′ or HIVsim needs an agreed regimen ↔ arm mapping.
3. **Symptom-triggered testing and return** need disease events the other diseases don't emit in the same form (EMOD has WHO stages; Optima only CD4 < 200).
4. **Testing depends on network history** (new partners since the last test, before infection): a hidden interventions–network coupling.
5. **Version and parameter uncertainty:**
   - general testing starts only in 2010.5 as written;
   - the Malawi include path is unclear;
   - HEAD may differ from the 2025 run;
   - many parameters are per-run draws (e.g. `rate_return` 0.05–0.6, `prob_vl_meas_done` 0–1), and runs were selected by rejection.

   Get the MIHPSA Malawi version and the selected parameter sets.
6. **Policy is per person and diffuses**, and a quarter chains several steps. Both need explicit rows and order rules, or timing drifts from Synthesis's.

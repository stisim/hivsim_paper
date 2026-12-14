# The treatment cascade, side by side: EMOD′, Optima′, HIVsim, Synthesis′, TLO (Starsim port)

*For the review meeting, 15 Dec 2026. Robyn's four questions, answered for each model from its code, and measured the same way in EMOD′, Optima′ and HIVsim (plus Synthesis′, our first-draft translation, and the TLO port from its parameters). Names as in `docs/naming.md`. Malawi, 2005–2024.*

**Which version of each model.**
- **EMOD′** is the default build: the condensed cascade (`common/cascade/cascade.py`) with set 0/25/50's table (`common/cascade/tables/malawi_emod_set000_params.csv`), on the 20251215 campaign with Daniel's two fixes (`models/emod/v4/components.py` `FIXES`). `reenrol` (re-enrolment after ART dropout) makes `p_restart` 1. EMOD's own campaign logic (`emod_cascade.py`, interpreted; `compile_campaign.py`, compiled) agrees with the condensed cascade within run-to-run noise (analysis 06).
- **Optima′** is Optima's cascade as a table (`common/cascade/tables/malawi_optima_params.csv`, analysis 23), run on agents by `common/cascade/pathways.py` `TableCascade` (`models/optima/v4/components.py`).
- **HIVsim** is STIsim 2.0.0's `sti.HIVTest`, `sti.ANCTest` and `sti.ART` as configured in `models/hivsim/malawi/malawi.py` `make_testing` and `models/hivsim/components.py` `make_art`, with the provisional parameter set (`models/hivsim/reference/pars.json`: general testing from 2009.1, men 1.96× women).
- **Synthesis′** is the branch `synth-explore` (`models/synthesis/v4/synth_cascade.py`, from `hiv_synthesis_MLW21Jan25.sas`).
- **TLO port** (TLO (Starsim port)) is Cliff Kerr's Starsim port of TLO's 2026 master (`~/ext/TLOmodel/src/tlo/methods/hiv.py`), as run in analysis 35 (`tlo-explore`).

## The grid (for a slide)

| | EMOD′ | Optima′ | HIVsim | Synthesis′ | TLO port |
|---|---|---|---|---|---|
| **1. Who tests** | Everyone past debut can enter a yearly testing loop; tests at symptoms (before AIDS death), at ANC, and for infants | Rates per year by population (sex × age, FSW, clients) and year; a higher rate with AIDS | General testing from 2009 (men 2× women); CD4 < 200 testing; ANC from 2004 | Rates per quarter from 2010.5 (women ×1.5, targeted by partners); symptoms and ANC from 2005 | A yearly random test at the national rate × 0.75, same by sex; AIDS symptoms; ANC 0.95 |
| **2. Who starts ART, when** | Rules: immediate ART from 2006–07, or staging by CD4/WHO stage, then a 1–120-day delay; losses at staging and pre-ART | **A number on ART each year (data)**, filled from those in care, lowest CD4 first until 2018; linkage to care is slow | **A number on ART each year (data)**, filled from the diagnosed, lowest CD4 over care-seeking; it exceeds the diagnosed, so all start at once | Into care at diagnosis; starts when the guideline (adopted at each person's pace) makes them eligible, by measured CD4 | A single chance of starting at each positive test: 0.42 (2010) to 0.96 (2024); retry only at the next test |
| **3. Who is suppressed** | Arm drawn at each start: 63–89% suppressive by sex and age; kept for the episode | 63% suppressed at start; 2%/yr fail until 2020; viral-load monitoring re-suppresses; held from 2020 | All start suppressed; then the share is forced to data (91% to 2016, 97% by 2020) by adherence rank | Viral load each quarter from drugs active × time on regimen × adherence; resistance; VL tests from 2016, switch | Drawn at each (re)start: 0.82–0.91; never fail; VL test plus counselling re-suppresses |
| **4. Who stays on ART** | Dropout after 5.6 years on average; from 2009, 85–95% restart at once; the rest go back to testing (5% lost for good) | Loss from care at 2%/yr falling to 0.7%/yr; return to care at 0.2/yr; then the number on ART decides | Stops after about 3 years (lognormal) but is refilled the same step; real stops only when over the target | Interruption 0.3%/quarter by choice (by adherence) plus 0.3% supply; restart from care after 2+ quarters | Retained 0.95 per 3 months of dispensing (20.5%/yr stop); 99% restart 3 months later |

**Measured, 2015–2019** (from `measured.csv`, `km.csv`, `other_models.csv`). The TLO port's figures come from its parameters and are not measured.

| | EMOD′ | Optima′ | HIVsim | Synthesis′ | TLO port |
|---|---|---|---|---|---|
| Diagnoses per person-year undiagnosed, men / women | 0.34 / 0.47 | 0.33 / 0.39 | 0.24 / 0.22 | 0.30 / 0.54 | ~0.30, same by sex |
| Diagnosis triggered by symptoms (low CD4 in HIVsim) | 25% | n/a (15% at CD4 < 200) | 21% | 28% | ~90% of AIDS onsets tested |
| Not on ART 1 year after diagnosis | 5% | 72% | 0% | 10% | linkage 0.73–0.85 per test |
| Not on ART 5 years after diagnosis | 2% | 15% | 0% | 1% | |
| Suppressed 6–12 months after starting | 80% | 71% | 93% | 94% | 0.89 |
| Interruptions per 100 person-years on ART | 2.3 | 1.3 | ~0 | 1.8 | 20.5 |
| Restarted within 1 year of interrupting (2005–24) | 8% | 28% | 58% | 68% | 99% at 3 months |
| Off ART after starting, share of person-time since first start (2005–24) | 8.8% | 2.6% | 0.9% | | |

Figures: `figures/art_side_grid.png` (one panel per question, by period) and `figures/art_side_curves.png` (time from diagnosis to ART; from stopping to restarting). Both are made by `make_figures.py`.

## 1. Who tests?

| | How it's decided | Code |
|---|---|---|
| **EMOD′** | Once past debut, a share (sigmoid to 15% by 2006, plus 5% at debut) enter a loop of tests about yearly (exponential, mean 365 days). The others are offered the loop again yearly. Testing at first symptoms has `p_present` 0.14 (1990) rising to 0.99 (2015); first symptoms come a Weibull time before AIDS death. ANC test at 12 weeks from 2001; infants at 6 weeks from 2004. Same rules by sex; women get more from ANC. | table `hct`, `symptomatic`, `anc`, `infant` rows; `cascade.py` 263–289 |
| **Optima′** | A rate per person-year by population and year (`hivtest`: in 2015, 0.14 for older men up to 0.51 for FSW). For CD4 < 200, the larger of that and `aidstest` (0.42 in 2005, 0.80 by 2020). No events: no ANC, symptom or partner trigger as such. | table `rate hivtest`, `aidstest`; `pathways.py` `step_rates` 155 |
| **HIVsim** | General testing: probability 0.118/yr for women and 0.23/yr for men, ramped linearly from 2009.1 to 2020 (none before). Testing at CD4 < 200: 0.94/yr at full ramp, same ramp. ANC: 90% attend once per pregnancy from 2004. | `malawi.py` `make_testing`; `pars.json` `test_scale`, `test_rel_m`, `test_start` |
| **Synthesis′** | Probability per quarter among the undiagnosed. General first and repeat tests start in 2010.5 and rise to 2019. Women ×1.5; partners since the last test raise it; 5–30% are hard to reach and never test this way. Symptom tests (WHO4, TB, WHO3) and ANC (trimesters, delivery, postpartum) from 2005. FSW programme, VMMC. | `synth_cascade.py` 426–447, `test_rates` 521, `anc_testing` 602 |
| **TLO port** | A yearly poll gives every adult a test with probability equal to the national rate (MoH, 0.19–0.39) × 0.75, 1.1× for the HIV-positive, never on ART. Same by age and sex. Also tests at AIDS onset (via care seeking), at ANC or delivery (0.95), on TB referral, and self-tests from 2023. | `hiv.py` `poll` 715–722, `scaled_test_prob` 737, `on_aids_onset` 602 |

**Measured** (diagnoses per person-year among people with HIV not yet diagnosed, both sexes; `measured.csv`):

| | 2005–09 | 2010–14 | 2015–19 | 2020–24 | At CD4 < 200, 2005–09 → 2020–24 |
|---|---|---|---|---|---|
| EMOD′ | 0.22 | 0.32 | 0.40 | 0.50 | 47% → 22% |
| Optima′ | 0.24 | 0.31 | 0.36 | 0.41 | 26% → 14% |
| HIVsim | 0.06 (men 0.002) | 0.12 | 0.23 | 0.28 | 6% → 19% |
| Synthesis′ (M, F) | 0.13, 0.20 | 0.21, 0.38 | 0.30, 0.54 | 0.28, 0.59 | |

**What differs that matters.** EMOD′, Optima′ and Synthesis′ diagnose at similar rates. HIVsim diagnoses almost no men before 2009 and fewer people throughout, and it diagnoses men faster than women from 2015, the opposite of every other model. In EMOD′ and Synthesis′ a large share of early diagnoses is late (symptoms: EMOD′ 38% in 2005–09, Synthesis′ 67%). Optima's rates don't depend on events, so its people are diagnosed earlier in their infection (26% at CD4 < 200, against 47% in EMOD′).

## 2. Once diagnosed, who starts ART and when?

| | How it's decided | Code |
|---|---|---|
| **EMOD′** | After a positive loop test: immediate ART for women from 2007 (all) and men from 2006 (75–95%). Otherwise staging (5% lost), where eligibility goes by WHO stage, CD4 (< 200 from 2004, < 350 from 2011.6, < 500 from 2014.3) or pregnancy. The eligible are linked to ART (sigmoid to all by 2012); the others go to pre-ART, checked every 182 days (25% lost each time). Start after 1–120 days. The lost go back to testing. **No target.** | table `p_immediate_art`, `eligibility`, `staging`, `preart`, `art start_delay`; `cascade.py` 271–305 |
| **Optima′** | Diagnosed → in care at `linktocare` (a rate of 1.1/yr in 2005, falling to 0.31/yr from 2015; 0.87/yr with AIDS). People in care, and lost people who returned, start ART only as **the number on ART** (`numtx`, data) allows: lowest CD4 band first until 2018, then evenly. From 2020 the share on ART among those in care or treated is held. Loss from care at `leavecare`. | table `rate linktocare`, `target on_art`, `lowest_cd4_before`, `hold on_art`; `pathways.py` `step_levels` 180 |
| **HIVsim** | A diagnosis schedules ART for the same step (`dur_dx2tx` 0); 90% pass `art_initiation`, and the target admits them if there's room. The target is **the number on ART** (`n_art.csv`). Below it, anyone diagnosed is started, by CD4 over care-seeking. Over it, the lowest priority are stopped. The target is above the number diagnosed, so everyone diagnosed starts at once. | `components.make_art`; STIsim `ART.step`, `_art_coverage_correction_global` (`interventions/hiv_interventions.py` 909, 1028) |
| **Synthesis′** | In care at diagnosis (5–15% lost at diagnosis), then loss and return per quarter (by adherence). The guideline is adopted at each person's pace: sick only before 2008, then CD4 < 200 / < 350 / < 500, then all from 2016.5, by measured CD4. Then `pr_art_init` (0.5–1 per quarter). | `synth_cascade.py` 451–483, `initiate` 683 |
| **TLO port** | Each positive test (retests included) gives one chance of starting the same day: 0.42 (2010), 0.73 (2015), 0.92 (2020), 0.96 (2024) for adults (children always). The rest wait for their next test. Drugs must be in stock. | `hiv.py` `do_when_hiv_diagnosed` 528, `prob_art_start_after_test` 475 |

**Measured** (Kaplan-Meier from diagnosis to the first ART start, by period of diagnosis; `km.csv`, `figures/art_side_curves.png`):

| Not on ART after 1 year / 5 years | 2005–09 | 2010–14 | 2015–19 | 2020–24 | Median, 2015–19 |
|---|---|---|---|---|---|
| EMOD′ | 70% / 40% | 25% / 9% | 5% / 2% | 4% / 1% | same month (62% the same step) |
| Optima′ | 92% / 40% | 83% / 16% | 72% / 15% | 70% / 15% | 2.0 years |
| HIVsim | 12% / 0% | 0% / 0% | 0% / 0% | 0% / 0% | same step |
| Synthesis′ | 34% / 12% | 33% / 5% | 10% / 1% | 6% / 0.5% | same quarter (73%) |

**What differs that matters.** Optima′ is the one model where diagnosed people wait years for ART after 2015: 72% aren't on ART a year after diagnosis, and 15% aren't five years later. Two things cause it. Its linkage to care is slow (0.31/yr from 2015), and its number on ART, not anyone's eligibility, decides who starts. This is the "diagnosed, never treated" pool of Figure 3A (Optima 28%, EMOD 4%). In HIVsim the pool doesn't exist, because its target exceeds the number diagnosed. In EMOD′ the pool is large only before treat-all (CD4 eligibility: 40% not on ART five years after a 2005–09 diagnosis).

## 3. Who is suppressed, and how is that decided?

| | How it's decided | Code |
|---|---|---|
| **EMOD′** | The arm is drawn at each ART start: suppressive with probability 0.75 (women < 35), 0.89 (women 35+), 0.63 (men < 35), 0.85 (men 35+). It is kept until the person stops, so there's no re-suppression on ART (only on restarting). EMOD's biology fails the non-suppressive arm to full infectiousness later (a timer per person). Per-act infectiousness: 0.04 suppressed, 0.65 not. | table `art p_suppressive_*`; `cascade.py` `StartART` 189; `cascade_host.py` `start_art` 103 |
| **Optima′** | 63% suppressed at start (`treatvs`). Suppressed → not at 2%/yr until 2020. Not → suppressed through viral-load tests (`regainvs` × number of tests a year, spread over those on ART). From 2020 the share suppressed is held. Suppressed people don't transmit. | table `p_suppressive`, `treatfail`, `regainvs`, `hold suppressed` |
| **HIVsim** | Everyone starts suppressed (`p_effective_art` 1). Each step the share suppressed on ART is set to data (`vls.csv`: 0.913 to 2016.2, 0.969 from 2020.5) by ranking people on a fixed random adherence. No failure or regain rates (both 0). | STIsim `ART.vls_stock_correction` 883, `_suppress_to_target` 869 |
| **Synthesis′** | No arm. Viral load each quarter comes from a table: drugs still active (resistance) × time on the regimen × adherence (a personal mean plus noise). Clinical monitoring before 2016.25, then VL tests at 6 and 12 months and yearly. A VL alert boosts adherence; confirmed failure leads to a switch to second line. | `synth_hiv.py` 599–656; `synth_cascade.py` `tail` 791, 493 |
| **TLO port** | Drawn at each (re)start: 0.82 (2010), 0.87 (2015), 0.91 (2020+); 0.08 lower at ages 15–29. Suppressed people never fail. From 2016, VL tests (about 0.5/yr) and counselling re-suppress about 10%/yr of the unsuppressed. Each restart redraws the arm. | `hiv.py` `prob_viral_suppression` 488, `do_at_continuation` 1263 |

**Measured** (share on the suppressive arm, person-time 6–12 months after any ART start; share of all on ART for comparison):

| | 2005–09 | 2010–14 | 2015–19 | 2020–24 | All on ART, 2020–24 |
|---|---|---|---|---|---|
| EMOD′ | 80% | 80% | 80% | 80% | 82% |
| Optima′ | 65% | 65% | 71% | 70% | 93% |
| HIVsim | 91% | 91% | 93% | 96% | 97% |
| Synthesis′ (VL < 1000 at 6 and 12 months) | 91% | 96% | 94% | 96% | |

**What differs that matters.** Optima′ has the fewest suppressed early after starting (65–71%), but viral-load monitoring brings its stock on ART to 93%, and its suppressed transmit nothing. EMOD′ holds about one person in five on non-suppressive ART for the whole episode, and they transmit at 0.65, later 1. Those people are most of EMOD's "on ART" share of transmissions (41% against Optima's 18%). HIVsim and Synthesis′ suppress more than 90% from the start.

## 4. Who stays on ART, and who drops out?

| | How it's decided | Code |
|---|---|---|
| **EMOD′** | Dropout an exponential time after each start (mean 2,051 days, 5.6 years), the same for everyone. Then 5% are lost for good. Of the rest, from 2009 a share `p_out` (0.85, 0.90 from 2016, 0.95 from 2018) restart at once with a new arm. With re-enrolment fixed (`p_restart` 1), they never show as off ART. Everyone else, and everyone before 2009, goes back to the testing loop and has to be tested, staged and linked again. | table `dropout`, `art dropout_delay`; `cascade.py` 306–313 |
| **Optima′** | Loss from care and from ART to lost at `leavecare` (0.022/yr in 2005, 0.017 in 2010, 0.007 in 2020), the same for all groups. Return from lost to care at `returntocare` (0.2/yr from 2015; higher with AIDS). Restarting then depends on the number on ART. When the number is over target, people are moved back to care. | table `rate leavecare`, `returntocare`; `pathways.py` 180 |
| **HIVsim** | Each start draws a time on ART (lognormal, mean 3 years, sd 1.5). At its end people stop, but they stay referred, so the target restarts them in the same step (analysis 13: 347 person-years off ART against 180,000 on). Real stops happen only when the number on ART is above the target, lowest priority first. `rate_art_dropout` 0, `dur_reengage` off. | STIsim `ART.step`, `stop_art`, `post_art_dwell` (`dur_reengage`) |
| **Synthesis′** | Interruption by choice at 0.3% a quarter: higher with low adherence, halved after a year, ÷100 in pregnancy. Supply interruption 0.3% a quarter. After a choice interruption, 50–90% are also lost from care. Restart needs 2+ quarters off and being in care (0.8–0.95 per quarter); return from lost at `rate_return`. | `synth_cascade.py` `interrupt` 707, `restart` 737 |
| **TLO port** | At each refill, retained with probability 0.95 per 3 months dispensed. Of those who stop, 99% get a restart appointment 3 months later (with the arm redrawn). Drug stock-outs also stop ART (90% retry at 6 months). | `hiv.py` `on_continue_art` 655, `stops_treatment` 513 |

**Measured** (an interruption is a stop while alive that isn't followed by a restart in the same step; `measured.csv`, `km.csv`):

| | Interruptions per 100 PY on ART: 2005–09 / 2010–14 / 2015–19 / 2020–24 | Restarted within 1 / 5 years (2005–24) |
|---|---|---|
| EMOD′ | 10.9 / 3.5 / 2.3 / 1.7 | 8% / 46% |
| Optima′ | 1.9 / 1.7 / 1.3 / 0.7 | 28% / 81% |
| HIVsim | 7.0 / 0 / 0 / 1.8 | 58% / 86% |
| Synthesis′ | 1.9 / 1.9 / 1.8 / 1.9 | 68% / 99% |
| TLO port (parameters) | 20.5 throughout | 99% at 3 months |

**What differs that matters.** EMOD′ interrupts about 1.5–2 times as often as Optima′ after 2010. Its interrupters also stay off far longer: 8% are back within a year, because they must be found again by testing, against 28% in Optima′ and 68% in Synthesis′. So 8.8% of EMOD′'s person-time after a first start is spent off ART, against 2.6% in Optima′. That stock is the "interrupted" share of Figure 3A (EMOD 17%, Optima 9%). HIVsim's stops on ART are an artefact of its target. TLO stops often but nearly always comes back after 3 months: many short gaps, not long ones.

## What most likely drives the Figure 3A shares and the deaths gap

- **Diagnosed, never treated (Optima 28%, EMOD 4%): the target, and Optima's slow linkage.** Optima′ diagnoses at about EMOD′'s rate but starts ART only as its number on ART allows, and links to care slowly (0.31/yr). Between diagnosis and ART there are about two years in 2015–19, against weeks in EMOD′. Swapping C moves this share by 0.5–0.75 of the gap (analysis 24). The measured waiting times point at linkage and the target rows as the part of C that carries it (a row swap: `docs/components.md`, order of work 4).
- **On ART (EMOD 41%, Optima 18%): EMOD′'s fixed non-suppressive arm, and the effect sizes.** About 20% of EMOD′'s people on ART are non-suppressive for the whole episode. Nothing re-suppresses them, and they transmit at 0.65, later 1. Optima′ starts only 63% suppressed but monitors viral load up to 93%, and its suppressed transmit nothing. With the infectiousness lever (analysis 32: about 12% of the on-ART gap), these two explain most of the on-ART split. Under decision 2 (13 Dec), Optima's re-suppression would move to interventions and EMOD's failure timer to the disease.
- **Interrupted (EMOD 17%, Optima 9%): how long people stay off, more than how often they stop.** EMOD′'s returns go through testing again (8% back within a year, against Optima′'s 28%). Stops are 1.5–2× as frequent too. Together that gives about 3.4× Optima′'s share of person-time off ART.
- **The deaths gap (EMOD′ about 20k HIV deaths in 2020, analysis 17; Optima′ 9.8k, analysis 08).** Three measured differences raise EMOD′'s deaths:
  - Before treat-all, EMOD′'s CD4 eligibility leaves 40% of those diagnosed in 2005–09 off ART after five years. Optima's target admits the lowest CD4 first until 2018, so its sickest start first.
  - EMOD′'s interrupters spend years off ART, and those years are where AIDS deaths happen. In the TLO port, 34% of 2025 deaths (15+) are among the interrupted (analysis 35).
  - EMOD′'s non-suppressive arm carries twice the death rate on ART, in EMOD's tables and in HIVsim's copy of them (`rel_art_death_unsupp`).
  HIVsim's very low deaths (analysis 13) follow from the same measures: nobody waits for ART, and nobody stays off it.

## How it was measured

- **Method.** `measure.py` builds each model as the swap runner does (every slot its own: `common/swaps` `build`) and adds an analyzer, `CascadeTrack`. Each step, the analyzer reads every person's place through the model's `CascadeHost.cascade_stage()`: diagnosed, on ART, on the suppressive arm. From those it records diagnoses, first and later starts, and stops (alive), plus person-time undiagnosed, on ART, off ART after a start, and 6–12 months after a start.
  - The same definitions hold in every model. A stop and a restart in the same step are not an interruption.
  - Symptom-triggered diagnoses are labelled by the test that found them: EMOD′'s symptomatic presentation, HIVsim's CD4 < 200 testing.
  - Optima′'s AIDS rate isn't separable per person; its CD4 < 200 share is given instead. About half to two-thirds of those diagnoses come from `aidstest` over `hivtest` (in 2015, 0.69 against a median of 0.29).
- **Runs.**
  - EMOD′: sets 0, 25 and 50 × 2 seeds.
  - Optima′: 100,000 agents × 4 seeds.
  - HIVsim: 10,000 agents × 8 seeds.
  - All run to 2025, about 1, 3 and 0.3 minutes each, on 12 cores. Raw pickles are in `raw_results/art_side/` (not committed).
- **Synthesis′** was measured on an export of `synth-explore` with the same definitions: 18 draws that pass the Malawi rejection windows, 1 seed each, 100,000 agents (`other_models.csv`). Its suppression is VL < 1000 at exactly 6 and 12 months. Its reference draw 25 is not typical (slow return: 27% not on ART a year after a 2015–19 diagnosis).
- **TLO port** was not run here: analysis 35 kept no per-person flows. Its values are from its parameters (`ResourceFile_HIV`), as labelled.

**Caveats.**
- HIVsim's parameter set is provisional, and it was fitted with mortality on ART off.
- EMOD′ is on the 20251215 campaign, not the 2023 one published (analysis 30).
- Optima's PMTCT number is not part of these measures.
- In this port, TLO's health system (mode 1) appears not to limit appointments, so its stock-out stops are mostly consumables (to check).

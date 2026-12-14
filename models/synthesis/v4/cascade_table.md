# SynthCascade as rows of the condensed cascade table?

*13 Dec 2026, branch `synth-cascade`. How far HIV Synthesis's cascade (`cascade.py`, from `hiv_synthesis_MLW21Jan25.sas`) could be written as rows of the shared table (`common/cascade/params.py`, run by `pathways.py` for agents and `rates.py` for compartments). Extends `docs/synthesis/interventions.md` §3 with what building `SynthCascade` showed.*

## Summary

- **About a third maps to row types we have** (Optima's `rate` rows by group and place, the `prep`/`pmtct` coverages, EMOD's triggered testing rows), once two things are added: a place for people off ART but in care, and an adherence band as a group key.
- **Another third maps with generic extensions**: modifiers on rows, per-quarter probabilities as a form, an order of application within a step, traits drawn per person, and an HIV-negative place for tests.
- **The rest needs new pathway types with memory per person**: testing history (first or repeat test, interval, partners since the last test), guideline adoption with measured CD4, VL monitoring with confirmation and alerts, and regimens. These are what make Synthesis's cascade Synthesis's. A table can hold their parameters, but `pathways.py` would need code for each, about the size of `SynthCascade`'s.
- **Recommendation:** treat `SynthCascade` as Synthesis's literal cascade, as the compiled campaign is EMOD's. Write a condensed Synthesis table with the extensions in "Places" and "Adherence" below, and measure the cost of condensing against `SynthCascade` on Synthesis′, as analysis 06 did for EMOD. The four memory pathways stay `SynthCascade`-only unless that cost turns out large. That cost is mainly Figure 3A's on-ART vs interrupted split; see "The key extension".

## Pathway by pathway

**Existing**: a row type we have fits. **Extended**: fits with the generic extensions in "Extensions". **New**: needs a new pathway type.

| SynthCascade pathway (SAS lines) | Fit | Existing row type | What's missing |
|---|---|---|---|
| General testing, first and repeat (4751–4804; rates 2941–2963) | New | `rate undx>dx` (Optima `hivtest`), EMOD `hct` loop | Probability per person by whether they have ever tested. Minimum interval since the last test (1 year, or 6 months in 20% of runs). Targeting by partners since the last test (÷ `test_targeting` with new partners, × with none). HIV-negative people test too, which sets their history. The series itself (linear 2010.5–2019, flat, falling from 2022 with a 2011 floor, × 1.5 for women) is exact as a `linear` row per sex |
| Hard to reach (2093) | Extended | none | A trait drawn once per person with a share by sex; general testing, VMMC and PrEP exclude it |
| Symptom-triggered testing: ADC, new TB, WHO3 (8793–8808) | Extended | EMOD `symptomatic.p_present`; `cascade.py`'s extra testing rows with a trigger | Three triggers, H events every quarter rather than one "first symptoms". The rate rises × `incr_test_rate_sympt` a quarter to caps 0.9/0.8/0.7. That is exact as a `linear` row with quarterly points |
| Testing for non-HIV symptoms (4285–4297) | Extended | `rate` | Applies to everyone not diagnosed, HIV-negative included: needs a `neg` place |
| ANC: attendance per pregnancy, tests at trimesters 1 and 2 and at delivery, postpartum retest (2985–2988, 4508–4547) | New | `anc.p_test` at 12 weeks | Attendance is drawn once per pregnancy (`prob_anc` series), then a test schedule by quarter of pregnancy, and a postpartum test only for women tested in the last three quarters. The host would need pregnancy quarters and birth, not just a 12-week event |
| SW 6-monthly testing and SW programme (2697–2740, 4755) | Extended | `rate` with `group: pop:FSW` | A programme trait with engage and disengage rates, and a test every 6 months for some in it. Its other effects are modifiers on interruption and on loss at diagnosis (programme adherence is H's) |
| Self-testing (4720–4740) | Extended | `rate` | Off in MLW21Jan25 (`rate_self_test` 0). It would be a testing row with confirmation × sensitivity |
| Sensitivity, primary infection (8376–8400, 8818) | Extended | none | Test sensitivity 0.98, and 0.5–0.75 in primary infection: a `sensitivity` parameter by CD4 band (`acute` is already a band) |
| Loss at diagnosis (8836–8870) | Extended | EMOD `staging.p_lost` | A probability at diagnosis to lost (not back to uptake as in EMOD). It depends on what the diagnosis came with (ADC/TB 0.05, WHO3 0.15, otherwise `prob_loss_at_diag` × SW): a modifier keyed by trigger |
| Loss off ART (8893–8898) | Existing + adherence | `rate care\|offart_care>lost` (Optima `leavecare`) | `rate_lost` × 1/1.5/2 by adherence band. It also applies to people interrupted in care, so it needs the off-ART-in-care place |
| Return (8900–8925) | Existing + adherence | `rate lost>care` (Optima `returntocare`) | `rate_return` ÷ 1/2/3 by band. Return with `prob_return_adc` at an ADC event (an event row). Certain return in pregnancy under B+ (an event row keyed on the guideline) |
| Guideline adoption per person (2405–2434) | New | `eligibility` rows (EMOD: thresholds switch at a year) | Strategy is a per-person trait that moves on at an adoption rate per quarter in each window (0.4; strategy 9 at 0.1 for Malawi). A step at the year is off by about 2 quarters at 0.4 and about 10 at 0.1 |
| Measured CD4 (8998–9006, 11963–11967) | New | EMOD staging's CD4 count and lowest CD4 | Measured with probability 0.85 every 6 months while naive (once strategy 4 is adopted). Error SD 1.7 on √CD4. Any of the last three quarters counts. Measured with certainty on entering care, returning or VL > 1000 |
| Initiation (9008–9095) | Extended | `rate care>on_art` with an eligibility filter | `pr_art_init` a quarter, ÷ 2 with WHO4 or recent TB, ÷ 4 if pregnant under treat-all. Immediate (probability 1) for CD4-eligible people under strategies 6/9/10 and for B+ pregnancy: an `immediate` flag per guideline row |
| Interruption by choice (9187–9215, 9248–9253) | Extended | none (EMOD `dropout`, Optima `leavecare` from svl/usvl) | Rate on ART → off ART in care. Modifiers: adherence band (1, 1.5k, 2k), toxicity, pregnancy ÷ 100, ≥ 1 year on ART ÷ 2, SW ×. Then lost with `prob_lost_art` × band. Unnoticed by the clinic for a share `clinic_not_aw_int_frac` (VL tests then declare failure) |
| Supply interruption and resumption (9217–9222, 9284–9287) | Extended | none | Rate to off ART in care (supply), and back at 0.8 a quarter |
| Restart (9266–9283) | Extended | EMOD `dropout.p_restart` | Rate from off ART in care to on ART, not before 2 quarters off. Modifiers: × 10 after a VL alert, × 3 WHO3, × 5 ADC, × 3 pregnant. Certain on return from lost |
| Clinical monitoring before 2016.25 (12466–12630) | New | none | Failure from H events: a WHO3 within a year of another (probability diagnosed 0.5), or WHO4 (0.8), after a year on first line |
| VL monitoring from 2016.25 (11655–11700) | New | Optima `treatfail` (svl > usvl) and `regainvs` (a number a year) are crude analogues | Schedule (6 and 12 months, then yearly from the last), probability done, DBS error model, threshold. Confirmation 3–12 months later, with the result a quarter after. Alert: adherence held at 0.9 for 6 months or for good, for a drawn share, once per life (an H call), and restart × 10. Confirmed failure, then switch at `pr_switch_line` a quarter |
| Regimens: first line by year, substitutions, second line, restart regimen (2686–2688, 9333–9346, 9500–9572, 9662–9790) | New | `art.p_suppressive` (arm) | First line by year. ZDV → TDF in 2010.5–12.5. Everyone to TLD in 2021. Second line by year and failing regimen. Restart on the last regimen with that year's substitutions. Suppression is H's, from adherence × regimen × resistance. For hosts with arms: S3's regimen ↔ arm mapping |
| VMMC with test (3036–3141) | Extended | `flows` (EMOD's numbers) | A probability a quarter by age band and year, not a number. Restricted to men not diagnosed, not hard to reach, under 50. It comes with an HIV test (HIV+ men tested, not circumcised), and men just tested are circumcised with probability 0.05. Either rate rows with `with_test`, or numbers read from Synthesis′ runs into `flows` |
| PrEP (4590–4615) | Existing | `prep coverage` by group, `efficacy` | Eligibility reads partner states (new partners, partner diagnosed not on ART), so new group keys from the network. Synthesis's uptake-on-testing becomes a coverage, as in `SynthCascade` |
| PMTCT (9061–9081) | Existing (efficacy 0) | `pmtct` | Its only effect is NNRTI resistance from single-dose or dual NVP: a host call (not representable) |

## Extensions

### Places

Synthesis's states don't fit Optima's six places. Proposed places in care, as `pathways.PLACES` extended:

| Place | Synthesis | Optima | EMOD′ (condensed) |
|---|---|---|---|
| `neg` (new) | HIV-negative with a test history | none | none |
| `undx` | undiagnosed | undx | none, uptake, testing |
| `care` | diagnosed, in care, never on ART (`visit`, `naive`) | care (and dx) | staging, pre-ART, linking |
| `lost_naive` (new) | lost before any ART | lost (mixed) | uptake after diagnosis |
| `svl`/`usvl`, or `on_art` | on ART; suppression is H's | svl/usvl | on ART (arm) |
| `offart_care` (new) | interrupted by choice or supply, still in care (with flags: supply/choice; clinic unaware) | none | none |
| `lost_art` (new) | lost after ART | lost (mixed) | out, lost |

- Synthesis has no "diagnosed, not linked": diagnosis puts people in care (or lost, at diagnosis). Optima's `dx` maps to Synthesis's `care` with `linktocare` at rate ∞.
- `lost_naive` and `lost_art` matter for Figure 3A and for return: Synthesis restarts the returning ART-experienced with certainty, and sends the returning naive through initiation.
- `offart_care` is where Synthesis's interrupted-but-in-care people sit. They are still subject to `rate_lost` and VL-tested if the clinic is unaware. It is the place Optima's places lack.

### Adherence band as a group key

- `group: adh:hi|mid|lo` (≥ 0.8, 0.5–0.8, < 0.5 of `adhav`), read through a new host reader `adherence(uids)`. Synthesis′ gives H's `adhav`.
- Hosts without adherence (EMOD′, Optima′, HIVsim) need a rule, which is decision S2/S3:
  - (a) from the arm: suppressive → `hi`, non-suppressive → `lo`;
  - (b) a trait drawn at infection with Synthesis's shares by `adh_pattern`, independent of the arm;
  - (c) the arm drawn from the band.

  (a) or (c) keeps Synthesis's correlation between non-suppression and dropout; (b) loses it.

**The key extension.** In Synthesis one trait sets non-suppression on ART (H), loss off ART (× 1.5/2), return (÷ 2/3), interruption (× 1.5k/2k) and loss after interruption (× 1.5/2). So the people driving the "interrupted" share of Figure 3A are the same people who are unsuppressed while on ART. A table without the band can match each share, but not their overlap.

### Modifiers on rows

- A `mult` column: `key=factor; ...` over traits, states and this step's events (`key=set:p` replaces the probability). For example:
  - interruption: `adh:mid=1.5*incr_rate_int_low_adh; adh:lo=2*incr_rate_int_low_adh; tox=rr_int_tox; pregnant=0.01; tcur_ge_1y=0.5; sw=sw_higher_int`;
  - restart: `alert=10; event:who3=3; event:adc=5; pregnant=3; returned=inf`.
- Synthesis multiplies **probabilities per quarter**, capped at 1, not hazards. So a `form: prob_q` (a probability per quarter, modifiers on it) is needed to be exact at dt = 0.25. Converting to rates (−ln(1−p)/0.25) and multiplying hazards drifts where p × m is large (restart × 10 at 0.85 → 1, but the hazard × 10 gives 1 − 0.15¹⁰).

### Traits

- `trait` rows: name, share by group at entry, or entry and exit rates for a Markov trait. Examples: `hard_reach` (share by sex), `sw_prog` (engage/disengage), `v_alert_kind` (0.4/0.6 of `adh_effect_of_meas_alert`), the guideline (moves on at the adoption rate, below).
- Rows take `requires`/`excludes` on traits.

### Order within a step

- The table's rate rows are competing risks, at most one move a step. Synthesis chains moves in a quarter: test → diagnosis → loss/return → initiation → interruption → restart → switch.
- An `order` column (the stage) applied in turn, as `SynthCascade.step` does, keeps "diagnosed and started the same quarter" and "returned and restarted the same quarter".

### New pathway types (memory per person)

| Type | Parameters (rows) | Per-person memory |
|---|---|---|
| `test` | `first`, `repeat` (series by sex), `min_interval`, `targeting` (factor, by partners since last test: none/new), `sensitivity` (by acute/chronic), `places: neg\|undx` | ever tested, date of last test, partners and new partners since last test (host: network counts) |
| `guideline` | one row per strategy: `from`, `to`, `adoption` (per quarter), `cd4_below`, `who4`, `recent_tb`, `pregnant` (B+), `immediate` (0/1), `cd4_monitoring` (interval, p measured) | strategy, measured-CD4 history (last 3 quarters), date of last measurement |
| `monitor` | `kind` (clinical/VL/CD4), from-year, schedule (first, second, interval), `p_done`, error model, threshold, confirmation window, result delay, `alert_adherence` (level, duration, shares), `p_switch` | dates of last test, alert, confirmation; failure declared; clinic aware |
| `regimen` | `first_line` (step by year), `substitute` (from → to by year, condition: on first line not failed / everyone), `second_line` (from → to by year), `restart` (last regimen with substitutions) | current and last regimen, line, drugs failed |

## Sketch of the extended schema

Columns: those of `params.py` (`pathway, parameter, sex, group, places, per, form, value, default, source`) plus:
- `mult` (modifiers);
- `requires` and `excludes` (traits);
- `trigger` (an H or population event: `adc`, `tb_new`, `who3`, `pregnancy_q1..q3`, `birth`, `return`);
- `order` (stage within the step).

`group` gains the keys `adh` (band), `strategy` and `sw_prog`, and network keys (`newp`, `partner_dx_not_art`). New `form`: `prob_q`.

```csv
pathway,parameter,sex,group,places,form,value,mult,requires,excludes,trigger,order,source
test,first,m,,neg|undx>dx,linear,"2010.5: 0, 2019: 0.0425, 2022: 0.0425, 2026: 0.0359",,,hard_reach,,3,rate_1sttest (an_lin_incr_test 0.005)
test,first,f,,neg|undx>dx,linear,"2010.5: 0, 2019: 0.0638, 2022: 0.0638, 2026: 0.0539",,,hard_reach,,3,× rr_testing_female
test,min_interval,all,,,const,1,,,,,,max_freq_testing 1 (years)
test,targeting,all,,,const,1.25,,,,,,÷ with new partners since last test, × with none
test,symptomatic,all,,undx>dx,linear,"2005: 0.10, 2005.25: 0.115, ..., 2015: 0.9",,,,adc,8,test_rate_who4 (capped 0.9)
rate,loss_at_diagnosis,all,,dx>lost_naive,prob_q,0.05,"sw=sw_higher_prob_loss_at_diag; trigger:adc|tb=set:0.05; trigger:who3=set:0.15",,,diagnosis,8,prob_loss_at_diag
rate,lost,all,,care|offart_care>lost_naive|lost_art,prob_q,0.35,adh:mid=1.5; adh:lo=2,,,,9,rate_lost
rate,return,all,,lost_naive|lost_art>care|offart_care,prob_q,0.10,adh:mid=0.5; adh:lo=0.333,,,,9,rate_return
rate,return_adc,all,,lost_naive|lost_art>care|offart_care,prob_q,0.9,,,,adc,9,prob_return_adc
guideline,4,all,,,const,"window: 2008-2011.5; adoption: 0.4; cd4_below: 200; who4: 1; recent_tb: 1; immediate: 0; cd4_monitoring: 0.5y@0.85",,,,,1,art_initiation_strategy 4
guideline,9,all,,,const,"window: 2011.5-2014; adoption: 0.1; cd4_below: 350; immediate: 1; bplus: 1",,,,,1,MW rate_ch_art_init_str_9
rate,initiate,all,strategy:2|3|4,care>on_art,prob_q,0.9,who4|recent_tb=0.5; pregnant&strategy:3=0.25,eligible,,,11,pr_art_init
rate,interrupt_choice,all,,on_art>offart_care,prob_q,0.003,"adh:mid=1.5*k; adh:lo=2*k; pregnant=0.01; tcur_ge_1y=0.5; sw=sw_higher_int",,,,12,rate_int_choice (k = incr_rate_int_low_adh)
rate,lost_after_interrupt,all,,offart_care>lost_art,prob_q,0.7,adh:mid=1.5; adh:lo=2,,,interrupt_choice,12,prob_lost_art
rate,restart,all,,offart_care>on_art,prob_q,0.85,"alert=10; trigger:who3=3; trigger:adc=5; pregnant=3; returned=inf",,,,12,rate_restart (≥ 2 quarters off)
monitor,vl,all,,on_art,const,"from: 2016.25; schedule: 0.5,1,+1; p_done: 0.7; error: dbs; threshold: 1000; confirm: 0.25-1; delay: 0.25; alert: 0.9 for 0.5y (0.6) or for good (0.4) w.p. 0.7; p_switch: 0.2",,,,,0,art_monitoring_strategy 150
regimen,first_line,all,,,step,"1984: ZDV/3TC/EFV, 2010.5: TDF/3TC/EFV, 2019.5: TDF/3TC/DTG",,,,,11,
regimen,substitute,all,,,step,"2010.5: ZDV>TDF if line1 & not failed, 2012.5: -, 2021: EFV|PI>DTG",,,,,13,reg_option_104
prep,coverage,f,age:15-25; newp:1,neg,linear,"2018.25: 0, 2022.25: 0.05",,,hard_reach,,5,prep_any_strategy 1/3 as coverage
```

## Compartmental form (rates.py)

With the extensions, the `rate`, `trait`, adherence and place rows have compartmental forms: care states × CD4 band × adherence band × group. The memory types would be approximations, as EMOD's are in `rates.py`:
- testing history as a loop share by ODE;
- measured CD4 as the share of a band below a threshold after error;
- adoption as a share adopted;
- monitoring as a failure-detection rate;
- regimens as arms.

So the Optima′ ODE could run a condensed Synthesis table, but not `SynthCascade`.

## Open questions

1. S2/S3: which rule gives hosts without adherence an adherence band (a/b/c above). That decides whether a Synthesis table on EMOD′ or Optima′ keeps the overlap of unsuppressed and interrupted.
2. Whether the table's rate rows should move to `prob_q` with ordered stages generally. EMOD's and Optima's tables are rates or delays, and would need no change: `order` empty means competing risks.
3. Whether VMMC goes in as Synthesis's probabilities (rate rows with a linked test) or as numbers from Synthesis′ runs (`flows`, as for EMOD).
4. How large the cost of condensing is (literal `SynthCascade` vs a condensed table on Synthesis′), above all for Figure 3A's on-ART vs interrupted shares. That decides whether the four memory types are worth building into `pathways.py`.

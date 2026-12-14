# Synthesis′ H (`SynthHIV`): prototype

*13 Dec 2026, branch `synth-hiv` (from `synth-explore`). Code: `models/synthesis/v4/hiv.py`, the on-ART table `models/synthesis/v4/data/art_table.csv` (from `extract_art_table.py`), checks `check_hiv.py`, test `tests/test_synthesis_hiv.py`. Lines `L####` are MLW21Jan25's.*

## What it is

The reduced natural history of `natural_history.md` §5, behind `core_interfaces.md`'s methods (`infect`, `vl_band`, `infectiousness`, `chronic_infectiousness`, `start_art`, `stop_art`, `switch_regimen`, `boost_adherence`, `rel_death_other`), plus `on_art`, `suppressed`, `mtct_birth`, `mtct_breastfeeding`, and `first_line(year)`/`second_line(year, regimen)` for the cascade.

**Order and lags as in the SAS.**
- `step_state()` (before the interventions): last period's values; X4; untreated VL and √CD4; interruption rebound; adherence; the on-ART table on `nactive_tm1`; new mutations on last period's regimen, and their loss.
- `step()` (after the interventions): resistance levels and `nactive` of the current regimen; WHO3, TB, ADC and HIV death from this period's CD4, VL and ART.
- So resistance arising in a period changes VL from the next one, and VL is at `vmax` one step after `stop_art()`.
- `vl_band()` and `infectiousness()` read last period's VL and primary flag, as Synthesis's T does.

**The on-ART table** is data: 183 cells (13 `nactive` levels × first 3 months / 3-6 months or VL ≥ 4 / later × adherence band last period and now; `nactive` 0 has one split), each with its SAS line.

**Regimens** are codes: ZDV/3TC/EFV (< 2010.5), TDF/3TC/EFV (< 2019.5), TLD; second lines TDF or ZDV + 3TC + ATV/r (before 2018.75), ZDV/3TC/DTG (after).

## Checks (cohort, no network, no other-cause death; `python check_hiv.py`)

| Check | Result | Reference |
|---|---|---|
| Untreated median survival from infection, age 25 / 35 / 45 | 13.2 / 10.5 / 9.2 years (all: 10.8) | CASCADE (Lancet 2000) about 12.5 / 11.0 / 9.4 for 15-24 / 25-34 / 35-44; ~10-11 overall |
| ... by `gx` 1 / 1.5 / 2 | 12.2 / 10.5 / 9.2 | |
| ... by `fx` 0.70 / 1/0.70 | 11.2 / 8.8 | |
| ... with core's `fold_decr_hivdeath` 0.25 (Malawi 0.15) | 9.8 | |
| Median CD4 / VL at 0.25, 2, 6, 10 years | 457/3.99, 394/4.23, 214/4.71, 119/4.97 | `csqr` at infection ≈ 21.5 → CD4 ≈ 460; VL rises 0.034/quarter (gx 1.5) |
| On TDF/3TC/EFV or TLD from 2 years, adhav 0.95: VL < 2.7 among `nactive_tm1` ≥ 3, from 6 months | 98.7-99.3% | > 90% |
| `stop_art()` at 4 years: VL next step − `vmax_tm1` | 0 for all 3985 | |
| Default adherence (pattern 2), TDF/3TC/EFV without switching: VL < 1000 on ART at 0.5 / 3 / 6.75 years | 96.6 / 91.6 / 85.6%; NNRTI resistance 17%, M184V 20%, K65R 15% at 6.75 years | |

Events per person over an untreated life: WHO3 9.1, TB 3.5, ADC 3.6. ADC recurs each quarter at the base rate, and death is only 0.15 × that rate × the event multiplier. That is Synthesis's design, and it matters for symptom-driven testing in the cascade.

The test checks two things: untreated median survival at 35 lies in 9.5-12 (4× or ¼ the death hazard gives 8.8 or 14.0, so a per-year/per-quarter slip fails it); and mutations given in a period leave that period's VL unchanged, raise the next period's (via `nactive_tm1` = 1.25), and VL equals `vmax_tm1` one step after stopping.

## Reduced or dropped

**Reduced:**
- **Resistance:**
  - NNRTI: K103N vs Y181C/G190A as one level (1 or 0.75), with Synthesis's EFV/NVP probabilities collapsed exactly, `nnrti_res_no_effect` and NNRTI mutations on interruption;
  - M184V, K65R;
  - INSTI: one flag at P = 1 − (1 − `pr_res_dol`)^5;
  - each with current, ever and at-infection flags, loss off drug, loss of transmitted mutations, and regain on restart;
  - TAMs, Q151M and PI mutations are off (ZDV and ATV/r fully active).
- **ADC:** one hazard, with the subtype (other / crypto / SBI) drawn by share.
- **Early diagnosis:** drawn from each event's base probability; the effect of being in care is off.
- **Transmitted resistance:** copied from the source agent if given, else drawn from `tdr` probabilities; Synthesis's loss at transmission applies in both cases.

**Off:**
- toxicity and its effects on adherence, interruption, switching and death;
- prophylaxis (co-trimoxazole, TB, crypto);
- CVD, liver, COVID;
- cab-LA, lenacapavir, islatravir;
- PrEP at infection and PrEP resistance;
- PMTCT sdNVP resistance;
- the sex-worker and POC-VL adherence effects;
- pop-wide TLD;
- MSM and PWID.

**Parameters:** `DEFAULTS` holds the Malawi values, else the modal (or middle) value of each prior, by SAS name. `pars.sample()` overrides them.

## Points to clarify with the Synthesis team (followed here as we read them, unless noted)

1. **`altered_adh_sec_line` is not assigned a value in MLW21Jan25 as we read it** (it is used at L9424/L9489).
   - If so, `adhav` would become missing at the start of second or third line.
   - Adherence would then be missing, then 0 at the clip (`. lt 0` is true, L10017). Only an alert boost or the women's override (adh < 0.8 → 0.9) lifts it.
   - Second line would then almost always fail.
   - Here the default is 0 (no change); `sas_missing_adh_sec_line=True` follows the SAS as read.
   - To clarify: is `altered_adh_sec_line` set elsewhere (e.g. in an include we don't have)?
2. **The CD4 floor after interruption.** Our reading: the floor at the pre-stop CD4 (`max(cmin_tm1, z)`, L9147) doesn't carry through to `cd4`, which is set by `cd4 = cd4_tm1 + cc_tm1` (L11001). So the floor only sets `resumec`, and we don't find `resumec` reset. To clarify: is the floor meant to apply to `cd4`, and is `resumec` reset somewhere?
3. **`zero_3tc_activity_m184` and K65R.** It sets `r_3tc` = 1 for K65R (or Q151M), not M184V (L12031). To clarify: is M184V intended here?

## Open questions

- **Who owns the alert response.** `boost_adherence(uids)` applies each person's response, drawn at entry (none / 6 months / permanent with `adhav` 0.9), at their first alert. `until=` lets the cascade set it directly.
- **One-step mismatch at a switch.** Adherence and the NNRTI-specific mutation risk use the regimen before this step's interventions. The SAS uses the regimen after the switch decision. This differs only in the step of a switch.
- **Transmitted resistance.** Copying the source agent (traced mode) vs Synthesis's VL-group shares (proportional mode). Which `SynthT` gives decides it.
- **The cascade's hooks.** Co-trimoxazole and the in-care effect on early diagnosis are off. They need hooks from the cascade if wanted.
- **Run draws.** The checks use modal draws. With UCL's accepted Malawi runs, survival and suppression should be compared by draw.

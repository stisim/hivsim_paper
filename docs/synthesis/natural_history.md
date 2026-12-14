# HIV Synthesis inventory: natural history and ART biology

*13 Dec 2026, for `docs/synthesis_scoping.md`. Code: github.com/UCL/hiv-modelling, `core` at 1252894c, `hiv_synthesis.sas` (`L####`) and `Malawi_parameters.sas`. Read, not run.*

## 0. Structure that drives the rest

- **Time step 3 months.** Each period is one SAS data step (`%update_r1`, L2374–22946): `caldate += 0.25`, `age += 0.25` (L2471, L2476). A commented-out 1-month variant ("ts1m") runs throughout.
- **Rates:**
  - WHO3, TB, ADC and death use `1 − exp(−0.25·rate)` on annual rates (L12720, L12848, L13025, L13178).
  - Most other quantities are per-period probabilities tagged `dependent_on_time_step_length`.
  - VL and CD4 change by deterministic increments per quarter plus normal noise.
- **Order within a step:**
  - VL comes from last period's activity (`nactive_tm1`), last period's VL and this period's adherence.
  - Mutations from `newmut_tm1` affect VL from the next period (L11156).
  - Death uses this period's CD4 and VL.
- **Parameters drawn per run** (`%sample`, `%sample_uniform`): adherence pattern, `tr_rate_undetec_vl`, `fx`, `gx`, `fold_tr`, resistance factors, toxicity.
  - Malawi overrides `fold_decr_hivdeath` = 0.15, `fx` = 0.85, `reg_option_104` = 1, `rate_int_choice` = 0.003.
  - The draws behind the published Malawi runs aren't in the repo.
- **Partners aren't agents.** Infectiousness is looked up from the shares of the opposite sex and age group in each VL band, from the previous period's summaries (`u1..u6`, L6460ff). Established partners carry flags (`epi`, `epvls`, L4634). So natively, H's output to transmission is a VL band, not one source's infectiousness.
- **Children aren't infected people.** Anyone under 15 has `hiv = .` (L3527). MTCT sets flags and counters on the mother (L11108–11150); no infected child enters the population.

## 1. State per person

**Viral load (log10):**
- `vset`: set point, `4.075 + 0.5·N + 0.005·(age − 35)`, minus 0.2 for women, capped at 6.5 (L7623–7625).
- `vl`: current VL.
- `vmax`: highest so far; VL returns there after interruption.
- `vprimary = 7.5 + 0.5·N` (L7630): defined, but transmission in primary infection uses `tr_rate_primary`, and it may be unused.

**CD4:**
- `cd4`, and `csqr` (√CD4). At infection `csqr = 27.5 − 1.5·vset + 2N − 0.05(age − 35)`, floored at 18 (CD4 ≥ 324) (L7636–7642).
- `cmax`: ceiling for recovery on ART, `exp(6.6 + 0.25N)` (L7646).
- `patient_cd4_rise_art`: per-person speed of CD4 rise (L7648).
- `cmin` with lags `cmin_tm1..3` and `resumec`, used for interruptions (L8670).

**Primary infection:** `primary` is 1 only in the period of infection, one quarter (L7604; cleared L8672).

**Adherence:**
- Per person: `adhav` and `adhvar`, drawn at entry from `adh_pattern` (L2076–2170).
- Per period: `adh` and `adh_dl` (the effective level, 1 on cab/len), `adhmin`.
- Alert responses: `v_alert_perm_incr_adh`, `v_alert_6m_incr_adh` (L2185–2196).
- Decrements: `red_adh_tox`, `red_adh_multi_pill` (L2200–2204).

**Regimen:**
- 13 drug flags, each with `o_` (current), `p_` (ever), `mr_` (most recent), `tss_` (time since stopping), `f_` (failed) (L7660–7760).
- `nod` (number of drugs), `nactive`, `tcur` (time on current regimen), `toffart`, `artline`, `linefail`, `onart`, `naive`.

**Resistance:**
- 26 mutations, each with `c_` (current majority), `e_` (ever) and `_inf` (at infection) flags: `rt184m`, `rttams` (0–6), `rt65m`, `rt151m`, `rt103m`, `rt181m`, `rt190m`, 12 PI mutations, `in118/140/148/155/263m`, `ca66m`.
- Per-drug levels `r_<drug>` in {0, 0.25, 0.5, 0.75, 1} (L7770–8092, L12272ff).

**Toxicity:** `c_nau`, `c_dia`, `c_ras`, `c_cns`, `c_lip`, `c_lac`, `c_neph`, `c_weightg`, `c_tox`, ... (L12484ff).

**Other:** `x4v` (L8893); events `who3_`, `who4_`, `tb`, `crypm`, `sbi`, `oth_adc`, `adc`, `dateaids`; prophylaxis (`pcp_p`, TB, cryptococcal, SBI); `dead`, `dcause`.

## 2. Mechanisms

Each: what it does, line refs, the part it maps to, couplings, difficulty (S/M/L).

**a. Seeding values at infection** (L7579–8100). Disease (H's `infect`). M; S without resistance.
- Sets `vset`, `vl`, CD4, `cmax`, CD4 rise speed.
- Resistance at infection comes from the population VL group's resistance shares (`t_prop_vlgX_rm`, L6560ff), or from PrEP at infection (`pr_184m_oral_prep_primary`, cab/len mutations, L7795–7860).
- First-period `nactive` if on PrEP (L8105).
- Couplings: PrEP (interventions); transmitted resistance (T).

**b. Untreated progression.** Disease. S.
- VL rises by `gx·0.02275 + 0.05N + 0.00075(age − 35)` per quarter, `gx` in {1, 1.5, 2} (L8908–8916). For people who are naive, or more than 3 months off ART.
- √CD4 falls by a VL-banded amount × `fx` (0 to −1.75 per quarter) + 1.2·N, and by 0.25 more with X4 virus (L8925–8945). The noise is large.
- X4 shift probability per quarter: `10^vl · 4e-7` (L8893).

**c. VL, CD4 and new mutations on ART** (L10123–11105). Disease. M: a large, mechanical table, to transcribe as data.
- The table is indexed by:
  - `nactive_tm1` (0 to ≥ 3 in steps of 0.25: 13 levels);
  - time on regimen (< 3 months; 3–6 months or VL ≥ 4 after that; ≥ 6 months);
  - adherence band now and last period (≥ 0.8, 0.5–0.8, < 0.5).
- E.g. `nactive ≥ 3` (L10126–10198):
  - first quarter at adherence ≥ 0.8: `vl = vmax − 3 + 0.5N`, CD4 +180;
  - after that: `vl = v_min_art (1.0) + 0.5N`;
  - adherence 0.5–0.8: `vl` ≈ 1.2 or 2.5;
  - adherence < 0.5: `vl = vmax − 0.5`.
- New mutations: `newmut_tm1 = k·mean(vl, vl_tm1)`, k from 0.002 to 0.5. Highest at intermediate adherence; higher on NNRTIs.
- CD4 adjustments:
  - age, sex, PI, failing NNRTI (L10033–10066);
  - smaller rises at higher CD4 (×0.85, ×0.7, L11065);
  - capped at `cmax`;
  - noise on the √ scale (L11078–11082).
- Couplings: regimen (`o_` → `nactive`) chosen by interventions; adherence changed by interventions (alerts, SW programme, POC VL).

**d. Adherence** (L2076–2196, L9924–10031). M. The draw is a person attribute (disease or population); the alert effect is an intervention acting on a disease state.
- At entry: a per-person mean/variance class from `adh_pattern`. Malawi: patterns 2–6 with probabilities 0.35, 0.25, 0.20, 0.15, 0.05 (L534).
- Each period: `adh = adhav + adhvar·N`, then:
  - minus toxicity, multi-pill and TB/ADC effects;
  - a 1% chance per period of −0.6 (0.1% on PIs);
  - a bonus on NNRTIs;
  - age/sex overrides: young men down to 0.65 or 0.1; women ≥ 20 up to 0.9 (L9969–10004);
  - an SW factor.
- After a high-VL alert: `0.9 + 0.05N` for 6 months, or permanently, for the shares set by `adh_effect_of_meas_alert` and `prop_v_alert_perm` (L9930–9938).
- Couplings:
  - VL monitoring (`date_v_alert`), POC VL (`incr_adh_poc_vl`), SW programme;
  - the interruption probability (L9145ff) reads `adh_tm1`, so adherence couples to the interventions' stop rules.

**e. Drug activity** (L12414–12456). Disease, given the regimen from interventions. M.
- `nactive = nod − Σ o_drug·r_drug`, plus potency bonuses (DTG, EFV +0.5, PI/r, cab, len, islatravir).
- Rounded to 0.25, floored at 0.

**f. Resistance.** Disease. L in full; M for a reduced set (NNRTI, M184V, K65R, INSTI).
- New mutations by drug given `newmut` (L11156–11285): e.g. M184V 0.8 given 3TC; K65R `rate_res_ten`; K103N, Y181C, G190A by NVP vs EFV; INSTI `pr_res_dol`.
- NNRTI resistance on interruption, from the NNRTI tail (L11287).
- Loss of acquired mutations after stopping (L11346).
- Loss of transmitted mutations from the majority virus (`rate_loss_persistence`, L11407).
- sdNVP mutations in PMTCT and their loss (L11441).
- Per-drug resistance rules (L7929–8092, repeated L12272).
- Couplings: regimen and switching, PMTCT regimen (interventions); transmitted resistance (T).
- No equivalent in EMOD′, Optima′ or HIVsim.

**g. Interruption and rebound** (L9089–9135). Disease. S. The decision to stop (L9139–9230) is interventions, which call H's `stop_art`.
- On stopping: `vl = vmax` within one period.
- CD4 falls −200/−160/−120 per quarter, then −100/−90/−80, then −80/−70/−60 (by VL), floored at the earlier `cmin`.
- Then the untreated rule (L8925).

**h. Toxicity** (L12484–12600; parameters L470–502). Disease with intervention consequences. M. A good candidate to switch off for Figure 3A.
- Each regimen has per-period start and stop probabilities for nausea, diarrhoea, rash, CNS effects, lipodystrophy, lactic acidosis, nephrotoxicity, weight gain.
- Effects:
  - adherence (L9943);
  - interruption × `rr_int_tox` (L9149);
  - switching;
  - mortality: `c_neph` +0.005/yr, `c_lac` +0.10/yr, DTG weight gain × `incr_mort_risk_dol_weightg` (L13163–13180).

**i. WHO3, TB, ADC and HIV death** (L12666–13060). Disease (H → D deaths; H → interventions for symptoms and WHO4). M; S with sub-events collapsed.
- **Base rate:** a step function of CD4 (0.002/yr above 650, up to 2.5/yr below 10) × a VL factor (0.2 at VL < 3, up to 1.6 at ≥ 5.5) × `(age/38)^1.2` × `fold_change_in_risk_base_rate`.
- **Events:**
  - WHO3 = base × 5, 20% of it TB;
  - ADC = base: 15% cryptococcal meningitis, 15% SBI, 70% other;
  - prophylaxis effects apply; on ART × `ind_effect_art_hiv_disease_death` = 0.6.
- **HIV death:** base × `fold_decr_hivdeath` (Malawi 0.15) × an event multiplier (TB, ADC, crypto: 1.5–10) × an early-diagnosis factor × 0.8 with co-trimoxazole × 0.6 on ART.
- 15% of these deaths are classed as non-WHO4 (`dcause` = 2, L13051). Liver deaths come with HBV/HCV.
- Couplings: ADC/TB diagnosis depends on clinic visits, CrAg and TB-LAM (interventions); prophylaxis (interventions); monitoring strategies 1–3 use WHO4 to declare failure (L12880ff).

**j. Non-AIDS mortality in people with HIV** (L13089–13185). Needs an H → population hook. S in code, but it changes the interface.
- Computed inside the HIV block: the age/sex/calendar background rate × `rr_non_aids_death_hiv_off_art` (1.5–3) off ART, or × `rr_non_aids_death_hiv_on_art` (1.1–1.5) on ART, plus toxicity terms.
- The hook is a relative background death rate for people with HIV (cf. Optima's survival product, but multiplicative on the rate).
- Measurement must decide whether these count as HIV deaths.

**k. Hypertension and CVD in people with HIV** (L13213–13300; parameters ~L1100–1156). Population/other. Switch off: L to port, negligible for Figure 3A.
- IHD and stroke risk ÷ `risk_cvd_hiv` (1.2)^k by VL ≥ 1000 and CD4 < 500.
- `vg1000` is assigned only in the output section (L15401), so this reads last period's value (to clarify with UCL: is the lag intended?).

**l. MTCT** (L11108–11150). Disease (decision 4). S as counters.
- **At birth:** `u` is multiplied by 1000 if VL ≤ 3, by 2 at 3–4, by 1 at 4–5, and halved above 5; ×10 more if ART started within 3 months at adherence ≥ 0.8. Transmission if `u < rate_birth_with_infected_child` (0.3–0.6). So about 0.0003–0.0006 at VL ≤ 3, 0.15–0.3 at 3–4, 0.3–0.6 at 4–5, up to 1 above 5.
- **Breastfeeding:** the same VL multipliers on `rate_trans_breastfeeding` (0.05–0.1 per quarter); one infected child per 1.5 years.
- PMTCT has no efficacy parameter: it works only through the mother's VL, plus NVP resistance.
- A counter, not transmission over a mother–child link. A link form would be newly introduced; it doesn't affect adult incidence.

## 3. Infectiousness (the H/T boundary)

**A per-partner probability per 3-month period, banded by the source's VL. Not per act** ("prob infection in 3mths from the infected partner", L6527).

| Source VL (log10) | Per partner per quarter |
|---|---|
| < 2.7 | `tr_rate_undetec_vl`: 0 (70% of draws), 0.0001 (20%), 0.001 (10%) |
| 2.7–3.7 | 0.01 × `fold_tr` |
| 3.7–4.7 | 0.03 × `fold_tr` |
| 4.7–5.7 | 0.06 × `fold_tr` |
| ≥ 5.7 | 0.10 × `fold_tr` |
| Primary (one quarter) | `tr_rate_primary` = 0.16 |

(New partners L6534–6539; the one-partner case L4541–4546.)

**Modifiers:**
- `fold_tr` is in {1/1.5, 1, 1.5}.
- Each partner draw adds normal noise of SD 25% of the mean, truncated at 0.
- New partners × `fold_tr_newp`.
- An established partner with detectable VL uses a flat 0.05 × `fold_tr` (L6766).
- A source with an STI is banded 0.5 log higher (L15460).
- Acquisition factors (women, young women, STI, circumcision 0.4) belong to T.

**Acute stage:** one quarter at 0.16, about 5× the modal chronic band.

**"Suppressed":**
- Infectiousness uses VL < 2.7 (< 500 copies, `vlg1`, L15496).
- Monitoring, alerts, outputs and "underlying virologic failure" use VL < 3 (1000 copies) (L11524, L11869, L15401).
- On ART with `nactive` ≥ 3 and adherence ≥ 0.5, VL is 1.0–1.2 ± 0.5, almost always < 2.7.

**How failure arises:**
1. Adherence < 0.5 in a period gives `vl = vmax − 0.5`. Adherence is redrawn each period, so suppression can come back with no intervention.
2. Intermediate adherence → `newmut` → mutations → higher `r_drug` → lower `nactive` → VL rises even with good adherence (e.g. `nactive` = 2: VL ≈ 2.0–2.4 or `vmax − 1.2`).
3. Interruption → `vmax` in one period.

Under decision 2 (failure is disease; re-suppression via VL testing is interventions), re-suppression has three sources:
- a spontaneous adherence redraw (disease);
- an alert-driven adherence boost (an intervention acting on a disease state);
- a switch to second line (an intervention changing the regimen).

**Decision 7 ("relative to the model's own untreated chronic stage").** Natural reference: the band holding mean `vset`, `chronic_infectiousness() = 0.03·fold_tr`, a constant like EMOD's `Base_Infectivity`. (The alternative, the mean over untreated non-primary people at seeding, is about 0.029·fold_tr but population-dependent.) Then:
- relative infectiousness = 1/3, 1, 2, 3.3 by band, 5.3 in primary;
- suppressed on ART: `tr_rate_undetec_vl/(0.03·fold_tr)` = 0, about 0.003 or about 0.03 (70% of draws exactly 0, like Optima);
- not suppressed on ART: VL-dependent, typically 0.33–1.

Infectiousness also rises with time since infection (VL drifts up), so "chronic" isn't one level, unlike EMOD's latent stage.

**Per partner vs per act.**
- Another model's per-act T can use Synthesis's relative values × its own base.
- Synthesis's own T needs a per-partner-quarter probability, and H's VL-band shares by sex and age (an aggregate, not a per-source call).
- With a per-act network, a conversion such as `1 − (1 − p)^(1/n_acts)` is newly introduced.

## 4. Fit to the H interface (`EmodH` / `OptimaH`, `swap_design.md` §2.3a)

**T → H: `infect(uids, source, route)`.**
- Seeds `vset`, `vl`, CD4, `cmax`, primary.
- Transmitted resistance could copy the source agent's current mutations: natural with agent sources, but a change to Synthesis (population shares).
- Needs the recipient's PrEP state, through the host.

**H → T: `infectiousness(uids)` and `chronic_infectiousness()`,** per partner-quarter as in §3. Optima's T divides by the base, so the pattern works. Synthesis's own T also needs VL-band × sex × age shares, and resistance shares by band.

**H → interventions and measurement:**
- `cd4` is true CD4; measured CD4 (`sd_measured_cd4` = 1.7 on the √ scale) is interventions'.
- `who_stage`: WHO3/TB and WHO4/ADC events per period, ever-WHO4. `newly_symptomatic` = an ADC, TB or WHO3 event this period.
- `on_art` = `onart`.
- `suppressed` = VL < log10(1000) for the cascade, and `vl` itself for VL tests with error (L11861).
- Also `nactive`/resistance (switching, resistance tests), `adh` (interruption reads it), `c_tox` (switching, interruption).

**Interventions → H:**
- `start_art(uids, arm)`, where `arm` must be a **regimen** (e.g. TDF+3TC+EFV; TDF+3TC+DTG from `reg_option` 120/125 in 2019.5/2021, L2789–2791), not suppressive/non-suppressive. That widens the interface. For swaps, EMOD's (multiplier, days to suppress) and Optima's (suppressed or not) arms could map to "a regimen with `nactive` ≥ 3 vs < 3".
- `stop_art`.
- `switch_regimen` (cf. `OptimaH.switch_arm`).
- Hooks for adherence boosts (alert, SW programme, POC VL) and prophylaxis (co-trimoxazole, TB, cryptococcal).

**H → population:** HIV deaths, and a **relative background death rate** for people with HIV (×1.5–3 off ART, ×1.1–1.5 on ART). This hook is new.

**ART effect sizes (decision 1).**
- Synthesis has almost none explicitly: ART's benefits come through VL (infectiousness, CD4, death). The only explicit factors are `ind_effect_art_hiv_disease_death` 0.6, the on/off-ART non-AIDS death multipliers and `tr_rate_undetec_vl`. These sit in the disease, which favours the "disease" option.
- For analysis 32's lever: Synthesis's values are `tr_rate_undetec_vl` (suppressed) and the VL band (not suppressed). Imposing EMOD's or Optima's numbers means overriding the band value for people on ART, cleanest as an optional H parameter.

## 5. What Malawi's Figure 3A needs

**Keep:**
- untreated VL/CD4 and primary infection;
- CD4/VL-driven death with the ART factor;
- the on-ART VL table;
- adherence (per-person class + per-period draw, with the age/sex overrides). It sets the suppressed share on ART, which drives the "on ART" source share;
- interruption rebound;
- `nactive` from regimen and resistance.

**Reduce:**
- resistance to NNRTI (K103N/Y181C/G190A collapsed), M184V, K65R, INSTI (one flag); TAMs and PIs kept only for second line, or simplified;
- transmitted resistance, which matters mainly in the NNRTI era (Malawi about 2004–2019).

**Switch off or hold fixed:**
- toxicity (at most a constant adherence decrement);
- opportunistic-infection subtypes (one hazard) and prophylaxis;
- CVD/hypertension, COVID, liver;
- X4 (or keep; it's cheap);
- cab/len/islatravir and PrEP resistance (unused in Malawi in the period);
- MSM/PWID.

**Unsure:** how much resistance moves Figure 3A's shares. It acts through the unsuppressed share on first-line EFV before 2019. A run with resistance off but adherence kept would show it. Most of the on-ART effect probably comes from adherence and `tr_rate_undetec_vl`.

## 6. Difficulty

| Mechanism | Difficulty |
|---|---|
| Untreated natural history | S |
| On-ART table | M |
| Adherence | M |
| `nactive` / regimen | M |
| Full resistance | L (reduced: M) |
| Toxicity | M (skip) |
| WHO / ADC / death | M (collapsed: S) |
| Non-AIDS death hook | S, plus an interface change |
| MTCT counters | S |
| CVD | L (skip) |

A reduced H is M; a faithful H is L.

## Risks

1. **Per-partner-quarter, VL-banded infectiousness with mean-field partners** doesn't match the per-act, per-source interface. Synthesis's own T needs population VL-band shares from H; with a network, a per-act conversion is newly introduced.
2. **Parameter draws:** results depend on per-run sampled parameters (adherence pattern, `tr_rate_undetec_vl` with 70% exactly 0, `fold_tr`, `gx`, `fx`). Without the published Malawi sets there's no reference.
3. **Regimen arms:** `start_art` needs regimens. Failure and re-suppression are entangled with adherence redrawn each period. Splitting them by decision 2 is a judgement call; the alert-driven boost is on the boundary.
4. **Non-AIDS mortality:** raised for people with HIV inside the disease (×1.5–3 off ART), and 15% of HIV-hazard deaths labelled non-WHO4. It needs a new H → population hook and a shared definition of HIV death.
5. **Order and lags:**
   - VL uses `nactive_tm1`;
   - resistance acts a period later;
   - `vg1000` is lagged in CVD;
   - transmission uses the previous period's summaries.

   Easy to get subtly different at dt = 0.25. Another dt would need the ts1m rescalings.
6. **Resistance scope:** 26 mutations with per-drug rules, the largest single piece of work, with no counterpart in the other models. Its effect on Figure 3A is unknown until tested with it off.
7. **MTCT form:** Synthesis has no infected children. Decision 4's mother–child link would add something new: harmless for adult incidence, but to be labelled newly introduced.

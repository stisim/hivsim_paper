# Synthesis′ core: the interfaces between parts (exploration)

*13 Dec 2026, branch `synth-explore`. A working contract so the parts can be prototyped in parallel; updated the same day when the parts were first run together (the decisions are under "Integration"). Expect it to change. Target code: `~/ext/synthesis_figshare/hiv_synthesis_MLW21Jan25.sas` + `malawi_parameters.sas` (`synthesis/pmed_2026.md`). Its line numbers differ from `core`'s, which the inventories cite.*

**General**
- Code lives in `models/synthesis/v4/`, on Starsim 4.0.1 / STIsim 2.0.0 (env `hp_v4`). Module files are named `synth_*.py` so that they don't clash with EMOD′'s and Optima′'s (`hiv.py`, `network.py`, …) when the swap runner puts each model's folder on the path; `components.py` (loaded by file path) assembles them.
- The time step is 3 months (dt = 0.25 years), as in Synthesis.
- Parameters keep their SAS names. Each module takes a `pars` dict from `synth_pars.sample()` (below), plus its own overrides. `components.make_sim()` draws one run's parameters and passes the same dict to every module; each module's `DEFAULTS` (modal or Malawi values) only fill names the draw lacks, or serve a module made on its own.
- The aim is equivalence in distribution to Synthesis at Malawi settings, not exact random-number matching.

## Parameters: `synth_pars.py`

- `prior()`: every run-level draw of the SAS program (`%sample`, `%sample_uniform`, and the continuous `rand()` draws in the parameter section): name → values and probabilities, or a distribution.
- `MALAWI`: the Malawi overrides from `malawi_parameters.sas` and the inline `country='Malawi'` branches. Note where a Malawi value is itself redrawn.
- `sample(rng, country='Malawi') -> dict`: one run's draw, in the SAS order where that matters.
- `fixed()`: values set without a draw.

## Population: `synth_population.py`, `SynthPop` (an `ss.Demographics`)

- Cohort entry at 15: people created at the start with ages −76 to +65 from the Malawi `inc` table; people below 15 stay inactive.
- Ageing by 0.25 a year per step.
- Other-cause deaths by the sex × age × year table, with the HIV-positive multipliers supplied by the disease (`hiv.rel_death_other`).
- Pregnancy and breastfeeding: states `pregnant`, `ti_pregnant`, `breastfeeding`, `parity`, `want_no_more`. Pregnancy reads partner states from the network (`newp`, `ep`). No child agents.

## Network: `synth_network.py`, `SynthPartners` (an `ss.Network`, name `synth_partners`)

**Per-person states:**
- `newp` (new condomless partners this step) and `newp_tm1`;
- `age_band_newp`;
- `ep` (long-term partner, 0/1) and `ep_type`;
- the virtual long-term partner: `epi`, `epdiag`, `epart`, `epvls`, with their `_tm1` values;
- `sw` (selling sex), `life_sex_risk`, `rred` terms.

**Population totals of the previous step** (`self.totals`, a dict) feed partner prevalence, VL mix, balancing and proportional attribution. They are computed at the end of each step, as Synthesis does.

**Edges:** one-step edges from source agent (`p1`) to the person (`p2`), one per new partner drawn as an agent (traced mode), with `kind` (0 new partner).

## Transmission: `synth_transmission.py`, `SynthT` (an `ss.Disease`, name `synth_t`)

- Per partner per quarter, by the source's VL band: H's `infectiousness`, with Synthesis's acquisition multipliers (sex/age, STI, circumcision, PrEP).
- Two modes:
  - `proportional`: as Synthesis, partners from totals, source cascade status drawn from totals;
  - `traced`: partners are agents drawn from the activity-weighted pool, the source being that agent.
- Records each infection's route (new partner / long-term partner), the source's VL band, and its cascade status (undiagnosed / diagnosed naive / on ART / off ART), as Synthesis's `I_*`.

## Disease: `synth_hiv.py`, `SynthHIV` (an `ss.Disease`, name `hiv`)

**States:**
- `infected`, `primary`, `ti_infected`;
- viral load: `vl` (log10), `vset`, `vmax`;
- CD4: `cd4`, `cmax`, `cmin`;
- treatment history: `onart`, `naive` (never on ART), `toffart`, `tcur`;
- `regimen` (code), `nactive`, `artline`, `linefail`;
- reduced resistance: `r_nnrti`, `m184v`, `k65r`, `insti`;
- adherence: `adhav`, `adhvar`, `adh`;
- events of the last `step()`: `who3` (any WHO3, TB included), `tb` (a TB event), `adc` (a WHO4 event); and `dateaids`;
- `alert_resp`: each one's response to a VL alert (0 none, 1 six months, 2 permanent).

**Methods:**
- `infect(uids, source=None, route=None, tdr=None)`;
- `vl_band(uids, lag=1)` (1–6; 6 = primary; last period's, or this period's with `lag=0`);
- `infectiousness(uids)` (per partner per quarter);
- `chronic_infectiousness()` (decision 7: the band of mean `vset`, 0.03·`fold_tr`);
- `start_art(uids, regimen)`, `stop_art(uids)`, `switch_regimen(uids, regimen)`;
- `boost_adherence(uids, until)`;
- `rel_death_other(uids)` (multiplier on other-cause death).

HIV deaths go through Starsim's death requests.

## Interventions: `synth_cascade.py`, `SynthCascade` (an `ss.Intervention`)

**States:**
- `registd` (diagnosed), `ever_tested`, `ti_last_test`, `hard_reach`;
- `visit` (in care), `lost`;
- `art_strategy` (guideline adopted, per person);
- measured-CD4 history;
- `ti_v_alert`, `vl_fail`.

**What it does:**
- Testing: general, symptom-driven (reads H's events), ANC (reads pregnancy), self-testing, sex workers.
- Loss at diagnosis, loss and return, eligibility and initiation.
- Interruption and restart (reads `hiv.adh`).
- VL monitoring (alerts call `hiv.boost_adherence`; failure → `switch_regimen`).
- Regimens by year; VMMC; PrEP as coverage.
- It calls H's methods and doesn't change H's states directly.

## Measurement: `synth_outputs.py`

`SynthOutputs` (an analyzer, added by `make_sim` when there is an H): each step's prevalence and incidence 15–49, `p_vl1000` (VL < 1000 among HIV+ 15–64), people 15+ alive, with HIV, diagnosed, on ART and suppressed, HIV deaths and infections, by Synthesis's definitions; `MALAWI_WINDOWS` (MLW21Jan25 23215–23221) and `passes()`; `source_shares()`, the Figure 3A categories from `SynthT`'s records (seeds left out). `run_malawi.py` runs sets of draws and seeds.

## Integration (13 Dec, the first end-to-end runs)

**Order in a step** (Starsim's loop; `make_sim` puts SynthT before SynthHIV among the diseases):
1. `start_step`: H draws newcomers' traits; the network keeps who is infected and last period's events (`adc`); SynthT keeps each source's cascade status (traced mode).
2. SynthPop: entries at 15, other-cause deaths (reading `hiv.rel_death_other`).
3. `hiv.step_state()`: Synthesis's natural history of this quarter, from last quarter's values only (`_tm1`): VL, CD4, adherence, the on-ART table, new mutations. It no longer clears last quarter's events.
4. SynthPartners: newp, sex work, ep, the virtual partner; own infectiousness toward the long-term partner from `hiv.infectiousness()` (now read here, after step 3 has set `vl_tm1`, not in `start_step`, where it was two quarters old).
5. Interventions: `SynthConception` (pregnancy, after the network), then `SynthCascade` (the tail of last quarter, then this quarter).
6. Diseases: `SynthT` (infections, by last quarter's VL band; seeding at `startyr`), then `hiv.step()` (resistance of the current regimen, clearing last quarter's events, this quarter's WHO3/TB/ADC and HIV deaths, MTCT counters).
7. Analyzers; then the network's totals for the next step (`finish_step`), by this quarter's VL band (`vl_band(lag=0)`, Synthesis's `s_*` of the quarter, which are next quarter's `t_*`).

**Clock.** H's `step_state` at y is Synthesis's natural history of quarter y. The cascade at y does Synthesis's monitoring tail of quarter y − 0.25 (VL and CD4 measured from H's `vl_tm1`, `cd4_tm1`; WHO events of H's `step()` at y − 0.25) and then Synthesis's cascade of quarter y. Since H's natural history reads only `_tm1` values, ART started, stopped or switched at y acts from H's `step()` at y and `step_state` at y + 0.25, as in Synthesis. The one lag left: a VL alert raised in the tail boosts adherence a quarter later than in Synthesis.

**Decisions on the interfaces:**
- **Regimen codes** are the cascade's eight, now also H's (`synth_hiv.REGIMENS`): 1 ZDV/3TC/EFV, 2 TDF/3TC/EFV, 3 TDF/3TC/DTG, 4 ZDV/3TC/LPV/r, 5 TDF/3TC/LPV/r, 6 ZDV/3TC/ATV/r, 7 TDF/3TC/ATV/r, 8 ZDV/3TC/DTG. LPV/r is a PI like ATV/r (PI mutations are off). The line is H's `artline`, and the cascade's `line2`. H's own `second_line()` follows the cascade's choice.
- **`switch_regimen(uids, regimen, failed=True)`**: `failed=True` is a switch after failure (next line, `tcur` = 0); the cascade's substitutions (ZDV to TDF in 2010.5–2012.5, everyone to TLD from 2021) pass `failed=False`, which changes the drugs only, as Synthesis (9500–9572, no `tcur=0`). Before, every substitution counted as a failure and restarted time on the regimen.
- **Alerts and `boost_adherence(uids, until=None)`**: H owns the response (S2): its `alert_resp`, drawn at entry, and the permanent response's `adhav` = 0.9. The cascade calls `boost_adherence(first_alerts)` without `until`, and reads `hiv.alert_resp` for the restart rates (its own draw is kept only for an H without one). "Six months" is the next two `step_state()`s: the boost holds while the year at `step_state()` is ≤ the call's year + 0.5; `until`, on that clock, overrides. (The cascade used to pass the tail's year + 0.5, a quarter short, and to draw the response a second time.)
- **Events**: `who3` is any WHO3 event (TB included), `tb` a TB event (a new TB episode, at the hazard each quarter), `adc` a WHO4 event; they are set in H's `step()` and stay until its next `step()`, so the network (`start_step`, step 4) and the cascade (step 5) read last quarter's as Synthesis's `_tm1`. Before, `step_state()` cleared them before either read them, so there was no symptom-driven testing, clinical failure or ADC-driven return.
- **Sources**: `infect(uids, source, route, tdr)`: `source` ≥ 0 is an agent, whose majority mutations are transmitted; −1 is a partner drawn from totals or the virtual long-term partner, whose mutations are drawn from `tdr`. SynthT passes `tdr` from the network's totals: by the source's VL band, the np-weighted share of people with HIV with each mutation (`totals['res_band']`; Synthesis's `t_prop_vlg*_rm`, cells pooled).
- **Seeding** is SynthT's (it knows newp): at `startyr` = 1989.25 (not overridden for Malawi, which starts in 1984), people 15–64 with newp ≥ 7, w.p. 0.8 (7175–7180); route 2, no source category.
- **PrEP**: the cascade offers `prep_factor(uids)` = 1 − `prep_adh` × `prep_oral_efficacy` on PrEP (6339), which SynthT applies; `prep_adh` = 0.7 is a placeholder, as is the coverage.
- **Circumcision**: SynthT reads the cascade's `circumcised`.
- **The network's absolute thresholds** scale by 100,000 over SynthPop's cohort (`n_cohort`), not over the people at the start (who are only the cohort's 15+, ~7%; the thresholds were 14× too large).
- **MTCT**: H's `step()` counts births and breastfeeding of mothers with HIV from SynthPop's `mothers` and `breastfeeding` (no child agents).

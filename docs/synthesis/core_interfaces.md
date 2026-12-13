# Synthesis′ core: the interfaces between parts (exploration)

*13 Dec 2026, branch `synth-explore`. A working contract so the parts can be prototyped in parallel. Expect it to change. Target code: `~/ext/synthesis_figshare/hiv_synthesis_MLW21Jan25.sas` + `malawi_parameters.sas` (`synthesis/pmed_2026.md`). Its line numbers differ from `core`'s, which the inventories cite.*

**General**
- Code lives in `models/synthesis/v4/`, on Starsim 4.0.1 / STIsim 2.0.0 (env `hp_v4`).
- The time step is 3 months (dt = 0.25 years), as in Synthesis.
- Parameters keep their SAS names. Each module takes a `pars` dict from `pars.sample()` (below), plus its own overrides.
- The aim is equivalence in distribution to Synthesis at Malawi settings, not exact random-number matching.

## Parameters: `pars.py`

- `prior()`: every run-level draw of the SAS program (`%sample`, `%sample_uniform`, and the continuous `rand()` draws in the parameter section): name → values and probabilities, or a distribution.
- `MALAWI`: the Malawi overrides from `malawi_parameters.sas` and the inline `country='Malawi'` branches. Note where a Malawi value is itself redrawn.
- `sample(rng, country='Malawi') -> dict`: one run's draw, in the SAS order where that matters.
- `fixed()`: values set without a draw.

## Population: `population.py`, `SynthPop` (an `ss.Demographics`)

- Cohort entry at 15: people created at the start with ages −76 to +65 from the Malawi `inc` table; people below 15 stay inactive.
- Ageing by 0.25 a year per step.
- Other-cause deaths by the sex × age × year table, with the HIV-positive multipliers supplied by the disease (`hiv.rel_death_other`).
- Pregnancy and breastfeeding: states `pregnant`, `ti_pregnant`, `breastfeeding`, `parity`, `want_no_more`. Pregnancy reads partner states from the network (`newp`, `ep`). No child agents.

## Network: `network.py`, `SynthPartners` (an `ss.Network`, name `synth_partners`)

**Per-person states:**
- `newp` (new condomless partners this step) and `newp_tm1`;
- `age_band_newp`;
- `ep` (long-term partner, 0/1) and `ep_type`;
- the virtual long-term partner: `epi`, `epdiag`, `epart`, `epvls`, with their `_tm1` values;
- `sw` (selling sex), `life_sex_risk`, `rred` terms.

**Population totals of the previous step** (`self.totals`, a dict) feed partner prevalence, VL mix, balancing and proportional attribution. They are computed at the end of each step, as Synthesis does.

**Edges:** one-step edges from source agent (`p1`) to the person (`p2`), one per new partner drawn as an agent (traced mode), with `kind` (0 new partner).

## Transmission: `transmission.py`, `SynthT`

- Per partner per quarter, by the source's VL band: H's `infectiousness`, with Synthesis's acquisition multipliers (sex/age, STI, circumcision, PrEP).
- Two modes:
  - `proportional`: as Synthesis, partners from totals, source cascade status drawn from totals;
  - `traced`: partners are agents drawn from the activity-weighted pool, the source being that agent.
- Records each infection's route (new partner / long-term partner), the source's VL band, and its cascade status (undiagnosed / diagnosed naive / on ART / off ART), as Synthesis's `I_*`.

## Disease: `hiv.py`, `SynthHIV` (an `ss.Disease`, name `hiv`)

**States:**
- `infected`, `primary`, `ti_infected`;
- viral load: `vl` (log10), `vset`, `vmax`;
- CD4: `cd4`, `cmax`, `cmin`;
- treatment history: `onart`, `naive` (never on ART), `toffart`, `tcur`;
- `regimen` (code), `nactive`, `artline`, `linefail`;
- reduced resistance: `r_nnrti`, `m184v`, `k65r`, `insti`;
- adherence: `adhav`, `adhvar`, `adh`;
- events this step: `who3`, `adc`, `tb`; and `dateaids`.

**Methods:**
- `infect(uids, source=None, route=None)`;
- `vl_band(uids)` (1–6; 6 = primary);
- `infectiousness(uids)` (per partner per quarter);
- `chronic_infectiousness()` (decision 7: the band of mean `vset`, 0.03·`fold_tr`);
- `start_art(uids, regimen)`, `stop_art(uids)`, `switch_regimen(uids, regimen)`;
- `boost_adherence(uids, until)`;
- `rel_death_other(uids)` (multiplier on other-cause death).

HIV deaths go through Starsim's death requests.

## Interventions: `cascade.py`, `SynthCascade` (an `ss.Intervention`)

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

## Measurement

Later: an analyzer for Synthesis's outputs (`s_*` sums: prevalence, incidence, PLHIV, diagnosed, on ART, suppressed, deaths) and the Figure 3A categories from `SynthT`'s records, in proportional and traced modes.

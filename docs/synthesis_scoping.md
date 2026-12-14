# HIV Synthesis as a fourth model: scoping

*13 Dec 2026, for discussion. Built from a reading (not a run) of github.com/UCL/hiv-modelling: `core` at 1252894c and branches `Deaths-cascade` and `MIHPSA-Malawi`. Detail with line references is in `docs/synthesis/`:*
- *`structure_population_version.md`*
- *`network_transmission.md`*
- *`natural_history.md`*
- *`interventions.md`*

## Why

HIV Synthesis is one of the four models in Figure 3A of Bansi-Matharu et al. (2025). Its 2024 total, 22,689 new infections, lies between EMOD's 30,582 and Optima's 8,459. Like EMOD it is individual-based and its ART numbers come from individual rates, not targets. Like Optima, its partners are drawn from population totals rather than linked agents. Adding it would test whether the decomposition method extends past two ends, and it would place a third published model in the same frame.

## The model in one paragraph

**Structure.** One SAS program of about 24,000 lines. The time step is 3 months, with one row per person. Each run is one draw from a prior of about 240 parameters, kept if it passes fixed prevalence and viral-suppression windows (rejection).

**Population.** A closed cohort of 100,000 people created at the start, entering at age 15 on a fixed schedule. Births add nobody.

**Partners.** Each adult has a number of new condomless partners per quarter and at most one long-term partner. A new partner's HIV status and viral-load group are drawn from last quarter's population totals, weighted by activity. The long-term partner is a virtual partner whose state is kept on the person.

**Transmission and natural history.** Transmission is a probability per partner per quarter, by the source's viral-load band; there are no sex acts or condom efficacy. Natural history is driven by viral load and CD4, with an adherence process, 26 resistance mutations, toxicity, and HIV-related events and deaths.

**Interventions.** Testing (general, symptom-driven, ANC, self-testing), loss and return, per-person ART guidelines adopted gradually, viral-load monitoring with adherence responses, regimens by year, VMMC and PrEP.

## How it maps to the parts

| Part | Synthesis | Nearest thing we have | Fit |
|---|---|---|---|
| Population | Closed cohort entering at 15 from a table; other-cause deaths by table; pregnancy that needs a partner and produces no child | None (EMOD′, Optima′ and HIVsim all have dynamic or forced populations) | New module; swapping it changes what drives growth |
| Network | New partners: Markov count per quarter, one partner age band per quarter, partner drawn from activity-weighted totals. Long-term partner: virtual, with rule-based balancing | **Optima′ level 2** (`models/optima/v4/acts.py`, built 13 Dec): one-way, one-step contacts drawn from partner groups | New partners reuse level 2 with activity-weighted drawing; the long-term partner doesn't fit edges |
| Disease | VL-banded infectiousness per partner-quarter; VL/CD4 dynamics; adherence; resistance; toxicity; WHO/ADC events; MTCT as counters | `EmodH`, `OptimaH` behind the H interface | Reduced version: medium; faithful: large. H's interface needs regimens, VL, adherence and events |
| Interventions | Individual rates (like EMOD), no targets | The condensed cascade table | Mostly fits as rate rows, with extensions (places, an adherence column, monitoring, regimens) |
| Measurement | Figure 3A categories assigned by chance from population proportions at infection | Our source tracing (`common/transmission.py`) | Synthesis′ needs both: its proportional attribution for equivalence, true tracing for swaps |

## Findings that shape the plan

*Update, 13 Dec (`synthesis/pmed_2026.md`): the PLoS Med 2026 deaths paper deposits Synthesis's code on Figshare (Zimbabwe, `ZIM21Jan25`). Its Malawi twin `MLW21Jan25` (branch `Deaths-cascade`) differs only in the Malawi include, age table and calibration windows, and both contain the infection-source split. So the version question has a published answer without asking UCL: **Synthesis′ targets `MLW21Jan25` with `malawi_parameters.sas`.** Points 1 and 3 below still hold for the exact Lancet Global Health runs and parameter sets.*

1. **Core can't reproduce Figure 3A.** Core outputs only "diagnosed" and "diagnosed, never on ART" for the source. The on-ART vs interrupted split is in non-core code on branch `Deaths-cascade` (files `Malawi/hiv_synthesis_mlw12Jun24.sas` through `MLW27Feb25.sas`). In our reading, a few points in that code are worth clarifying with the Synthesis team (detail in `synthesis/structure_population_version.md`):
   - one counter reset names `undiag_newp` where `I_undiag_newp` might be intended;
   - one sub-category uses the proportion of another (`t_p_onart_lt6m_nvs` for > 6 months);
   - long-term partners known to be on ART are split at random between on and off ART;
   - the sums aren't limited to new infections, so flags from earlier steps may carry over, depending on the enclosing block.

   Which file and parameters produced the published figure isn't confirmed.
2. **Sources are drawn, not traced.** Because partners aren't agents, the share of infections from people on ART is the population's share among sources with that viral load, drawn after the fact. Once partners are real agents (in Synthesis′), sources can be traced. The difference between drawn and traced attribution is itself a result, and a caution about Figure 3A.
3. **There is nothing to run here.** There is no SAS, no Python port, and random numbers are unseeded (a fixed-seed copy was added in Nov 2026). Verification has to compare distributions against UCL's accepted runs. SAS OnDemand for Academics (free) could probably run small populations.

## Points to clarify with the Synthesis team

From our reading of `MLW21Jan25` and `malawi_parameters.sas` (read, not run; we may have misread). Synthesis′ follows the SAS as we read it unless noted; detail and line references are in the linked notes.
- **The 2021 in-loop redraw of `ych_risk_beh_newp`/`ych2_risk_beh_newp`** (3321–3323) sits inside a `*` comment; SAS would still run the macro calls, making the factor per-person, per-quarter noise rather than a run-level trend. Are these lines run, and which trend is intended? This matters most for 2020–24 incidence (`synthesis/pars.md` point 5, `synthesis/first_run.md`).
- **`altered_adh_sec_line`** (used at L9424/L9489) is not assigned a value in the file; is it set elsewhere? Synthesis′ uses 0 by default, with `sas_missing_adh_sec_line=True` to follow the SAS as read (`synthesis/synth_hiv.md`).
- **`prob_stop_breastfeeding_yr2`** is not assigned a value (line 199 samples into `_yr1` again); is it set elsewhere? (`synthesis/pars.md`, `synthesis/population_check.md`).
- **The CD4 floor after interruption** (L9147) and `cd4 = cd4_tm1 + cc_tm1` (L11001); `zero_3tc_activity_m184` with K65R rather than M184V (L12031) (`synthesis/synth_hiv.md`).
- **Smaller points:** the reuse of the step's earlier `e` in the men's ≥10 branch (3624); `abp` in the SBP ≥ 180 branch (3206); the pregnancy draws with 2 or more new partners (4484–4496); the Malawi include's order relative to derived parameters, and the commented-out `fold_change_in_risk_base_rate` (MW 39) (`synthesis/network_transmission.md`, `synthesis/population_check.md`, `synthesis/pars.md`).
- **The infection-source split** (finding 1 above; `synthesis/structure_population_version.md`, Risks 1).
- **SAS 3321–3323, the evidence so far** (analysis 43): read as executed, Synthesis′'s accepted runs give 26.1k new infections in 2024; the run-level trend gives 35.0k; the published figure is 22,689. The executed reading fits better, but only UCL can say which is intended.
- **Partner weights from the previous quarter.** New partners are drawn in proportion to their newp of the previous quarter (`t_` = previous `s_`). For someone in primary infection, that is the quarter in which they were infected, when their newp is about 1.7× what it is a quarter later. In Synthesis′ this puts about 58% of 2020–24 transmissions in primary infection. Is this intended? What share do UCL's runs attribute to primary infection (`vl_source` = 6, `ep_primary`)? (analysis 43)
- **The long-term partner infected this quarter** (`epi_tm1` = 0, L6416) transmits at `tr_rate_primary`. In Synthesis′ that is 60% of long-term-partner transmissions; with the chronic rate instead, 2024 infections are 22% lower. Is "primary" intended for the quarter the virtual partner's infection is first drawn? (analysis 43)
- **Cohort size.** With about 31 people seeded at 100,000, a 4× cohort gives 29% fewer infections and 27% fewer HIV deaths in 2024, not just less noise. Do UCL's accepted Malawi runs all use 100,000, and do they see a dependence on size? (analysis 43)
- **HIV deaths and failure on ART.** Synthesis′'s HIV deaths are about 0.64× the published level in every status at death. What are the share of people on ART with VL ≥ 1000 and the deaths per 100 person-years on ART in UCL's accepted runs? (analysis 43)

## Decisions it would need (beyond those of 13 Dec)

- **S1. Unit of exposure.** Synthesis is per partner per quarter; our disease part is per act, with condom use on the network and condom efficacy in the disease (decided 13 Dec). Either:
  - (a) Synthesis′'s disease gets an acts-per-partner assumption (newly introduced), or
  - (b) the network tells the disease each exposure's acts and condom use, and Synthesis's network says "one exposure, no condoms, a per-quarter probability".

  Proposed: (b), so Synthesis′ stays itself and the conversion lives in the network.
- **S2. Who owns adherence.** One per-person adherence trait sets viral suppression (disease) and dropout, return and interruption (interventions), and viral-load alerts write into it. That shared trait links the "on ART" and "interrupted" shares. Proposed: the disease owns it; interventions read it and can act on it, as with failure in decision 2.
- **S3. Regimens vs arms.** Synthesis starts ART on a regimen, and suppression emerges from adherence, regimen and resistance. EMOD′, Optima′ and HIVsim start people on a suppressive or non-suppressive arm. Swaps need a mapping both ways, e.g. regimen with full activity ↔ suppressive arm.
- **S4. The virtual long-term partner.** It can't be an edge. Either:
  - (a) a new "exposure list" interface (for each susceptible person, exposures with source attributes, from real or virtual partners), or
  - (b) a Synthesis-equivalent level that pairs real agents, treated as newly introduced (cf. Optima's level 3).

  Proposed: (a) for Synthesis′ itself, (b) for swaps.
- **S5. Population and MTCT.** Synthesis has no births and no infected children. Decision 4 (MTCT over a mother–child link) would add something Synthesis lacks. Proposed: MTCT counted without child agents in Synthesis′, labelled; a population swap labelled as changing what drives growth.
- **S6. Clients and decision 5.** Synthesis has sex workers but no clients. Proposed: once its new partners are edges, "had an edge to a sex worker this quarter" defines clients.

## Steps

**0. Ask UCL** (now; nothing else is reliable without it):
- the file, commit and parameter include behind the published Malawi Figure 3A;
- the accepted runs' outputs (sampled parameters, quarterly sums, `s_I_*` source counts) and accepted run IDs;
- how the on-ART/interrupted split was made, and the points listed above;
- ideally, a few fixed-seed runs at Malawi settings.

**1. Synthesis′ as agents, reduced, equivalent in distribution.** Each module is checked against UCL's runs (prevalence, incidence, PLHIV, on ART, suppressed, deaths, Figure 3A shares, by year).
- Population: cohort entry, other-cause deaths, pregnancy, breastfeeding.
- Network: new partners on level-2 machinery with activity weighting and Synthesis's one-quarter lag on totals; the long-term partner as a virtual partner state.
- Disease: untreated VL/CD4, primary infection, the on-ART VL table, adherence, reduced resistance (NNRTI, M184V, K65R, INSTI), interruption rebound, collapsed WHO/ADC/death, MTCT counters.
- Interventions: the testing routes, loss and return, guideline adoption with measured CD4, monitoring with alerts, regimens by year, VMMC, and PrEP as coverage.
- Measurement: Synthesis's proportional attribution, and true tracing.
- Toxicity, CVD, liver, COVID, MSM and PWID are off, unless step 0's runs show they matter; each switched-off piece is checked as a sensitivity.

**2. Swappable parts.**
- Decisions S1–S6.
- The cascade expressed as table rows (with the extensions in `interventions.md` §3).
- The H interface widened (regimens, VL, adherence, events).
- An "exposure list" interface if S4(a).

**3. Swaps.**
- First Synthesis′ ↔ Optima′, the closest pair: both use one-off contacts drawn from population totals, so the network swap is mostly a change of mixing inputs.
- Then Synthesis′ ↔ EMOD′, and the full lattice.

## Effort and timing (estimates)

These are rough, from the size of each piece and how long the EMOD′ and Optima′ rebuilds took. They assume UCL's runs arrive early.

| Step | Size | Notes |
|---|---|---|
| 0 | Days to weeks of waiting | Depends on UCL |
| 1, population and network | Medium | Network reuses level 2; the long-term partner is the hard piece |
| 1, disease (reduced) | Medium | The on-ART table is mechanical but large; resistance reduced |
| 1, interventions | Medium | Many routes, each small |
| 1, verification | Medium to large | Distributional only; the drawn source attribution must be matched |
| 2 | Medium | Mostly interface work and decisions |
| 3 | Small to medium | Reuses the runner |

Overall, a reduced, verified Synthesis′ is comparable to the EMOD′ rebuild or somewhat larger. It's feasible alongside the core path only if step 0 resolves quickly. Against a 31 March submission it's tight. Two ways to keep it from putting the core analysis at risk:
- **(i)** a scoped add-on: Synthesis′'s cascade swapped into EMOD′ and Optima′ (needs only step 1's interventions part and the S2/S3 mappings);
- **(ii)** a follow-up analysis with all four models.

## Recommendation

- **Ask UCL for step 0 now.** It is cheap, it decides feasibility, and resolving the Figure 3A questions matters for how the analysis reads Figure 3A even without a fourth model.
- **Decide the scope in mid-January**, when step 0 has answered and the core path is further along.
- **Meanwhile, nothing needs building.** If anything, extending level 2 with activity-weighted partners is a small step that would also serve Optima's sensitivity analyses.

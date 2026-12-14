# Thanzi La Onse (TLO) as another Malawi model: scoping

*13 Dec 2026, for discussion. Built from a reading of Cliff Kerr's Starsim port (github.com/starsimhub/TLOmodel, branch `starsim-version`, 4be9df6e, 9 Dec 2026; `src/tlo/methods/hiv.py`, 1,349 lines) and from runs of it (`run_2026-12-13.md`, analysis 35). Line numbers are the port's `hiv.py` unless marked. TLO's own MIHPSA deaths code is UCL/TLOmodel branch `tara_mihpsa_deaths_feb2024` (3bb64087, 16 Feb 2024).*

## Why

TLO is the fourth Malawi model in the PLoS Med 2026 deaths paper and the one with the most HIV deaths (17,835 in 2025, against Optima's 4,580 and EMOD's 10,392). It is the only one of the four already on Starsim (v4.0.1 runs it; TLO's tests pass), so unlike Synthesis there is something to run today. Its HIV model is small: no partnerships, no CD4, one Weibull timer to AIDS, and ART that either halts everything (suppressed) or does nothing (not suppressed). That makes it a clean extreme for the decomposition, and a test of whether the parts survive a model without a network.

## The model in one paragraph

**Structure.** A whole-health-system individual model with a daily step. HIV, TB, demography, lifestyle (wealth, education, rural, sex work, circumcision), symptoms, care seeking and a health system (appointment capacity and consumable availability) are modules. HIV interventions are HSIs (health-system interactions) queued through the health system.

**Start.** 2010 (`baseline_year`), with HIV prevalence by age and sex from data, scaled by risk factors (`init_prevalence`, 324–336), years since infection drawn from a table, ART from 2010 coverage data (`init_art`, 347–372), diagnosis to the share who know their status (`init_tested`, 374–391). No seeding and no epidemic before 2010.

**Transmission** (`poll`, 685–711), once a year: for women, force = β · I*ₘ / (I*ₘ + S_f), where I*ₘ is the number of HIV-positive men aged 15–80 **not virally suppressed** (untreated or on ART unsuppressed) and S_f the susceptible women 15–80; and the same for men. Each susceptible is infected with probability force × an individual relative risk (`rr_of_infection`, 431–448: zero outside ages 15–48, women 1.43, circumcision 0.4, PrEP, rural 0.52, wealth and education, behaviour change after a negative test 0.75). Female sex workers get a second, independent draw at 7.8 × force. β = 0.14379 per year. Infection happens on a random day in the following year.

**Natural history** (450–470, 602–641): at infection, a time to AIDS = a Weibull time to death by age (shape 2, scale 16 years at 15–19 down to 7.9 at 45+) minus 18 months; 30% of AIDS onsets are put off by another exponential with mean 5 years (`prop_delayed_aids_onset`). AIDS means a symptom (which drives care seeking and testing) and an AIDS death after exponential(18 months) + 1 month. No CD4, no viral load, no stages; infectiousness is 1 for everyone infected and not suppressed (no acute or late-stage multiplier).

**ART biology** (in the disease's events): an AIDS onset or AIDS death due while the person is suppressed on ART is dropped (605, 624). On ART but not suppressed is the same as untreated: full progression and full infectiousness. (Table A of the paper gives 0.5–1× progression for unsuppressed people; we read 1× in the code, both in the port and in the Feb 2024 MIHPSA branch. To clarify with the TLO team.) Stopping ART while suppressed draws a fresh AIDS onset, exponential with mean 5 years (`stops_treatment`, 513–519); stopping while unsuppressed keeps the original timer.

**TB** (`tb.py`): HIV raises active TB 5× (`rr_tb_hiv`), AIDS symptoms another 26× (`rr_tb_aids`), suppression on ART lowers it to 0.35×. Active TB in anyone HIV-positive starts AIDS **even if suppressed** (`tb.py` 372–373 → `on_aids_onset` with cause TB, 605), and the AIDS-TB death that follows kills with probability 0.5 without TB treatment and 0.15 with it, **whatever the ART status** (627–641).

**Interventions** (HSIs, 998–1308): yearly testing at the year's rate × 0.75, 1.1× for the HIV-positive, never for those on ART; testing after AIDS symptoms (through care seeking), at ANC (0.95), of infants, self-testing (2023+), and on TB referral. A positive test starts ART with the year's probability (`prob_art_if_dx_updated`: 0.42 in 2010, 0.92 in 2020, 0.96 from 2024); children always. Suppression is drawn at the start, by year and age (0.78–0.91 for adults, 0.08 lower for 15–29). ART continues by refills (3 months, by group from 2021) with retention 0.95 per 3 months; 99% of those who stop come back 3 months later. With the health system on, ART drugs or appointments that aren't available stop ART too (1211–1219, 1301–1308). Viral-load tests (from 2016, every 24 months, 60% of results received, 60% sensitive) send unsuppressed people to adherence counselling, after which 58% are suppressed (1278–1295, 666–669). There is no failure from suppressed to unsuppressed. VMMC, PrEP (oral; injectable from 2025 if allowed), behaviour change after a negative test. No targets: ART numbers come out of the rates.

**MTCT** (769–779, 543–549): at birth 0.22 from an untreated (or unsuppressed) mother infected before pregnancy, 0 if suppressed, 0.3 if infected during pregnancy; 1% a month while breastfeeding if not suppressed.

## How it maps to the parts

| Part | TLO | Nearest thing we have | Fit |
|---|---|---|---|
| Population | `Demography` (2010 census by district, age, sex; other-cause deaths from tables net of modelled causes), births through `Contraception` and the maternal modules (or `SimplifiedBirths`), `Lifestyle` (wealth, education, rural, sex work, circumcision) | EMOD′'s and HIVsim's demography; Optima's forcing | Already a Starsim module set; starts in 2010 |
| Network | **None.** Mean-field force by sex, once a year, with individual relative risks (`poll`) | **Optima′ level 1** with two groups (men, women), no mixing matrix and a yearly step | Network and transmission are one function; see below |
| Disease | Weibull time to AIDS by age, then death; ART suppressed halts both; unsuppressed nothing; MTCT; TB starts AIDS | `EmodH` (also a Weibull prognosis by age at infection) behind the H interface | Small; needs a CD4 for other models' interventions |
| Interventions | HSIs with rates and probabilities, no targets; health-system capacity and consumable stock-outs | The condensed cascade table (`common/cascade/`), rate rows | Mostly rate rows; stock-outs have no row |
| TB | A second disease that raises AIDS onset and AIDS deaths, even on suppressive ART | None of our models has TB | New: a co-infection part (see "Where the deaths come from") |
| Measurement | Logs; deaths by cause; no source of infection | `common/outputs.py`, `common/transmission.py` | Sources by proportion (below) |

## Against the decisions of 13 Dec (`components.md`)

1. **Where ART's effect sits.** In TLO it's in the disease's events (an AIDS onset or death is dropped if the person is suppressed when it falls due; transmission counts only the unsuppressed). The arm (suppressed or not) is drawn by the intervention at the start, as in every model. So TLO is like Optima: biology in the disease, arm in the intervention. Either outcome of decision 1 can hold TLO: the "effect sizes" are two switches (progression halted: yes/no; infectiousness 0 or 1).
2. **Failure.** TLO has none: suppressed people stay suppressed until they stop ART. Re-suppression after a viral-load test and counselling is an intervention, which fits the decided rule. (The port notes at 668 that counselling can set an ART status for people who have since stopped ART; to clarify with the TLO team whether this is intended.)
3. **Network.** TLO's force is Optima level 1 with two groups. The level-2 construction (`models/optima/v4/acts.py`) carries over exactly: each susceptible adult gets one contact a year with an adult of the other sex drawn uniformly from the infected-not-suppressed plus the susceptible (TLO's denominator excludes the suppressed and the dead), infected with probability β × own relative risk if the contact is infectious; FSW a second contact at 7.8 β. That has TLO's expected infections and makes every source an agent. It is a one-way, one-step network with no age mixing; any partnership structure beyond it (levels 3–4) is newly introduced.
4. **MTCT** is in the disease (`on_birth`, breastfeeding), as decided. PMTCT is implicit: the mother's suppression, plus infant prophylaxis (an HSI that sets the child's PrEP flag).
5. **Sex workers.** `li_is_sexworker` from Lifestyle (women, recruited to a capped number); there are no clients, as in Synthesis (S6). "High risk" output = current FSW; clients would have to be defined.
6. **Start year.** TLO starts in 2010 from data, as Optima starts in 1990. Hybrids on TLO's population start in 2010, from TLO's initial state; hybrids putting TLO parts into EMOD′ or Optima′ would start TLO's parts from the other model's 2010 snapshot.
7. **Infectiousness relative to the untreated chronic stage.** TLO's is 1 for everyone infected and not suppressed, 0 if suppressed. Translating EMOD's or Optima's relative infectiousness into TLO: acute and late stages lose their multipliers; EMOD's suppressed 0.04 becomes 0.
8. (Optima's PMTCT and PrEP placement) does not concern TLO.

## The H interface (`swap_design.md` §2.3a)

| Interface | TLO |
|---|---|
| `infect(uids, source)` | `do_new_infection` (521–526); no source |
| `infectiousness(uids)` | 1 if infected and not suppressed, else 0; only adults 15–80 count as sources (701) |
| `cd4(uids)`, `who_stage(uids)` | **None.** AIDS symptoms are the only stage (stage 4). A CD4 has to be derived for interventions that use it (EMOD′'s eligibility by CD4 and WHO stage, Optima's lowest-CD4-first): as EMOD does, from the fraction of the prognosis elapsed (√CD4 linear over it), using TLO's Weibull time to death. This is newly introduced |
| `on_art`, `suppressed` | `hv_art != 'not'`, `hv_art == 'on_VL_suppressed'` |
| `start_art(uids, arm)`, `stop_art(uids)` | Inside the HSI (`do_at_initiation`, 1241–1261) and `stops_treatment`; would be split out of the HSI |
| HIV deaths | Events `aids_onset` → `aids_death` / `aids_tb_death`, through `Demography.do_death` |
| Life events | Births from the maternal modules or `SimplifiedBirths`; `on_birth(mothers, children)` |

TLO's `Hiv` reads `sim.demography`, `sim.lifestyle`, `sim.healthsystem` and `sim.symptommanager` directly, and TB reads `hv_inf`, `hv_art` and the AIDS symptom. So **TloH** (natural history and ART biology alone, as an `ss.Disease` with the interface above) is mostly a cut: the event queue, `days_to_aids`, `months_aids_to_death`, `on_aids_onset`, `on_aids_death`, `on_aids_tb_death`, `stops_treatment`, MTCT. Perhaps 200 lines.

## What swapping would need

**TLO's H into EMOD′ or Optima′ (TloH on their hosts).**
- TloH as above, with a derived CD4 (EMOD-style) so their cascades can stage and prioritise.
- Their T reads `infectiousness()`: TLO's is 0/1, so EMOD′'s acute and AIDS multipliers or Optima's `cd4trans` disappear when TLO's H comes in (decision 7).
- TB: either switched off (TLO's H alone, which removes most of its deaths on ART, below) or carried with TLO's H as a co-infection module that raises TB with HIV and AIDS and kills AIDS-TB cases. Carrying it means a TB part in every hybrid with TLO's H; proposed: carry it, and report the TB share separately.

**EMOD′'s or Optima′'s H into TLO.** TLO's interventions (HSIs) and TB read `hv_art`, `hv_diagnosed`, `hv_inf` and the AIDS symptom directly. A `TloHost` would put the host between them, as `EmodHost`/`OptimaHost` do: `on_art`, `start_art` (with the arm TLO draws), `stop_art`, `newly_symptomatic` → the AIDS symptom → care seeking. Medium work; the HSIs themselves stay.

**TLO's interventions as a cascade table.** Mostly rate rows (`pathways.py`):
- testing: yearly rate by year × 0.75, ×1.1 if HIV-positive, excluded on ART; symptomatic (AIDS symptom → care seeking → test); ANC 0.95; infants; self-testing;
- linkage at diagnosis: probability by year (a one-off chance per positive test, repeated at retests);
- arm at start: by year and age (with the young-adult adjustment);
- stopping: 0.95 retention per 3 months (a rate); return: 99% after 3 months (a delay row);
- re-suppression: viral-load testing → counselling → 58% (a rate row, decision 2);
- VMMC, PrEP.
- **No row** for the health system's capacity and consumable stock-outs, which stop ART and delay restarts. With the health system unconstrained (`light` configuration: all consumables, no appointment limits) these disappear; analysis 35 compares the two.

**TLO's "network" with another model's.** Via the level-2 contacts above, TLO's network swaps like Optima's: (1) TLO's one-contact-a-year mean field; (2) the same with another model's mixing measured by sex and age; (3) the other model's network. TLO's network has no age structure (any adult man to any adult woman), so step 1 → 2 measures age mixing; TLO's age pattern comes entirely from the relative risk (zero above 48). Note: TLO's per-person risk is a probability per year (force × RR, not 1 − exp), and exposure is yearly. A swap into a monthly per-act T needs the S1-style choice from the Synthesis scoping: proposed, the network tells the disease each exposure's unit ("one contact-year").

## Where the deaths come from

TLO's HIV deaths have four routes. Counts and shares by route are in `run_2026-12-13.md`.

1. **Untreated progression.** Weibull time to AIDS (shape 2; scale 16 → 7.9 years by age at infection, minus 18 months), then exponential(18 months). Median infection to death about 11–13 years for people infected at 20–34. 30% of AIDS onsets are put off by a further mean 5 years.
2. **On ART but not suppressed = untreated.** About 18% of adults starting in 2010 and 9% from 2020 start unsuppressed (8 points more at 15–29), progress at full speed and die "on ART". Re-suppression is slow: a viral-load test about every second year (of those refilling), 60% of results received, 60% sensitivity, then 58% suppressed — about 10% a year. With no failure the other way, this pool is fed only by ART starts. We don't find Table A's "0.5–1×" in the code (to clarify with the TLO team).
3. **AIDS-TB, regardless of ART.** Active TB starts AIDS even for the suppressed, and the AIDS-TB death kills 50% (no TB treatment) or 15% (on TB treatment) whatever the ART status. HIV raises TB 5× (×0.35 if suppressed), AIDS 26×. So suppressed people die of AIDS-TB "on ART". In TLO's Feb 2024 MIHPSA branch (the code behind the paper) this route was harsher: AIDS-TB without TB treatment was certain death, and with treatment 50% (`aids_tb_treatment_adjustment` = 0.5; `hiv_mihpsa_feb2024` `HivAidsTbDeathEvent`). The 2026 code (#1616, Feb 2026) lowered these to 0.5 and 0.15.
4. **After interruption.** Stopping while suppressed draws a fresh AIDS onset with mean 5 years (not the remaining prognosis); stopping unsuppressed keeps the old timer. 99% return within 3 months, and an onset due while suppressed again is dropped, so the risk is in the 1% who don't return, those re-starting unsuppressed, and those kept off by stock-outs or missing appointments (health system on).

Plus an **initialisation burst**: in 2010 everyone infected over 10 years earlier and not suppressed has AIDS at the start and dies within 0–17 months (`init_aids`, 393–417), so 2010–2011 deaths are far above the AIDSinfo targets in TLO's own resource file. It's gone by 2015.

**Why TLO is high against Optima.** Optima's people on ART die at band rates for those on treatment; TLO's suppressed never die of HIV except through TB, but its unsuppressed (on ART or not) die at untreated rates, and AIDS-TB ignores ART. The runs (`run_2026-12-13.md`, 2025, ages 15+, TLO's MIHPSA settings) separate the routes: unsuppressed on ART, non-TB, 47%; interrupted 34%; AIDS-TB 19% (most of it in suppressed people); before ART 3%. And the health system's constraints (stock-outs and appointment limits, which interrupt ART) add 55% to the deaths: 16,600 against 10,700 with the health system unconstrained. So the candidate levers for the deaths gap, each swappable: (i) mortality when unsuppressed on ART (TLO: as untreated), (ii) AIDS-TB ignoring ART, (iii) what happens on stopping ART (a fresh 5-year AIDS onset), and (iv) interruptions from the health system.

## Sources of new infections (Figure 3A's categories)

TLO's sources aren't individuals, but its force is exactly proportional to counts: every infected, unsuppressed adult of the other sex contributes equally (no stage or activity weighting). So each year's new infections in women split over the men's statuses (undiagnosed / diagnosed never on ART / on ART unsuppressed / interrupted) in proportion to their counts at the poll, and likewise for men; suppressed people contribute nothing. This is Synthesis's and Optima′'s "drawn" attribution, but here it is exact in expectation rather than an approximation, because TLO has no heterogeneity on the source side. With the level-2 contacts the same shares come out traced. `run.py` records the counts at each poll; "interrupted" = not on ART but with a past ART start date (`hv_date_treated`).

## Decisions it would need

- **T1. TB.** Carry TLO's TB with TLO's H (a co-infection part present in every hybrid with TLO's H), or switch it off (and lose TLO's main route to deaths on suppressive ART)? Proposed: carry it, report the AIDS-TB deaths separately, and run TLO's H without TB once as a sensitivity.
- **T2. Health system.** TLO's own MIHPSA runs had appointment limits (mode 1) and default consumable availability; stock-outs interrupt ART. Proposed: TLO′ (the reference) as TLO ran it; the swap-ready form with the health system unconstrained, measured as a step of its own (as Optima's ODE → agents step).
- **T3. CD4 for TLO's H.** Derive one (EMOD-style, from the prognosis), newly introduced and labelled; or let other models' cascades fall back to WHO stage (AIDS symptom) only.
- **T4. Which TLO.** The paper's TLO is probably the Feb 2024 MIHPSA branch (AIDS-TB harsher; `rr_fsw` 25 rather than 7.8; PrEP 0.05/0.5 retention). Cliff's port is TLO's 2026 master. Either accept the port as TLO′ and record the differences, or set the port's parameters back to Feb 2024 (most are parameters; the AIDS-TB death needs `aids_tb_death_rate_no_tb_treatment` = 1.0 and `..._with_tb_treatment` = 0.5).
- **T5. Clients** (decision 5), as Synthesis's S6.

## Effort (estimates)

| Step | Size | Notes |
|---|---|---|
| TLO′ reference (the port, at TLO's settings) | Done | Analysis 35; to confirm against the paper with T4 |
| Level-2 contacts for TLO's force | Small | Reuses `acts.py`'s construction; check equivalence in distribution |
| TloH (with a derived CD4) behind the H interface | Small to medium | A cut of `hiv.py`; TB stays its own module |
| TloHost so other H's run under TLO's HSIs | Medium | |
| TLO's interventions as table rows | Medium | Stock-outs excluded (T2) |
| Swaps with EMOD′ and Optima′ | Small | The runner exists |

TLO is much cheaper than Synthesis: it runs, it's already Starsim, its HIV model is small, and no third party's runs are needed to verify it (the port itself is verified against TLO by Cliff).

## Recommendation

- **Use TLO as a deaths case first.** The H step (TLO's H ↔ EMOD′'s and Optima′'s) is cheap and goes straight at the deaths gap: TLO's "unsuppressed = untreated" and "TB ignores ART" against EMOD's ART mortality tables and Optima's band rates.
- **Ask the TLO team (Tara Mangal)** the points below.

## Points to clarify with the TLO team

From our reading of the port and of the Feb 2024 MIHPSA branch; we may have misread.
- Which code and parameters produced the paper's Malawi numbers (the Feb 2024 branch?), and whether 17,835 counts ages 15+ (the summary script keeps 15+).
- How "interrupted" was defined for deaths. The Feb 2024 summary script has no such category; we use `hv_date_treated` set and not on ART.
- Progression on ART when unsuppressed: Table A gives 0.5–1×; we read 1× in both versions of the code. Is 1× intended?
- Adherence counselling after a viral-load test (port `hiv.py` 666–669): the port notes that it can set an ART status for people who have stopped ART since the test. Is that intended?
- The 2010 start: everyone infected more than 10 years earlier and not suppressed starts with AIDS (`init_aids`, 393–417), so 2010–2011 deaths are well above the AIDSinfo values in TLO's resource file. Is this expected, e.g. as a burn-in before the years reported?

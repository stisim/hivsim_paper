# Natural history (H), side by side: EMOD′, Optima′, HIVsim, Synthesis′, TLO (Starsim port)

*For the review meeting, 15 Dec 2026. How each model handles the disease itself, answered from its code for eight questions, and measured the same way in all five: each model's own H, driven directly with a cohort infected in 2000, never treated or given ART on fixed schedules. Names as in `docs/naming.md`. Companion to `docs/interim/art_side/art_side.md` (the cascade).*

**Which version of each model.**
- **EMOD′**: `models/emod/v4/hiv.py` `EmodH` (natural history and ART biology) with EMOD's inputs for sets 0, 25 and 50 (`inputs.load`, Daniel's two fixes). ART's effect sizes come from the campaign's `ARTMortalityTable` interventions (`cascade_host.py` `art_tables`), which the host hands to H at each start (`components.md`, decision 1).
- **Optima′**: `models/optima/v4/modules.py` `OptimaH` (analysis 26), Optima's Malawi parameters (`optima_prime.load().simpars`), on Optima′'s own people (100,000 agents in 1990, steps of 0.02 years).
- **HIVsim**: STIsim 2.0.0's `sti.HIV` with the defaults of its natural history (`models/hivsim/components.py` `make_H` changes only transmission and seeding), and `sti.ART` as the holder of ART's biology with EMOD's ART mortality table (`make_art(..., mortality=True)`). Paths below are in STIsim's package (`stisim/diseases/hiv.py`, `stisim/interventions/hiv_interventions.py`).
- **Synthesis′** (first-draft translation): `models/synthesis/v4/synth_hiv.py` `SynthHIV` with its Malawi defaults (`DEFAULTS`, 63–115), run on its own.
- **TLO port** (TLO (Starsim port)): `~/ext/TLOmodel/src/tlo/methods/hiv.py` (branch `starsim-version`, unmodified), with `ResourceFile_HIV/parameters.csv` ("par N" is its line N) and `tb.py` for TB.

## The grid (for a slide)

| | EMOD′ | Optima′ | HIVsim | Synthesis′ | TLO port |
|---|---|---|---|---|---|
| **What it tracks** | Prognosis (time to death) drawn at infection; CD4 and stage follow from it | 6 CD4 bands, moved by rates | Acute, latent, falling stages; CD4 from the stage | Viral load and CD4, each quarter | A timer to AIDS, then to death; no CD4 or viral load |
| **Untreated: median years to HIV death, infected at 20–24 / 30–34 / 40–44** (measured) | 12.4 / 10.2 / 8.2 | 10.9 / 11.2 / 11.1 | 12.8 / 12.8 / 12.8 | 14.0 / 10.8 / 9.0 | 14.7 / 11.7 / 9.7 |
| **Acute infectiousness** (× own chronic) | ×26 for 2.9 months | ×5.6 for about 3 months (mean stay 0.24 years) | ×5.3 for 1.7 months | ×5.3 for one quarter, then by viral load | ×1 (none) |
| **Late infectiousness** | ×10 in the last 9 months | ×3.5 at CD4 50–200, ×7.2 below 50 | ×8 below CD4 200 | Rises with viral load (×2–3.3) | ×1 |
| **Share of an untreated infection's infectiousness in its first 6 months** (measured) | **29%** | 6% | 8% | 9% | 4% |
| **Suppressive ART: infectiousness / HIV deaths per 100 PY in year 1** (started 5 years after infection; measured) | 0.04 after a 6-month ramp (measured 0.08–0.09) / **8.6** | 0 / 1.0 | 0.01 after a 6-month ramp / 1.2 | 0.04–0.09 (by viral load) / 0.5 | 0 / 0 |
| **Non-suppressive ART: infectiousness / deaths in year 1** | 0.65 (measured 0.72–0.76) / **22** | 0.5 × band (measured 1.03–1.12) / 1.8 | 0.65 / 2.8 | adherence < 0.5: VL near its maximum (0.8–1.7) / 1.4 | 1, as untreated / 5.3 |
| **Failure and resistance on ART** | A timer: 9 months before the death drawn at ART start, AIDS stage with no ART effect | None in H (2%/yr failure is in Optima's cascade) | None (rates 0) | Adherence each quarter; mutations by drug; resistance raises viral load | None |
| **After a stop** | New prognosis from age now, shortened by CD4 decline already done; median 7.9 years to death | Back to the untreated band rates from the band reached; median 8.8 years | CD4 falls linearly to 0 over a time set at the stop (sd 10%), then death; median 5.7 years, none alive at 10 | Viral load back to its peak; CD4 falls 200 in the first quarter; median 6.3 years | New AIDS onset after Exp(5 years) (or the original, if sooner); median 5.0 years |
| **MTCT** (decision 4: disease) | At birth 0.30; × 0.033 on ART (any arm); no breastfeeding | In births: 0.30 per birth (breastfeeding mix); × 0.1 with PMTCT; mothers on ART counted twice | Pregnancy 0.025/month × mother's infectiousness; breastfeeding not in the Malawi config; × 0.04 on ART | By viral load at birth (about 0 at VL ≤ 3, 0.25 at 3–4, 0.5 at 4–5, 1 above 5) and in breastfeeding | 0.22 untreated or unsuppressed, 0 suppressed, 0.30 if infected in pregnancy; breastfeeding 0.01/month |
| **Coinfections** | STI flag ×5.5 transmission and acquisition (in T) | None in Optima′ (Optima has a TB death factor) | None in this configuration | TB as a WHO3 event (HIV death ×2); STI flag ×2 acquisition | TB module: HIV ×5, AIDS ×26 TB risk; TB triggers AIDS and AIDS-TB death, even when suppressed |

Figures (made by `make_figures.py`, from `measure.py`'s tables):
- `figures/nat_hist_survival.png`: untreated survival from infection, by age at infection;
- `figures/nat_hist_infectiousness.png`: relative infectiousness by time since infection, untreated;
- `figures/nat_hist_art.png`: HIV death rate by time on ART (suppressive, non-suppressive) and by time since stopping;
- `figures/nat_hist_cd4.png`: CD4 by time since infection, untreated and with a 2-year ART episode.

## 1. Stages and state

| | What is tracked, and what drives progression | Age | Code |
|---|---|---|---|
| **EMOD′** | At infection a **prognosis** (days to HIV death) is drawn. Everything else follows from it. √CD4 falls in a straight line from √541 to √32 over the prognosis. Acute is the first 2.9 months, AIDS the last 9 months, latent between. WHO stage comes from the share of the prognosis done (three Weibull shares, drawn per person). First symptoms come a Weibull time (scale 618 days, shape 0.5) before death. | Adults: Weibull, shape 2, scale 21.18 − 0.2717 × age (age capped at 50). Children under 15: 57% rapid (exponential, 1.52/yr), the rest Weibull (median 16 years, shape 2.7) | `hiv.py` `draw_prognosis` 124, `untreated_timers` 146, `who_stage` 245, `progress` 258 |
| **Optima′** | Six CD4 bands (acute, > 500, 350–500, 200–350, 50–200, < 50). Progression is a rate per band (mean stay 0.24, 0.95, 3.0, 3.74, 1.5 years; none from < 50), with HIV death per band at the same time (0.36%, 0.36%, 0.58%, 0.88%, 5.9%, 32.3% per year), as one competing draw. CD4 is a value inside the band, fixed per person. WHO stage and AIDS are read from CD4 (AIDS = band below 200). | None | `modules.py` `OptimaH.init_pre` 537, `draw` 667, `cd4` 620; `ModulesHost.who_stage` 865 |
| **HIVsim** | Declared stages: acute (lognormal, mean 1.7 months), latent (lognormal, mean 10 years, sd 3), falling (lognormal, mean 3 years, sd 1), then death of AIDS. CD4 falls from about 800 to about 500 in acute, **stays at 500 through latent**, then falls to 0 over the falling stage. Throughout, HIV death at a rate by CD4 (0.3%/yr above 350, 0.5% at 200–350, 1% at 50–200, 5% below 50, 30% below 0; × 0.74 for women). WHO stage and symptoms are read from CD4. | None | `diseases/hiv.py` 77–79 (durations), 166 (death rates), `update_cd4` 345, `who_stage` 444 |
| **Synthesis′** | Viral load set point at infection (4.075 + 0.5·N, by age and sex), rising each quarter. √CD4 falls each quarter by an amount set by the viral load band (none below 3 log, −1.75 above 6). Clinical events each quarter are hazards from current CD4 and viral load: WHO3 (1/5 of it TB), AIDS-defining illness (WHO4), death. No stored stage beyond "ever WHO4". | Set point, its rise, starting CD4, and all clinical hazards × (age/38)^1.2 | `synth_hiv.py` `infect` 329–334, `step_state` 563–574, `step` 784–815 |
| **TLO port** | Infected or not, and on ART suppressed or not. At infection a time to AIDS is drawn: Weibull (shape 2) by age minus 18 months, with a 30% chance at each onset of a delay of Exp(5 years), repeatable. AIDS is a symptom; death follows Exp(18 months) + 1 month later. No CD4, viral load, WHO stage or acute stage. | Weibull scale 15.4 (20–24) to 7.9 (45+) | `hiv.py` `days_to_aids` 450–466, `on_aids_onset` 602–619; par 27–45 |

**What differs that matters.** Three models make progression depend on age at infection (EMOD′, Synthesis′, the TLO port); Optima′ and HIVsim don't. EMOD′ and the TLO port are timers drawn at infection, so nothing that happens later (other than ART) changes the course; Synthesis′ is driven by viral load each quarter. HIVsim's CD4 stays at 500 for a decade, so almost nobody who is tested in latent infection starts ART at low CD4 (median CD4 at a start 5 years after infection: HIVsim 501, against EMOD′ 235, Optima′ 286, Synthesis′ 258; 8 years after: 485, against 156, 219, 147). This is analysis 13's finding that HIVsim's starters are too healthy, seen from the natural history.

## 2. The untreated course

| | Infection to AIDS | Infection to HIV death | Code |
|---|---|---|---|
| **EMOD′** | AIDS stage: the last 9 months of the prognosis. CD4 < 200 at about half-way (√CD4 is linear) | The prognosis: median 12.5 / 10.3 / 8.0 years at ages 22.5 / 32.5 / 42.5 (Weibull) | `hiv.py` 124–157 |
| **Optima′** | Band 50–200 reached after about 7.9 years on average (0.24 + 0.95 + 3.0 + 3.74) | Death from the bands, mostly 50–200 and < 50 | `modules.py` 543–563 |
| **HIVsim** | CD4 < 200 late in the falling stage, about 12 years | End of the falling stage (about 13 years), or earlier at the CD4 rates | `diseases/hiv.py` 77–79, 166 |
| **Synthesis′** | First AIDS-defining illness: median 12.0 / 9.5 / 8.0 years at 20 / 30 / 40 (probe) | 2–3 years after first AIDS; 98% have one first | `synth_hiv.py` 784–815 |
| **TLO port** | AIDS onset: median 13.0 / 10.1 / 8.3 years at 20–24 / 30–34 / 40–44 (from the formula, 10⁶ draws) | AIDS onset + Exp(18 months) + 1 month | `hiv.py` 450–474 |

**Measured** (Kaplan-Meier from infection, other deaths and departures censored; `measured.csv`, `survival.csv`, `figures/nat_hist_survival.png`):

| | Median years to HIV death, 20–24 / 30–34 / 40–44 | Alive at 5 / 10 / 15 / 20 years (all ages) | Median years to CD4 < 200 (TLO port: to AIDS) |
|---|---|---|---|
| EMOD′ | 12.4 / 10.2 / 8.2 | 84% / 50% / 23% / 9% | 5.3 |
| Optima′ | 10.9 / 11.2 / 11.1 | 91% / 58% / 27% / 11% | 6.9 |
| HIVsim | 12.8 / 12.8 / 12.8 | 98% / 84% / 25% / 3% | 11.7 |
| Synthesis′ | 14.0 / 10.8 / 9.0 | 94% / 56% / 23% / 8% | 5.5 |
| TLO port | 14.7 / 11.7 / 9.7 | 88% / 62% / 36% / 19% | 10.6 (AIDS) |

**What differs that matters.** The medians are close (10–13 years overall), so total time lived with untreated HIV is not where the models part. The shapes are. HIVsim kills almost nobody in the first 5 years (2%) and almost everybody between 10 and 15; the others spread deaths over the whole course. Age matters by 4–5 years between 20 and 40 in EMOD′, Synthesis′ and the TLO port, and not at all in Optima′ and HIVsim. What "AIDS" means also differs: CD4 < 200 is half-way through EMOD′'s and Synthesis′'s course, but near the end of HIVsim's, and the TLO port's AIDS is a symptom 18 months before death. Any cascade rule written on CD4 or AIDS (eligibility, symptomatic testing, `aidstest`) therefore acts at a different point in each model's course.

## 3. Infectiousness over the course of infection

| | Acute | Chronic | Late | Code |
|---|---|---|---|---|
| **EMOD′** | ×26 for 2.9 months | ×1 (`Base_Infectivity`, 0.00104 per act in set 0) | ×10 in the AIDS stage (last 9 months) | `hiv.py` `infectiousness` 371; inputs `Acute_Stage_Infectivity_Multiplier`, `AIDS_Stage_Infectivity_Multiplier` |
| **Optima′** | ×5.6 (band "acute", mean stay 0.24 years) | ×1 for CD4 > 200 (`cd4trans` × `transnorm` 0.43) | ×3.49 at CD4 50–200, ×7.17 below 50 | `modules.py` `infectiousness` 604, `chronic_infectiousness` 610 |
| **HIVsim** | ×5.3 (normal, sd 0.5; ART-naive only) for the acute stage | ×1 | ×8 once CD4 < 200 | `diseases/hiv.py` 176–177, `stage_infectiousness` 385 |
| **Synthesis′** | Primary quarter 0.16 per partner per quarter (×5.3) | By viral load band, per partner per quarter: 0.01 (2.7–3.7 log), **0.03 (3.7–4.7, the reference)**, 0.06, 0.10 (≥ 5.7); 0 below 2.7 | Rises as viral load climbs | `synth_hiv.py` 185–186, `infectiousness` 369 |
| **TLO port** | ×1 | 1 for anyone infected and not suppressed | ×1 | `hiv.py` `poll` 701 |

All relative to the model's own untreated chronic stage, the H interface's measure (decision 7). EMOD′ and Optima′ give it as `infectiousness()` / `chronic_infectiousness()`; HIVsim as `infectiousness()` (rel_trans, 1 in latent infection).

**Measured** (mean among the untreated alive; lifetime = mean × survival, summed over 21 years, in years at the chronic level; `infectiousness.csv`, `figures/nat_hist_infectiousness.png`):

| | First 6 months | Lifetime (21 years) | Share in first 6 months | At 1 / 5 / 10 / 15 years |
|---|---|---|---|---|
| EMOD′ | 6.8 | 23.3 | **29%** | 1.13 / 1.51 / 1.87 / 2.05 |
| Optima′ | 1.8 | 32.0 | 6% | 1.31 / 2.03 / 3.64 / 4.52 |
| HIVsim | 1.6 | 21.7 | 8% | 1.00 / 1.00 / 1.97 / 3.58 |
| Synthesis′ | 1.6 | 17.6 | 9% | 0.97 / 1.38 / 1.72 / 1.90 |
| TLO port | 0.5 | 12.5 | 4% | 1 throughout |

(Among the living the means rise with time because the sickest are the most infectious and the stage multipliers accumulate; EMOD′'s mean rises from 1 as more people reach the AIDS stage.)

**What differs that matters.** EMOD′ is the outlier early: a ×26 acute stage gives 6.8 chronic-years in the first 6 months, 3.7–14 times the others, and 29% of an untreated infection's lifetime infectiousness, all of it before anyone can be diagnosed. Optima′ is the outlier late: its low-CD4 multipliers give it the largest lifetime total (32 chronic-years, against EMOD′'s 23), most of it after 5 years, when people are more likely to have been diagnosed. HIVsim's late ×8 comes still later. The TLO port has no stage effect at all. When infectiousness is carried across models relative to chronic (decision 7, analyses 27 and 29), these shapes are what moves: EMOD′'s H raises new infections and the undiagnosed share in either host.

## 4. What ART does to the body

| | Mortality on ART | Progression and CD4 on ART | Infectiousness on ART, and the ramp | Unsuppressed on ART | Code |
|---|---|---|---|---|---|
| **EMOD′** | A time to death drawn at each start from the `ARTMortalityTable` (IeDEA-SA): annual rates by time on ART (0–6, 6–12 months, 1–2, 2–3, 3+ years), age (< 25 … 45+) and CD4 at start, by sex and arm. E.g. suppressive, men 35–45, CD4 75–150 at start: 13.2, 5.7, 2.3, 1.5, 1.0 per 100 PY | CD4 recovers: +15.6·m − 0.21·m² after m months (at most +287), up to its value at infection (541), on either arm | × 0.04 suppressive, × 0.65 non-suppressive, reached linearly over 183 days from × 1 | Same CD4 recovery; the table's non-suppressive rates (about 2× suppressive after 6 months; men's 6–12-month row is 0.65/yr at CD4 75, see points to clarify) | `hiv.py` `art_death_days` 295, `go_on_art` 320, `progress` 258–291; `cascade_host.py` `art_tables` |
| **Optima′** | Band death rate × 0.23 (`deathsvl`); nothing by time on ART | Suppressed: up one band per 2.2 / 1.42 / 2.14 / 0.66 years (from 350–500, 200–350, 50–200, < 50) | 0 suppressed (`efftxsupp` 1); × 0.5 unsuppressed, times the band's factor; no ramp | Band death × 0.49 (`deathusvl`); slow moves both ways (e.g. 200–350: down 0.162/yr, up 0.053/yr) | `modules.py` 549–563, `infectiousness` 604 |
| **HIVsim** | EMOD's table for men 25–35 on suppressive ART, read at CD4 at the latest start and time since it, × age (1.0–1.32), × 0.74 for women, × 2 non-suppressive (`art_death_table`, `rel_art_death_unsupp`) | Natural history stops; CD4 rises on a logistic curve to a potential set by CD4 at first start (e.g. 500 → 846) | × 0.01 suppressive, × 0.65 non-suppressive, linear over 6 months | Same CD4 rise as suppressive; × 2 the table | `interventions/hiv_interventions.py` `emod_death_table` 410, 463–488, `cd4_increase` 653, `on_art_death_rate` 670, `trans_multiplier` 749 |
| **Synthesis′** | Clinical hazards × 0.6 on ART, and lower through higher CD4 and the viral load factor (0.2 below 3 log) | From the on-ART table by drugs active, time on regimen and adherence: viral load to about 1 log; CD4 +180 × own rise factor in the first quarter, then +30/quarter, slowing after 1, 3, 5 years, up to its ceiling | Through viral load: below 2.7 log transmits nothing (`tr_rate_undetec_vl` 0 in 70% of draws) | Adherence < 0.5: viral load about its maximum − 0.5; 0.5–0.8: about 1.2–2.5 log | `synth_hiv.py` 601–625, 660–672, 788 |
| **TLO port** | **None** while suppressed, from the first day, even with AIDS (onsets and deaths falling due are dropped) | Symptoms cleared; timers held | 0, at once | Exactly as untreated: timers run, infectiousness 1 | `hiv.py` `do_at_initiation` 1241–1261, 605, 624 |

**Measured** (cohorts started on ART 5 years after infection; HIV deaths per 100 PY; `art_mortality.csv`, `figures/nat_hist_art.png`):

| | Suppressive: 0–6 m / 6–12 m / 1–2 y / 3–5 y | Non-suppressive: 0–6 m / 6–12 m / 1–2 y / 3–5 y | Relative infectiousness, suppressive / non-suppressive (years 1–10 on ART) | CD4 after 5 years on ART (median) |
|---|---|---|---|---|
| EMOD′ | 10.6 / 6.7 / 3.4 / 0.5 | 21.8 / 22.4 / 5.8 / 1.4 | 0.08–0.09 / 0.72–0.76 | 531 (both arms) |
| Optima′ | 1.1 / 1.0 / 0.1 / 0.1 | 1.8 / 1.8 / 2.3 / 2.1 | 0 / 1.03–1.12 | 634 / 278 |
| HIVsim | 1.8 / 0.6 / 0.4 / 0.5 | 4.0 / 1.6 / 1.0 / 0.7 | 0.01 / 0.65 | 845 (both arms) |
| Synthesis′ | 1.0 / 0.1 / 0.2 / 0.1 | 1.8 / 1.0 / 2.2 / 4.7 | 0.04–0.06 / 0.9–1.4 | 575 / 312 |
| TLO port | 0 throughout | 5.7 / 5.0 / 6.2 / 8.6 | 0 / 1 | (no CD4) |

Started 1 year after infection, at higher CD4, the 20-year HIV survival is 89% in EMOD′ and 92–99% in the others. Started at 8 years: EMOD′ 12.9 deaths per 100 PY in the first 6 months, against 1.8 (Optima′), 2.5 (HIVsim), 2.8 (Synthesis′) and 0 (TLO port).

**What differs that matters.**
- **Early mortality on ART.** EMOD′'s table gives 5–10 times the others' HIV deaths in the first year of suppressive ART for the same starters, and 10 times on non-suppressive ART. Only EMOD′ and HIVsim have an excess by time on ART at all, and HIVsim's starters are at CD4 500, where the table is low. Optima′'s on-ART death is a fixed fraction of the band's; the TLO port has none while suppressed.
- **Measured infectiousness on suppressive ART in EMOD′ is 0.08–0.09, twice its nominal 0.04.** The failure timer puts each person into the AIDS stage, × 10 and without ART's effect, for the 9 months before the death drawn at ART start.
- **Unsuppressed people recover CD4 fully in EMOD′ and HIVsim.** In Optima′ and Synthesis′ they stay near their CD4 at the start.

## 5. Failure and resistance on ART

| | Failure | Resistance | Code |
|---|---|---|---|
| **EMOD′** | A timer: 9 months before the ART death drawn at start (or at once if that is sooner than the ramp), the person enters the AIDS stage: no ART effect on infectiousness, CD4 falling to 32 by the death. The arm (suppressive or not) never changes during an episode | None | `hiv.py` `go_on_art` 335–338, `progress` 279–288 |
| **Optima′** | None in H. Optima's failure (2%/yr suppressed → unsuppressed until 2020) and re-suppression by viral-load tests are cascade rows (`treatfail`, `regainvs`), applied through the host's `switch_arm` | None | `modules.py` `switch_arm` 654; table `treatfail` |
| **HIVsim** | `rate_failure` and `rate_regain` exist and are 0. In HIVsim's own cascade the share suppressed is set to data each step (`vls_coverage`) | None | `interventions/hiv_interventions.py` 496, `step_suppression` 854 |
| **Synthesis′** | Through adherence, redrawn each quarter (four classes: 80% at 0.95 ± 0.05; overrides for young men and women 20+) and the on-ART table | Mutations each quarter at a risk × mean viral load (M184V, K65R, NNRTI, INSTI); they lower the drugs active, which raises viral load; lost off drug at fixed rates | `synth_hiv.py` `draw_adherence` 635, `new_mutations` 674, `update_resistance` 729 |
| **TLO port** | None: suppressed people stay suppressed. From 2016 viral-load testing and counselling move 58% of the unsuppressed to suppressed (cascade) | None | `hiv.py` 666–669, 1278–1295 |

**What differs that matters.** Under decision 2 (13 Dec), failure belongs to the disease. Only EMOD′ and Synthesis′ have it there today. EMOD′'s is tied to mortality (every death on ART is preceded by 9 months of failure); Synthesis′'s follows adherence and resistance. Optima's failure would move from its cascade table into its H, and HIVsim would gain one (as an intervention, by the general rule of decision 2).

## 6. After interruption

| | Viral load and infectiousness | CD4 and stage | Code |
|---|---|---|---|
| **EMOD′** | Back to the stage's level at once (latent ×1, then AIDS ×10) | A new prognosis from the age now, shortened by the share of CD4 decline already done; latent, then AIDS for its last 9 months. Someone whose CD4 recovered fully starts a fresh course | `hiv.py` `go_off_art` 341 |
| **Optima′** | Back to the band's untreated level at once | From the band reached on ART, at the untreated rates (into `lost`) | `modules.py` `stop_art` 640 |
| **HIVsim** | Back to the stage's rel_trans at once (×1, later ×8 below 200) | Natural history stays stopped. CD4 falls linearly from its value at the stop to 0 over ln(CD4 at first start) × CD4 now / potential CD4 years (sd 10%), then death of AIDS; the CD4 death rates apply meanwhile | `interventions/hiv_interventions.py` `post_art_dwell` 725, `update_cd4` 643 |
| **Synthesis′** | Viral load back to its peak in the first quarter off, then the untreated rise | CD4 −200/−160/−120 in the first quarter (by viral load), −100…−60 in the next two, then the untreated rule | `synth_hiv.py` `stop_art` 408, `step_state` 576–591 |
| **TLO port** | 1 at once | If suppressed at the stop, a new AIDS onset after Exp(5 years); the original timers also stay, so AIDS comes at the earlier of the two. If unsuppressed, nothing changes | `hiv.py` `stops_treatment` 513–519 |

**Measured** (ART from 5 years, stopped at 7; `measured.csv` row `after_stop`, `art_mortality.csv`, `figures/nat_hist_cd4.png`):

| | Median years from stop to HIV death | HIV deaths per 100 PY: 0–1 / 1–3 / 3–5 / 5–10 years after the stop | Infectiousness 3 months / 2 years after |
|---|---|---|---|
| EMOD′ | 7.9 | 1.4 / 5.0 / 9.5 / 14.3 | 1.15 / 1.27 |
| Optima′ | 8.8 | 2.0 / 4.8 / 7.6 / 12.0 | 1.44 / 1.90 |
| HIVsim | 5.7 (none alive at 10) | 0.5 / 0.3 / 6.7 / 120 | 1.00 / 1.01 |
| Synthesis′ | 6.3 | 3.3 / 7.5 / 12.4 / 19.8 | 1.40 / 1.54 |
| TLO port | 5.0 | 5.6 / 13.3 / 18.3 / 21.8 | 1 / 1 |

**What differs that matters.** All five rebound to full infectiousness within a quarter, so how much the interrupted transmit depends on how many there are and for how long (the cascade: `art_side.md`, question 4), not on H. Deaths after a stop differ more: HIVsim's interrupters die on a near-fixed timer (nobody survives 10 years), the TLO port's in about 5 years, EMOD′'s and Optima′'s over 8–9 years.

## 7. Mother-to-child transmission

| | In pregnancy and at birth | Breastfeeding | By stage, and on ART | Code |
|---|---|---|---|---|
| **EMOD′** (T's code, at birth) | 0.30 if the mother is infected | Not separate | No stage effect. × 0.0333 on ART (any arm, any time on it); else × (1 − PMTCT efficacy) | `hiv.py` `EmodT.at_birth` 480 |
| **Optima′** (in births, D) | Per birth to a mother with HIV: 0.367 breastfed (56.7%), 0.205 not: 0.297 | Included in that mix | No stage effect. With PMTCT × 0.1 (`effpmtct` 0.9); mothers on ART are counted both as treated and in the PMTCT share (analysis 29: its double count) | `modules.py` `births` 330; `optima_prime.py` 91–93 |
| **HIVsim** | 0.025 per month over the prenatal network (about 20% over a pregnancy) × the mother's rel_trans | 0.005 per month in STIsim, but **no breastfeeding network in the Malawi configuration** (`make_N` adds `PrenatalNet` only) | Through rel_trans: ×5.3 acute, ×8 below CD4 200. On ART × (1 − 0.96) | `diseases/hiv.py` 73–74, 466; `interventions/hiv_interventions.py` 457 |
| **Synthesis′** (counters on the mother) | By current viral load: about 0 at ≤ 3 log, 0.25 at 3–4, 0.5 at 4–5, 1 above 5; ART started within 3 months with good adherence ÷ 10 | 0.05 per quarter × the same factors; at most one infected child per 1.5 years | Through viral load only | `synth_hiv.py` `mtct_birth` 481, `mtct_breastfeeding` 494 |
| **TLO port** | 0.22 untreated or unsuppressed; 0 suppressed; 0.30 if infected in pregnancy, whatever her ART | 0.01 per month if not suppressed; the month drawn once, at birth | No stage effect | `hiv.py` `on_birth` 769–779, 543–549 |

**What differs that matters.** Decision 4 puts MTCT in the disease. Today it is in T (EMOD′), in births (Optima′, so in D), in the disease (HIVsim, Synthesis′, the TLO port). Only HIVsim and Synthesis′ make it depend on the mother's stage or viral load. On ART: EMOD′ gives 0.01 per birth regardless of arm, Optima′ 0.03 (counted twice), HIVsim 0.04 × the in-pregnancy risk, the TLO port 0 if suppressed. HIVsim has no breastfeeding transmission in this configuration.

## 8. Coinfections

| | TB | Other STIs | Code |
|---|---|---|---|
| **EMOD′** | None | An STI flag per person (from the risk module) multiplies transmission and acquisition by 5.5 (in T, not H) | `hiv.py` `EmodT.acts` 505 |
| **Optima′** | Optima has a TB death factor (`deathtb` 2.17 × `tbprev` 0.2–0.3%); not in Optima′ (about +0.3% on HIV death rates) | None | `optima_inventory.md` |
| **HIVsim** | None | STIsim can couple other STIs through connectors; none in this configuration | |
| **Synthesis′** | A WHO3 sub-event (1/5 of the WHO3 hazard): HIV death × 2 (× 0.67 if diagnosed early); adherence − 0.1; triggers symptom testing. No TB transmission | An STI flag × 2 on acquisition | `synth_hiv.py` 796–802; `synth_transmission.py` 127 |
| **TLO port** | The TB module: HIV × 5 and AIDS × 26 on active TB risk (× 0.35 when suppressed). Active TB in anyone with HIV, suppressed or not, triggers AIDS at once and an AIDS-TB death after Exp(18 months) + 1 with probability 0.5 untreated, 0.15 treated. Analysis 35 ran with TB: 19% of 2025 HIV deaths (15+) were AIDS-TB, 1,960 of them in suppressed people | Schistosomiasis × 2.3 on women's acquisition, if present (not in analysis 35) | `tb.py` 162–187, 371–373; `hiv.py` 627–641 |

**What differs that matters.** Only the TLO port gives people on suppressive ART a route to HIV death (through TB). That route is a large part of its deaths on ART (77% of its deaths in the PLoS Med paper are on ART). The cohort runs here leave TB out of the TLO port; its course with TB would be shorter.

## What most likely drives the Figure 3A shares and the deaths gap

The shares are those of new infections in 2020 (Figure 3A: EMOD undiagnosed 38%, diagnosed never treated 4%, on ART 41%, interrupted 17%; Optima 45%, 28%, 18%, 9%). The deaths gap is EMOD′'s about 20k HIV deaths in 2020 (analysis 17) against Optima′'s 8–10k (9.8k, analysis 08); published, 10,392 against 4,580 in 2025 (PLoS Med 2026, the same ratio of about 2.2), with deaths at death in EMOD 40% on ART and 53% interrupted, and in Optima 24% undiagnosed, 27% diagnosed not on ART, 45% on ART and 3.5% interrupted.

- **Deaths on ART: EMOD′'s ART mortality table, much more than its untreated course.** Untreated, EMOD′ and Optima′ die at about the same pace (median 10.1 against 11.1 years). On ART they don't: for the same starters (5 years after infection, CD4 about 240–290), EMOD′ has 8.6 HIV deaths per 100 PY in the first year of suppressive ART against Optima′'s 1.0, and 22 against 1.8 on non-suppressive ART. About one EMOD′ starter in five is on the non-suppressive arm (`art_side.md`). EMOD′'s rates after 3 years (0.4–0.6) are also above Optima′'s (0.03–0.1). These alone make EMOD′'s deaths on ART several times Optima′'s for the same people. That is consistent with EMOD's 4.2k deaths on ART against Optima's 2.1k (published), with fewer people on ART in EMOD. HIVsim uses EMOD's table too, but its starters are at CD4 500 (its latent CD4 is flat), where the table is low: the source of its very low deaths (analysis 13).
- **Deaths among the interrupted: the cascade, with H setting the pace.** After a stop EMOD′ and Optima′ die at similar rates (median 7.9 and 8.8 years). EMOD's 53% of deaths among the interrupted (against Optima's 3.5%) therefore comes from how many interrupt and how long they stay off (`art_side.md`: 8.8% against 2.6% of person-time after a first start), not from what interruption does to the body. HIVsim's interrupters die on a timer about 5–6 years after stopping, so the few it has die predictably.
- **Deaths never on ART: Optima′'s slow linkage.** Optima's 51% of deaths among the undiagnosed and diagnosed not on ART follows its cascade (`art_side.md`, question 2). Its untreated course is not shorter than EMOD′'s.
- **The undiagnosed share of infections: EMOD′'s acute stage.** EMOD′ puts 29% of an untreated infection's lifetime infectiousness in its first 6 months, against 6% for Optima′, and all of it is undiagnosed. With infectiousness carried relative to chronic (decision 7), swapping H moves the undiagnosed share by +26 to +28 points into Optima′ and −4 to −5 into EMOD′ (analysis 29, Shapley H), and new infections by +28k to +39k and −9k to −32k. Figure 3A's own undiagnosed shares are close (38% against 45%) only because other parts offset H (analysis 27).
- **The diagnosed-never-treated share: Optima′'s late infectiousness, on top of its cascade.** Optima′'s infectiousness is weighted late (×3.5 at CD4 50–200, ×7.2 below 50; 32 chronic-years over a lifetime against EMOD′'s 23), when many of its people are diagnosed and waiting for ART. That is H's part of the split (+10.7 to +15.7 points into EMOD′, analysis 29); the cascade carries the rest (0.55–0.68).
- **The on-ART share: suppressed infectiousness and the failure timer.** EMOD′'s suppressed transmit at 0.04 nominal and 0.08–0.09 measured (the 9 months of failure before each death on ART); Optima′'s at 0. Its non-suppressive arm transmits at 0.72–0.76 after the ramp. With the lever of analysis 32 (about 12% of the on-ART gap), these are H's part of the on-ART share; who is on ART is the cascade's.

## How it was measured

- **Method.** `measure.py` builds each model as the swap runner does (`common/swaps` `build`, every slot its own) without a cascade, with transmission off (tier 2's `beta` knob at 0), and adds a cohort driver (an analyzer, so its moves take effect from the next step, as a cascade's in the step would).
  - In 2000 it infects up to 3,000 people without HIV in each of the age groups 20–24, 30–34 and 40–44 through the model's own H (`infect()`; HIVsim's `sti.HIV.infect()`).
  - It assigns each to an arm at random: untreated (half), or suppressive ART at 1, 5 or 8 years, non-suppressive at 5, or suppressive at 5 and stopped at 7. ART is given and stopped through the model's `CascadeHost` (`start_art(uids, arm)`, `stop_art(uids)`), as any cascade does. For HIVsim, `sti.ART` holds ART's states and biology with no cascade of its own (`make_art('cascade')`).
  - It records time of first CD4 < 200, death and its cause (HIV, which includes deaths on ART; or other), or leaving (Optima′'s population forcing), and each month CD4 and relative infectiousness.
- **Synthesis′** (`measure_synthesis.py`) and the **TLO port** (`measure_tlo.py`, env `hp_tlo`) are driven the same way with the same arms and recorded in the same form:
  - Synthesis′'s `SynthHIV` on its own (no population, so no deaths from other causes), quarterly. ART is TDF/3TC/DTG with each person's own adherence; the non-suppressive arm holds adherence at 0.3. ART is given from an intervention, as its cascade does: given after the disease's step, the first quarter's rebound is overwritten by the on-ART table (the order matters there).
  - The TLO port with Demography (other deaths censored), no health system interactions and no TB module. ART set as its `do_at_initiation` sets it, stopped with its `stops_treatment()`. "AIDS" for it is the `aids_symptoms` symptom.
- **Runs.** EMOD′ sets 0, 25, 50 × 1 seed (about 13,500 infected); Optima′ 2 seeds (8,900); HIVsim 40,000 agents × 3 seeds (12,600); Synthesis′ 3 seeds (13,500); TLO port 60,000 agents × 2 seeds (8,100). Each takes 0.3–5 minutes; at most 8 cores. Raw pickles in `raw_results/nat_hist_side/` (not committed).
- **Tables.** `survival.csv` (Kaplan-Meier by age group and arm), `curves.csv` (monthly mean relative infectiousness and CD4 quartiles by arm), `art_mortality.csv` (HIV deaths and person-years by interval on ART, since stopping, or since infection), `measured.csv` (medians, survival at 5–20 years, CD4 at ART start, after-stop survival), `infectiousness.csv` (lifetime infectiousness).
- The TLO port's and Synthesis′'s descriptions above draw on reading their code (TLO: `docs/tlo/scoping.md`; Synthesis′: `docs/synthesis/natural_history.md`, `synth_hiv.md`), checked against these runs.

**Points to clarify** (with each model's authors or owners; none is a conclusion):
- **EMOD**: the non-suppressive `ARTMortalityTable` for men has 0.65/yr at CD4 75 in months 6–12, against 0.20 at CD4 0–25 and 0.36 at 150. It drives EMOD′'s 22 deaths per 100 PY in the first year of non-suppressive ART. Is that intended?
- **EMOD**: CD4 recovers on non-suppressive ART exactly as on suppressive. And after a stop, someone whose CD4 recovered draws a fresh prognosis from their age then. Both as in EMOD's code (`InfectionHIV::ApplySuppressionDropout`); worth confirming with the EMOD team that this is the intended reading.
- **HIVsim**: CD4 is flat at about 500 for the whole latent stage (10 years), so people diagnosed in it start ART at CD4 500 whatever the year. After a stop, death follows on a near-fixed timer. In the Malawi configuration there is no breastfeeding network, so no postnatal MTCT. Progression doesn't depend on age.
- **Optima**: no age dependence of progression or death; the TB death factor isn't in Optima′; mothers on ART are counted twice in births (known, analysis 29).
- **TLO port**: suppressed people have no HIV mortality from the first day, even with AIDS at the start, except through TB. After a suppressed stop, the original AIDS timers still fire, so AIDS comes at the earlier of the original and the new draw.
- **Synthesis′** (our draft): the measured course matches the published description (13.2 / 10.5 / 9.2 years at 25 / 35 / 45, `synth_hiv.md`); `adh_pattern` for Malawi is described differently in `natural_history.md` (patterns 2–6) and in `synth_hiv.py` (pattern 2).

**Caveats.**
- These are the models' H on their own, without the cascade. Who starts ART when, and who stops (`art_side.md`), decides how much each of these differences counts in a full run.
- The ART schedules are fixed, so the CD4 at start comes from each model's own natural history. That is part of what H contributes, but it means "ART at 5 years" starts EMOD′'s people sicker than HIVsim's.
- HIVsim's parameter set is provisional (analysis 13). EMOD′ uses 3 of its 250 parameter sets; its natural history parameters don't vary between them, only `Base_Infectivity`.
- The TLO port ran without TB, which shortens its course and is how most of its suppressed people die.

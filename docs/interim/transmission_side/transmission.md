# Transmission, seeding and population, side by side: EMOD′, Optima′, HIVsim, Synthesis′, TLO (Starsim port)

*For the review meeting, 15 Dec 2026. How each model handles transmission (slot T), seeding (S) and population (D), read from its code, with transmission and population measured the same way in EMOD′, Optima′ and HIVsim. Synthesis′ (our first-draft translation) is measured from its stored runs, and the TLO port from analysis 35's runs and its parameters. Names follow `docs/naming.md`, slots `docs/swap_design.md` §1.1. Malawi. The network itself (who has sex with whom) has its own page: `docs/interim/networks/`.*

**Which version of each model.**
- **EMOD′** is the default build, as in `docs/interim/art_side/`: `models/emod/v4/` with Daniel's two fixes (`components.py` `FIXES`: background mortality read as intended, and `reenrol`), parameter sets 0, 25 and 50.
- **Optima′** is our Optima project (2022 Malawi) as agents.
  - **Level 1:** Optima's average force of infection by population pair, inside T (`models/optima/v4/modules.py` `OptimaT`). This is the default.
  - **Level 2:** one-off contacts by Optima's acts (`acts.py` `OptimaActs`), with transmission over them (`OptimaNetT`; analysis 34).
  - Both levels are measured here.
- **HIVsim** is STIsim 2.0.0's `sti.HIV` and `sti.StructuredSexual`, as configured in `models/hivsim/components.py`, with the provisional parameter set (`models/hivsim/reference/pars.json`).
- **Synthesis′** is `models/synthesis/v4/` in proportional mode (as Synthesis), from `hiv_synthesis_MLW21Jan25.sas`.
- **TLO port** is Cliff Kerr's Starsim port of TLO's 2026 master (`~/ext/TLOmodel/src/tlo/methods/hiv.py`), configuration `mihpsa`, as run in analysis 35.

## The grid (for a slide)

| | EMOD′ | Optima′ | HIVsim | Synthesis′ | TLO port |
|---|---|---|---|---|---|
| **1. Unit of transmission** | Per coital act over lasting partnerships; the first act that transmits infects | L1: mean-field force of infection by population pair (0.2-year step). L2: per act, a fresh partner for every act | Per partnership-step: each edge's acts that month, combined as a hazard | Per partner per quarter, no acts; new partners are drawn, not agents | Mean-field force of infection by sex, polled once a year; no network |
| **2. Per-act probability, chronic** | 0.00094–0.00104 (F→M); M→F ×2.1–4.5 by the woman's age | 0.0004 × 0.43 (F→M); M→F ×2; × a calibrated `force` per population (0.05–10) | 0.0080 (M→F); F→M ×0.5 | 0.03–0.06 per partner-quarter (VL bands 3–4), no direction | β = 0.144/yr, both ways; women ×1.43 |
| **Acute / late multiplier** | ×26 for 2.9 months; ×10 in the last 9 months (AIDS) | ×5.6 acute; ×3.5 at CD4 50–200, ×7.2 < 50 | ×5.3 for ~1.7 months; ×8 at CD4 < 200 | primary 0.16 for one quarter (×2.7–5.3) | none: every unsuppressed adult alike |
| **On ART** | ×0.04 suppressive, ×0.65 not (6-month ramp) | ×0 suppressed, ×0.5 not | ×0.01 suppressive, ×0.65 not (6-month ramp) | VL band 1 (< 500): 0 by default | ×0 suppressed, ×1 not |
| **Other modifiers** | Condoms 0.9 (edge use); circumcision 0.6; STI flag ×5.5; PrEP from C | Condoms 0.95; circumcision 0.58; STI 1 + 2.65 × prevalence; PrEP 0.95 × coverage; `inhomo` for FSW and clients | Condoms 0.9 (edge use); circumcision 0.6 (VMMC from C); no STI, age or PrEP | Women ×`fold_change_w`/`_yw`; STI ×2–3; circumcision 0.4; PrEP from C; condoms inside partner counts | Circumcision 0.4; PrEP; age 15–48 only; place, wealth, education; FSW a second draw ×7.8 |
| **3. Source of each infection** | Traced: the partner whose act infected | L1: drawn by the shares of the force, then an agent in that group. L2: traced among the act partners | Traced: the partner over the edge | Drawn: a VL band from partners' mix; no individual | None: proportional to counts of unsuppressed adults |
| **4. Seeding** | 1980.9 or 1984.9: 1.1–1.4% of Risk HIGH (current FSW and clients), part-way through their course | Optima's 1990 state: each population's shares of the 38 states (FSW 50%) | 1985: prevalence by risk group, sex and sex work (0.1–20%, ×1.08) | 1989.25: 80% of those with ≥ 7 new partners (~80 of 100k) | 2010: prevalence by age and sex from data, with time since infection and ART |
| **5. Population** | 1960.5, 36,600 agents (×100), 3 nodes; births to mothers | 1990, 100k agents; forced to Optima's population sizes; births without mothers | 1985, 10k agents (×762, WPP); births to mothers | 1984, closed cohort: enter at 15, no births as agents | 2010, 150k agents (×96.9); births to mothers |
| **6. Risk and sex work** | LOW/MEDIUM by node; HIGH while FSW or client | FSW, clients, MSM as populations | Risk groups 0/1/2 by sex; FSW, clients | Lifelong risk; new partners per quarter; FSW | FSW only (susceptible side) |

**Measured, 2015–19** (`stage.csv`, `age_sex.csv`, `growth.csv`, `other_models.csv`):

| | EMOD′ | Optima′ (L1 / L2) | HIVsim | Synthesis′ | TLO port |
|---|---|---|---|---|---|
| Sexual transmissions per person-year with HIV | 0.044 | 0.036 / 0.037 | 0.037 | 0.036 (15+) | 0.13 per unsuppressed man, 0.08 per woman |
| per person-year untreated (all stages) | 0.096 | 0.099 / 0.101 | 0.099 | | |
| Acute (primary) infection, per person-year | 0.72 | 0.36 / 0.34 | 0.59 | ~2.3 (implied) | as any unsuppressed |
| Share of transmissions from acute infection, 2015–19 (2020–24) | 18% (18%) | 15% / 14% (16% / 15%) | 15% (17%) | 51% (57%) | 0 |
| From people on ART (suppressive arm + not) | 38% (19 + 19) | 20% (0 + 20) | 18% (14 + 4) band 1 (suppressed): 0.3% | 20% (2020, not suppressed) |
| Sources who are women | 42% | 37% / 36% | 38% | | |
| Recipients: women 15–24 / men 15–24 (2015–24) | 21% / 6% | 18% / 2% | 21% / 3% | 23% / 13% | 27% / 20% |
| Population 2020, relative to WPP | 0.92 | 1.00 | 1.03 | (15+: 0.99) | 0.98 |
| Growth 2000–20, per year (WPP 2.77%) | 2.74% | 2.76% | 2.81% | 15+: 3.04% (WPP 3.05%) | 2.81% (2010–20; WPP 2.80%) |

Figures (made by `make_figures.py`):
- `figures/tx_stage.png`: transmissions per person-year by the source's stage, and the share from acute infection by period.
- `figures/tx_age.png`: who infects whom, by the source's sex and age and the recipient's age.
- `figures/tx_population.png`: the 2020 pyramid against WPP, and the total relative to WPP.

## 1. Transmission unit

| | How transmission happens | Code |
|---|---|---|
| **EMOD′** | Each step (a month), every partnership between an infected and an uninfected person has a whole number of coital acts (Poisson, with a forced first act). Each act transmits with its own probability, with a condom drawn per act. Acts are taken in random order, and the first one to transmit infects. | `models/emod/v4/hiv.py` `EmodT.acts` 495, `exposures` 508–530; network `network.py` |
| **Optima′, level 1** | No partners. Each population's chance of infection in a step comes from Optima's acts per year with each partner population (regular, casual, commercial), with every act's partner drawn at the partner population's (infectiousness-weighted) prevalence. Optima counts whole and fractional acts per 0.2-year step. | `modules.py` `OptimaT.start_step` 434–464, `step` 470–513 |
| **Optima′, level 2** | The same acts as one-off contacts: each act is an edge for one step to an agent drawn uniformly from the partner population. A person's hazard is the sum over their act edges. Reproduces level 1 within agent noise (analysis 34). | `acts.py` `OptimaActs` 42, `OptimaNetT.hazards` 175 |
| **HIVsim** | Lasting partnerships (stable, casual, one-time, sex work) carry a number of acts per step. Starsim turns each edge's acts and condom share into one hazard per edge per step, and an infection names the edge it came over. | STIsim `diseases/hiv.py` 93–96 (`sexual_beta`, `ss.peract`); `networks/mf.py` 294 |
| **Synthesis′** | No acts. Each quarter, a person aged 15–64 has `newp` new condomless partners and at most one long-term partner. The number of infected new partners is min(Poisson(newp × p), newp), where p is last quarter's newp-weighted prevalence of the opposite sex in one partner age band. Each infected partner gets a VL band drawn from that band's newp-weighted mix, and they are tried in turn. The long-term partner is a set of states on the person (`epi`, `epart`, ...), tried only if no new partner infected. | `synth_transmission.py` `partner_mix` 150–158, `step` 190–223; `synth_network.py` `update_epi` 534–607 |
| **TLO port** | Once a year, for each sex: force = β × (unsuppressed adults 15–80 of the other sex) / (those plus susceptible adults 15–80 of this sex). Each susceptible is infected with probability rr × force, on a random day in the next year. | `hiv.py` `poll` 685–711 |

**What differs that matters.** EMOD′ and HIVsim have lasting partnerships: a source keeps infecting the same partners, who saturate. Optima′ (both levels) and the TLO port mix fresh every act or poll, so a source's partners are never already infected by that source. Synthesis′ sits between them: partners are fresh draws, but its long-term partner is a state on the person. The measured untreated transmission rate is nevertheless almost the same in EMOD′, Optima′ and HIVsim (0.096–0.101 per untreated person-year in 2015–19), because each was calibrated to the same prevalence. So the unit shows up less in totals than in who transmits (questions 2 and 3).

## 2. Per-act probability by direction, and modifiers

| | Base and direction | By stage and on ART | Condoms, circumcision, STIs, age, PrEP; where each sits | Code |
|---|---|---|---|---|
| **EMOD′** | `Base_Infectivity` 0.00104 (set 0), 0.00095 (sets 25, 50) per act. M→F × the woman's age multiplier: 4.49 to age 15, falling to 2.12 at 25+ | ×26 acute (2.9 months), ×10 AIDS (last 9 months of the prognosis), else 1. ART: from 1 down to 0.04 (suppressive arm) or 0.65 (not) over 183 days; 1 once ART fails | Condom use on the edge (N); blocking 0.9 in T. Circumcision 0.6 (traditional from 1975, VMMC from C). STI flag (R): ×5.5, the larger of source's and recipient's. Age: women's multiplier (T). PrEP: efficacy from C, read in T | `hiv.py` `infectiousness` 371–378, `acts` 505, `exposures` 517–523 |
| **Optima′** | Per act: F→M (a man's insertive act) 0.0004 (`transmfi`), M→F (a woman's receptive act) 0.0008 (`transmfr`), × `transnorm` 0.43 for chronic infection. × `force` per acquiring population (calibrated: 0.05 for 85+, 0.1 for men 15–19, 2.9 for women 15–19, 0.7 for women 20–24, 6.6 for women 25–29, 9 for FSW, 10 for men 25–29) | `cd4trans`: acute 5.6, > 200 1, 50–200 3.49, < 50 7.17. On ART: suppressed 0 (`efftxsupp` 1), unsuppressed 0.5. `effdx` 0 (diagnosis changes nothing) | Condom share per population pair and act type, efficacy 0.95 (both in T at level 1; use on the edge at level 2). Circumcision 0.58. STI: 1 + 2.65 × the population's STI prevalence (12.9%). PrEP: 0.95 × coverage by population. Heterogeneity `inhomo` (FSW 1, clients 4) | `optima_prime.py` 187–205; `modules.py` 417–432, 604–608 |
| **HIVsim** | `beta_m2f` 0.0080 per act; F→M × 0.5 | ×5.3 acute (lognormal, mean 1.7 months; drawn per person, SD 0.5), ×8 at CD4 < 200. ART: suppressive × (1 − 0.99), non-suppressive × (1 − 0.35), reached linearly over 6 months | Condom use by partnership type and year on the edge (N); efficacy 0.9. Circumcision 0.6 (VMMC from C). No STI cofactor, no age multiplier (`rel_sus_age` off), no PrEP in this configuration | STIsim `diseases/hiv.py` 70–71, 175–180, 386–399; `interventions/hiv_interventions.py` 463–465 |
| **Synthesis′** | Per partner per quarter, by the partner's VL band: < 2.7 log: 0 by default; 2.7–3.7: 0.01; 3.7–4.7: 0.03; 4.7–5.7: 0.06; ≥ 5.7: 0.10; primary: 0.16. All × `fold_tr` (primary excepted), new partners × `fold_tr_newp` (0.7), plus noise. Long-term partner: 0.05 × `fold_tr` whatever their VL, 0.16 in the quarter they are infected, 0 if suppressed. No direction | Primary for one quarter | Women 20+ × `fold_change_w`, under 20 × `fold_change_yw`. STI × `fold_change_sti` (2–3). Circumcision × 0.4. PrEP from C. Condoms: none as such (inside the partner counts). All on the recipient, in T | `synth_transmission.py` 46–61, `band_rate` 115–120, `acquisition` 122–132, 209–222 |
| **TLO port** | β 0.144 per year (calibrated), both ways; susceptible women × 1.43 | None: an unsuppressed person (untreated, diagnosed, unsuppressed on ART, interrupted) counts 1, a suppressed one 0 | All on the susceptible: circumcision 0.4, oral PrEP × 0.4, rural 0.52, wealth 0.96–1.56, education 1.15–1.18, behaviour change after a negative test 0.75. Age: 0 outside 15–48. FSW: a second draw at 7.8 × force. No condoms, no STIs | `hiv.py` `rr_of_infection` 431–448, `poll` 700–709; `ResourceFile_HIV/parameters.csv` |

**Measured** (transmissions per person-year with HIV, by the source's stage at the time; `stage.csv`, `figures/tx_stage.png`):

| 2015–19 | Acute | CD4 ≥ 350 | 200–350 | < 200 | On ART, not suppressive | On ART, suppressive |
|---|---|---|---|---|---|---|
| EMOD′ | 0.72 | 0.087 | 0.059 | 0.067 (AIDS stage: 0.37) | 0.062 | 0.014 |
| Optima′ L1 | 0.36 | 0.061 | 0.055 | 0.28 | 0.062 | 0 |
| Optima′ L2 | 0.34 | 0.064 | 0.057 | 0.28 | 0.062 | 0.0004 |
| HIVsim | 0.59 | 0.083 | 0.033 | 0.17 | 0.030 | 0.008 |
| TLO port | 0.13 (men), 0.08 (women) for every unsuppressed stage | | | | | 0 |

Acute over chronic (CD4 ≥ 350), measured: EMOD′ 8.2, HIVsim 7.1, Optima′ 5.9. EMOD′'s per-act ×26 gives only 8× per person-year, because in lasting partnerships an acute person's few partners are often already infected or not having sex that month. EMOD′'s ×10 AIDS stage sits in the last 9 months, so most CD4 < 200 person-time transmits at the chronic level. Optima's late multipliers apply to the whole band.

**What differs that matters.**
- **Suppressed people transmit only in EMOD′ and HIVsim.** EMOD′'s suppressive arm (0.04, after a 6-month ramp) carries 19% of its transmissions in 2015–19 and 24% in 2020–24; HIVsim's 14% and 21%; Optima′'s 0. That is most of the difference in Figure 3A's "on ART" shares (EMOD 41%, Optima 18% in 2020), together with EMOD′'s non-suppressive arm (`docs/interim/art_side/`, question 3).
- **Late infection:** Optima′ puts 26% of transmissions at CD4 < 200 (×3.5–7.2 on the whole band), EMOD′ 17%, HIVsim 5%.
- **Women as sources:** 42% in EMOD′, 36–38% in Optima′ and HIVsim. EMOD′'s M→F multiplier (2.1–4.5×) is larger than Optima's and HIVsim's (2×), which alone would give it fewer women sources, so its higher share comes from its network (a point to clarify on the networks page).
- **Points to clarify:** Optima's `force` multipliers jump between neighbouring populations (women 15–19: 2.9; 20–24: 0.7; 25–29: 6.6; men 15–19: 0.1), and they set its age pattern (question 3). In the TLO port nobody aged 49–80 can be infected, though they sit in the denominator. In Synthesis′ the long-term partner transmits at 0.05 whatever their VL.

## 3. How the source is attributed (and Figure 3A)

| | Who is named as the source | Code |
|---|---|---|
| **EMOD′** | The partner whose act transmitted (traced individual). The log keeps the source's stage at the start of the step, age and the relationship type | `hiv.py` `infect` 186–190, `exposures` 527–530 |
| **Optima′ L1** | No pairs exist. For each infection, a source group (partner population × place in care × CD4 band) is drawn in proportion to its part of the force on the recipient's population and circumcision status, then an agent in that group. Drawn by proportions, with their own random numbers (the run is unchanged) | `modules.py` `OptimaT.step` 486–513; `host.py` `draw_sources` 123–153 |
| **Optima′ L2** | Drawn among the person's act partners in proportion to each act's hazard: a traced individual, though the partner was itself drawn uniformly from its population | `acts.py` `OptimaNetT` |
| **HIVsim** | The partner over whose edge the infection came (Starsim's infection log, `ss.infection_log()`): traced | `components.make_H`; `common/outputs.py` `sexual_pairs` |
| **Synthesis′** | No individual (source −1). A VL band is drawn from the partners' newp-weighted mix, then a cascade status from last quarter's shares within that band (weighted by all partners). Traced mode exists (`net.mode='traced'`) but no runs use it | `synth_transmission.py` 198–199, `draw_status` 266–272 |
| **TLO port** | None. Analysis 35 attributes each poll's infections to source statuses in proportion to their counts (weights 1, 1, 1, 1, 0) | `analyses/35_tlo_port/run.py` 192–223, `tables.py` 58–63 |

**Measured** (`age_sex.csv`, `figures/tx_age.png`): sexual transmissions 2015–24, by source sex and age and recipient age.
- **HIVsim** is the tightest: men about 5–10 years older than the women they infect (mean gap 8.1 years), concentrated at men 25–40.
- **EMOD′** is the broadest along the diagonal, with older sources (mean source age 35.6) and more women sources (43%).
- **Optima′** is banded by population: women 15–19 and 25–29 receive from men of every age 15–50, women 20–24 and men 15–24 hardly at all. This follows Optima's `force` by population, not its sources being drawn: level 2 (traced over one-off contacts) gives the same pattern and the same stage shares (acute 14% against 15%).
- **Synthesis′ and the TLO port** record only recipients. Men 15–24 are 13% (Synthesis′) and 20% (TLO port) of recipients, against 2–6% in the other three; TLO infects at any age 15–48 at the same rate.

**What differs that matters.** Drawing sources by proportions doesn't by itself change the shares: Optima′'s level 1 and level 2 agree (analysis 34, and here by stage and age). What matters is what the draw is weighted by. In Synthesis′ the VL band of an infecting new partner is drawn from the newp-weighted mix of the partner's age band, and nothing ties the draw to a real person's partners.

## 4. Seeding

| | When, how many, into whom | Later imports | Code |
|---|---|---|---|
| **EMOD′** | At `seed_year` (1980.85 for set 0; 1984.89 for sets 25 and 50): each person at Risk HIGH (current FSW or client) with probability `seed_coverage` (1.1–1.4%). Each starts a uniform share of the way through their prognosis. Set 0 gives about 12 seeded agents (analysis 21) | None | `hiv.py` `EmodS.campaign` 593–600, `infect(fast_forward=True)` 179–182 |
| **Optima′** | At the start, 1990: each population's shares of Optima's 38 states exactly (prevalence by population: FSW 50%, clients 1%, women 40–44 20%, men 25–29 12%; CD4 and cascade state from Optima's initial state) | None | `modules.py` `OptimaS` 730 |
| **HIVsim** | At the start, 1985: prevalence by risk group, sex and sex work (`init_prev_hiv.csv`: 0.1% in risk group 0, 1–2% in group 1, 2–5% in group 2, 5–20% for sex workers and clients) × 1.08, among the sexually active: about 30 of 10,000 agents (analysis 21) | None | `components.make_H`; STIsim `init_prev_by_group` |
| **Synthesis′** | At 1989.25: those aged 15–64 with ≥ 7 new partners that quarter, each with probability 0.8, in primary infection: about 80 of 100k | None (short-term migration only lowers partners' suppression in 20% of draws) | `synth_transmission.py` `seed` 251–264 |
| **TLO port** | At the start, 2010: prevalence by single year of age and sex from data (× 1.1), weighted by FSW and other risks; time since infection from data; ART and diagnosis from 2009 coverage; those infected > 10 years and not suppressed start with AIDS | None | `hiv.py` `init_prevalence` 324–336, 393–417 |

**What differs that matters.** EMOD′ is the only model that starts from a few seeds and grows its own epidemic; Optima′, HIVsim and the TLO port start from data (1990, 1985, 2010), and Synthesis′ seeds a high-activity group. Analysis 21: the seeding rule doesn't move the Figure 3A shares (≤ 0.03 at every step), but it moves counts, because on EMOD′'s network more seeds give a larger epidemic, not only a likelier one. The TLO port's 2010 start is why its deaths burst in 2010–11 (`docs/tlo/run_2026-12-13.md`).

## 5. Population

| | Start, initial population, scaling | Births | Deaths, migration | Ages | Code |
|---|---|---|---|---|---|
| **EMOD′** | 1960.5; 36,600 agents in 3 nodes (×100: 1% scale); age from EMOD's distribution | Pregnancies by age and year (280 days), births to the mother, in her node; HIV at birth from her | Background mortality by sex, age and year (read as intended with the `mortality` fix); HIV deaths from H. No migration | All | `demography.py`; `components.py` `SCALE` 34, `make_D` 104 |
| **Optima′** | 1990; 100,000 agents (×95.4); 39 populations | Births per woman by population and year, into the 0–4 populations, without mothers (MTCT from the mothers' places in care by population) | Background death by population and year; **population forcing**: each population is held to Optima's sizes by adding copies of residents or removing people; ageing between 5-year bands. No migration (`propemigrate` 0, asserted) | 0–85+ in 5-year bands; age fixed within a band per person | `modules.py` `OptimaDR` 94, `forcing_flows` 287, `births` 330 |
| **HIVsim** | 1985; 10,000 agents (×762, WPP's 1985 population); age from WPP 1985 | Pregnancy from WPP fertility, births to the mother (prenatal network for MTCT) | WPP mortality with AIDS deaths removed; HIV deaths from the disease. No migration (`use_migration` off) | All | `components.make_D`; `malawi/data/README.md` |
| **Synthesis′** | 1984; closed cohort of 100,000 (ages −75 to 65); 15+ only as agents | Counted for MTCT; no agents. People enter at exactly 15 on a fixed schedule, unaffected by fertility or AIDS deaths | Constant other-cause table (SA 1997 rates, adjusted), competing TB, CVD, COVID deaths; HIV deaths. No migration | 15+ (sex and transmission at 15–64) | `synth_population.py`; `docs/synthesis/structure_population_version.md` §2 |
| **TLO port** | 2010; 150,000 agents (×96.9), by district, age and sex | Pregnancy then birth, linked to the mother | Monthly other-cause death from WPP × GBD shares; HIV and TB deaths. No migration | All | `demography.py` 110–134, 161–197 |

**Measured** (`pyramid.csv`, `growth.csv`, `figures/tx_population.png`):
- **Age structure, 2020**, share of the whole population (EMOD′ / Optima′ / HIVsim / WPP):
  - 0–14: 43.7 / 43.7 / 41.9 / 43.1%;
  - 15–49: 48.3 / 48.5 / 49.3 / 48.8%;
  - 50+: 8.0 / 7.8 / 8.8 / 8.1%;
  - women: 50.7 / 51.4 / 51.1 / 51.3%.
  Synthesis′: 50+ is 16.6% of 15+ against WPP's 14.2% (`docs/synthesis/population_check.md`). The TLO port's pyramid isn't stored (analysis 35 keeps totals only).
- **Total, 2020:** EMOD′ 17.9M (0.92 of WPP's 19.5M), Optima′ 19.6M (1.00), HIVsim 20.1M (1.03), TLO port 19.2M on 1 Jan (0.98).
- **Growth 2000–20:** 2.74%, 2.76%, 2.81% a year against WPP's 2.77%. Synthesis′ 15+ grows at 3.04% (WPP 3.05%), and the TLO port at 2.81% over 2010–20 (WPP 2.80%).

**What differs that matters.** The age structures and growth agree with WPP within a point or two, so population is not a source of the Figure 3A differences (analysis 21: D's step moves shares by ≤ 0.023). Three things to keep in mind for counts:
- **EMOD′ runs about 8% below WPP from 1995** at its nominal 1% scale. Published EMOD scales its outputs to Malawi's population in 2018.5 (17.56M over the sim's), so this doesn't reach its counts.
- **WPP's 1987–94 bump** is Mozambican refugees. Only Optima′, forced to its own sizes, follows it; everyone else is about 8–16% under in those years.
- **Synthesis′ has no one under 15**, and its entrants at 15 don't depend on births or AIDS deaths. Optima′'s births have no mothers. Both matter for swapping D (life events, `docs/swap_design.md` §1.3).

## 6. Risk groups and sex work (as they bear on transmission)

| | Risk structure | Sex work |
|---|---|---|
| **EMOD′** | Risk LOW or MEDIUM by node; HIGH while an FSW or client. STI flag at debut (30% MEDIUM/HIGH, 10% LOW), ×5.5 per act | FSW and clients from debut, for a Weibull or uniform time; commercial relationships in the network. Seeds go to HIGH |
| **Optima′** | No risk within the general population; FSW, clients and MSM are populations, with their own acts, condoms, `force` (FSW 9, clients 0.3) and `inhomo` | FSW and clients as populations 15–49, with commercial acts |
| **HIVsim** | Three risk groups by sex (shares 0.83/0.61 in group 0 for women/men; concurrency by group), matched by age | FSW 5.5% of women, clients 23% of men (lifetime) |
| **Synthesis′** | Lifelong low-risk share (`rred_p` 1e-5); women's lifelong risk 1–3; new partners per quarter by a Markov chain | FSW by risk and age, up to 150 new partners a quarter; no clients as such |
| **TLO port** | None; heterogeneity from place, wealth, education, circumcision, behaviour change | FSW only: 39,000 nationally, a second infection draw at 7.8 × force; not extra-infectious as sources |

Details: `docs/interim/networks/`. Decision 5 of `docs/components.md` (each model reports current sex workers and clients) applies here too.

## What most likely drives the Figure 3A shares

Published Figure 3A, 2020 (undiagnosed / diagnosed never treated / on ART / interrupted): EMOD 38.5 / 3.7 / 40.6 / 17.1; Optima 45.2 / 28.2 / 17.6 / 9.0; Synthesis 64.9 / 4.8 / 22.9 / 7.4 (`common/fig3a_malawi.csv`). Our runs: EMOD′ 34 / 5 / 47 / 14 and Optima′ 40 / 42 / 12 / 6 (analysis 36); Synthesis′ 78 / 1 / 16 / 2 (`docs/synthesis/first_run.md`).

- **Synthesis′'s undiagnosed share (78%, against published Synthesis's 65%): 57% of its transmissions in 2020–24 come from partners in primary infection, against 15–18% in EMOD′, Optima′ and HIVsim and 0 in the TLO port.**
  - The per-partner contrast is not larger than in the others: primary 0.16 against 0.03–0.06 (×2.7–5.3), where EMOD′'s per-act contrast is ×26, Optima's ×5.6 and HIVsim's ×5.3.
  - The difference is in how many partners a primary infection is credited with. Implied from its log, a person in primary infection is credited with about 2.3 transmissions per person-year (0.57 in their one quarter), against 0.34–0.72 per acute person-year measured in the agent models. Their realised acute/chronic ratios are 6–8; Synthesis′'s is over 100 (2.3 against about 0.013 per non-primary person-year).
  - Three features of the code produce this (`docs/synthesis/first_run.md`, discrepancy 2):
    1. An infected new partner's VL band is drawn from the newp-weighted mix, and the recently infected have high newp. Since no real partner is traced, nothing limits how many people one primary infection infects.
    2. The long-term partner counts as primary (0.16) in the quarter they become infected, and its balancing resets let partners be "newly infected" again.
    3. From 2010, suppression (band 1 transmits 0) and lower newp after diagnosis shrink the chronic pool, so primary infection is what remains (39% in the 1990s, 57% by 2020–24).
  - Primary infection is always undiagnosed, so this alone gives Synthesis′ 57 of its 78 undiagnosed points. Whether published Synthesis has the same primary share is a point to clarify with UCL (its `s_I_*` outputs). Running Synthesis′ in traced mode would separate (1) from (2).
- **On ART (EMOD 41%, Optima 18%): transmission from suppressed people, and where it sits.** EMOD′'s suppressive arm transmits at 0.04 per act and carries 19% of its transmissions in 2015–19. Optima's suppressed transmit nothing. With EMOD′'s non-suppressive arm (19%, art_side question 3), that is EMOD′'s 38% from people on ART in 2015–19, against Optima′'s 20%, all from the unsuppressed. HIVsim's suppressed carry 14–21%, the TLO port's 0. Analysis 32's infectiousness lever (a parameter swap) measures this directly.
- **Undiagnosed in EMOD′ and Optima′ (34–40%): acute and late infection carry it differently.** Acute infection is about half of EMOD′'s undiagnosed share (18 of 34 points) and about 15 of Optima′'s 40. Optima′ adds late infection (26% of transmissions at CD4 < 200, against 17% in EMOD′), which is undiagnosed or diagnosed-not-treated. That feeds Optima's "diagnosed, never treated" bar together with its slow linkage (art_side question 2).
- **Not drivers of the shares:** population (D moves shares ≤ 0.02, analysis 21; structures agree with WPP here), seeding (≤ 0.03, analysis 21), and drawing sources by proportions rather than tracing them (Optima′ level 1 against level 2: within 1 point by stage). Seeding and population do move counts.
- **For the TLO port** (not in Figure 3A): with no stages, its shares are the shares of unsuppressed person-time, so interruption (34% in 2024) and unsuppressed ART (22%) are large and acute infection is absent.

## How it was measured

- **Method.** `measure.py` builds each model as the swap runner does (every slot its own: `common/swaps` `build`) and adds an analyzer, `TxTrack`, after the model's own `Outputs`.
  - Each step it reads the step's sexual transmissions (recipient, source) from the model's log (`Outputs.pairs`), and every person's stage through the model's host and disease.
  - Stages: acute is each model's own (EMOD′'s 2.9 months, Optima's acute band, HIVsim's `acute` state); the untreated are banded by CD4; on ART splits by arm (EMOD′'s suppressive arm, Optima's svl, STIsim's `on_effective_art`). EMOD′'s AIDS stage is recorded as well.
  - Transmissions and person-time are classified at the same moment (the end of the step), so a rate is transmissions over person-years in that stage.
  - Population: people by sex and 5-year band, averaged over each year's steps, times people per agent (EMOD′ 100, `components.SCALE`; the others the sim's `pop_scale`).
- **Runs.**
  - EMOD′: sets 0, 25 and 50 × 2 seeds.
  - Optima′: 100,000 agents; level 1 × 4 seeds, level 2 × 2.
  - HIVsim: 10,000 agents × 8 seeds.
  - All run to 2025, on 12 cores: about 1.3, 4 (level 2: 5) and 0.4 minutes each. Raw pickles are in `raw_results/transmission_side/` (not committed).
- **Synthesis′** (`measure.py others`): the 18 accepted draws of `synth-explore`'s draws200 (100,000 agents, 1 seed each), from their infection logs (VL band of the source, route, recipient age and sex) and step outputs (15+ alive, PLHIV). Its rate per primary person-year is implied: primary person-time ≈ one quarter per new infection.
- **TLO port** (`measure.py others`): analysis 35's five `mihpsa` runs (150,000 agents). Infections per unsuppressed adult are each poll's scheduled infections over the counts of unsuppressed adults of the other sex. Recipients are those infected at 15+ from 2015; totals are on 1 Jan.
- **WPP:** `models/hivsim/malawi/data/malawi_population.csv` (people by sex and single year of age).

**Caveats.**
- The stage of a source is read at the end of the step, after the step's progression, so a source who left acute infection in that step counts as chronic. At monthly steps (Optima′: 0.02 years) this should be small; not checked against EMOD′'s own log, which keeps the stage at the start of the step.
- HIVsim's parameter set is provisional, and it was fitted with mortality on ART off. EMOD′ is on the 20251215 campaign (analysis 30).
- Optima′'s ages are fixed within each person's 5-year population, and FSW, clients and MSM are given ages 15–49 uniformly, so the heatmap's Optima′ panel has 5-year resolution at best.
- Synthesis′ and the TLO port aren't run here, and their sources have no age or sex. The TLO port's population by age wasn't stored.
- One parameter set for Optima′ and HIVsim; three for EMOD′.

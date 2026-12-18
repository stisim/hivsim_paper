# How each model is split into parts: a proposal

*Drafted 7 Dec 2026, updated 9 Dec; the decisions of 13 and 17 Dec are recorded under each question. Code-level detail: `components_reference.md` (written before the parts were redrawn on Starsim's modules, so it uses the older, finer slot names).*

## Why this matters

EMOD and Optima HIV give different answers for Malawi: different numbers of new infections, and different shares coming from people who are undiagnosed, diagnosed but not treated, on ART, or who have stopped ART. We want to know which parts of the models cause the difference.

The method is to rebuild each model from the same set of parts and then swap parts between models one at a time. If swapping Optima's interventions into EMOD moves EMOD's answer halfway to Optima's, the interventions explain about half of the gap. For a swap to mean something, each part has to do the same job in every model, and parts have to talk to each other only in agreed ways.

We work with our own rebuilds in Starsim: **EMOD′** (from EMOD-HIV), **Optima′** (from Optima HIV) and **HIVsim** (STIsim's HIV model, written in Starsim from the start). EMOD′ matches EMOD within run-to-run noise; Optima′ matches Optima within 2% every year 2000–2020, apart from new infections in 2017 and 2020 (2.2% and 2.4%).

## The parts are Starsim's modules

Starsim already divides a model into module types. We use those as the parts:

| Part | What it contains |
|---|---|
| **Population** (Starsim's demographics) | Births and pregnancies, deaths from other causes, ageing; Optima's forcing of group sizes to data |
| **Network** | Who has sex with whom, how often, with condoms or not; risk groups and sex work |
| **Disease** | The natural history of HIV: how infection progresses (CD4, stages, death), how infectious people are, transmission per act and at birth, and how the epidemic is seeded |
| **Interventions** | Testing, linkage, who starts, stops and restarts ART and on which regimen, PMTCT, VMMC, PrEP |
| **Measurement** (Starsim's analyzers) | The outputs, including where each new infection came from |

How they connect, as in any Starsim model: the network gives the disease its contacts; the disease decides who is infected and how the infection progresses; interventions read people's state (diagnosed, CD4, pregnant) and act on it (test, start ART); the population adds and removes people; measurement only watches.

## Optima: from compartments to agents to a network

Optima is the one model that isn't already agents on a network. The first steps of every Optima path turn it into one. The aim is an agent-based Optima that is epidemiologically **equivalent** to the compartmental one, before adding anything Optima doesn't specify. Each step is checked before the next.

| Level | What it is | Status | Should it match Optima? |
|---|---|---|---|
| 0 | Optima′ as a compartmental model (ODE) | Done; within 2% of Optima 2000–2020 except new infections in 2017 and 2020 | It is the reference |
| 1 | Agents in Optima's compartments (39 groups × CD4 band × place in the cascade), infected by Optima's average force of infection | Done: within 0.35% of level 0 at 400,000 agents (analysis 20); as separate modules, within noise of that (analysis 26) | Yes |
| 2 | One-off contacts: every act is with an agent drawn from the partner group, by Optima's acts per year between groups (regular, casual, commercial) and its condom use | To build | Yes, in distribution |
| 3 | Partnerships that last: durations and concurrency | To build | No: this changes the model |
| 4 | Behaviour that varies between people in a group (for example, Optima's heterogeneity factor as a spread of activity) | To build | No |

**Why level 2 should match exactly.** Optima already works per act, with a fresh partner for every act: within each 0.2-year step it counts whole and fractional acts with each partner group, and each act's partner is infected with that group's prevalence. That is what one-off contacts are, so level 2 reproduces Optima, not only approximately. There is no partnership-level probability to unpack.

**Every assumption in the conversion is labelled** as one of three kinds, so the document of the conversion separates implementation from modelling choices:
- *inherited* from Optima (acts per year between groups, condom use, per-act transmission probabilities, the heterogeneity factor);
- *needed for equivalence* (a new partner for every act; no memory of past partners; people within a group follow the same rules);
- *newly introduced* (partnership durations, concurrency, the spread of activity within a group). These start at level 3, and they are treated as dimensions of a sensitivity analysis, not values to infer from Optima.

**Three things to settle at level 2:**
- **Acts don't quite balance between groups.** For an undirected network, the acts group A reports with group B must equal those B reports with A. In Optima's Malawi inputs (2015) they differ by up to 13–15% for regular partners and 17–21% for casual partners; commercial acts balance. So level 2 is built as each person's own acts (as Optima computes them), which stays equivalent. A two-sided partnership network (level 3) needs the acts reconciled first, and that reconciliation is a step of its own.
- **Optima's heterogeneity factor** (`inhomo`: 1 for FSW, 4 for clients, 0 elsewhere) is not mass action. It raises a group's force of infection while prevalence there is low and lowers it once prevalence is high (the multiplier is h·e^(h(1−prevalence))/(e^h − 1), which averages 1 over prevalence 0–1). At level 2 it stays as that multiplier, to remain equivalent. Replacing it with a spread of activity between agents is level 4.
- **Agents carry Optima's group label.** It already exists (sex, 5-year age band, sex work), from the interventions swap; there are no MSM in EMOD′ or HIVsim.

**Swapping the network without choosing durations for Optima.** Between Optima′ and EMOD′ (or HIVsim), the network swap can go through a middle step:
1. one-off contacts with Optima's mixing (level 2);
2. one-off contacts with **EMOD's** mixing: the acts between each pair of Optima groups, measured from EMOD′'s network;
3. EMOD′'s actual network.

Going from 1 to 2 measures who mixes with whom; going from 2 to 3 measures partnership structure (lasting partnerships, concurrency, partners already infected). We never need a duration for Optima. Note that the mixing of acts, of ongoing partnerships and of new partnerships are different once partnership types last different times; the middle step uses the mixing of acts.

After level 2, Optima′ has a network part like the others, and its disease no longer contains the mixing. Every part then swaps between all three models. This replaces the decision of 16 Nov (D12) to keep Optima's average force of infection on agents and swap network and transmission together.

Background: Volz and Meyers (2007) show mass action as the limit of dynamic networks with very short contacts; Miller and Slim (2017) on saturation and concurrency; Rao et al. (2021) review how partnership dynamics are represented across model types.

## Where we expect the differences

The three places where the models are likely to differ most each sit inside one part, and each can be swapped on its own, before or alongside swapping the whole part.

### 1. Who starts, stops and continues ART (interventions)

| | EMOD′ | Optima′ | HIVsim |
|---|---|---|---|
| What drives ART | Individual chances: testing, eligibility by CD4 and WHO stage (CD4 < 200 from 2004, rising to < 500 by 2014), linkage, start 1–120 days later. **No target** | **Number on ART forced to data** each year, filled from people in care, lowest CD4 first until 2018 | **Number on ART forced to data** each year, filled from people diagnosed, by low CD4 and care-seeking |
| Who stops | Dropout after 5.6 years on ART on average | Loss from care, at rates by group that fall over time | Everyone stops after about 3 years on average, but is restarted in the same step while the number on ART is below target, so measured interruptions are about zero (analysis 13; docs/interim/art_side) |
| Who comes back | 5% lost for good; the rest offered a return, which 85–95% take (from 2009) | Return to care at rates that rise over time | Restarted straight away whenever the target needs them |
| After 2020 | Same rules | Shares on ART and suppressed held at their 2020 values | Number on ART from data to 2025 |

These are very different mechanisms. EMOD's numbers on ART come out of its rules; Optima's and HIVsim's are put in. People who stop ART are a different group in each, which is what the "interrupted" share of new infections counts.

### 2. How transmissible people on ART are (disease)

Per-act infectiousness relative to an untreated person in the chronic stage:

| | EMOD′ | Optima′ | HIVsim |
|---|---|---|---|
| Suppressed | 0.04 (after a 6-month ramp) | **0** | 0.01 (after a 6-month ramp) |
| Not suppressed | 0.65, then full (at the AIDS level, ×10) once treatment fails | 0.5 | 0.65 |
| Share suppressed at ART start | 63–89%, by sex and age | 63% | Set each year to match data (91% in 2016, 97% in 2020) |
| Suppressed → not suppressed | A timer per person on the non-suppressive regimen | 2% a year, stopping in 2020 | Off |

Optima's suppressed people never transmit; EMOD's do at 4%. That alone moves the "on ART" share of new infections.

### 3. The network

| | EMOD′ | Optima′ | HIVsim |
|---|---|---|---|
| Partnerships | Individual: transitory, informal, marital, commercial; 3 regions; formation rates frozen after 1975 | None yet: acts a year between pairs of its 39 groups (a network built from these is level 2, above) | Individual: stable, casual, one-time, sex work; matched by age |
| Risk groups | Low, medium by region; high while selling or buying sex | Sex workers, clients, MSM; everyone else by sex and 5-year age band | Three risk groups by sex, plus sex workers and clients |

## How each model fills the parts

**HIVsim** fills them natively: STIsim's demography, the `StructuredSexual` network (with risk groups and sex work), the HIV disease, and separate intervention modules (testing, ANC testing, ART, VMMC). In STIsim, ART's effect on the body (infectiousness, mortality and CD4 recovery on ART) is held by the ART intervention, which applies it to the disease through Starsim's modifiers. EMOD does the same: each ART arm is a campaign `ARTMortalityTable` intervention carrying the transmission multiplier and the mortality table, which it hands to the disease when someone starts (`EmodHost` → `EmodH.go_on_art`). Only Optima holds them in the disease (`txfactor`, from `efftxsupp`/`efftxunsupp`) (decision 1).

**EMOD′** fills them with small adjustments. Its disease is three modules (seeding, transmission, progression), built that way so progression could be swapped on its own; together they are the disease part, and they can stay as they are inside it. Its risk module belongs to the network part. Its interventions are one module built from a table of EMOD's campaign.

**Optima′** fills them after the levels above. Its 39 groups remain both population and risk, which is how Optima is built: on Optima paths, population and risk swap together. Its interventions are one module built from a table of Optima's cascade.

## What can be swapped today

| Swap | EMOD′ ↔ Optima′ | HIVsim ↔ EMOD′ | HIVsim ↔ Optima′ |
|---|---|---|---|
| Interventions | ✓ both ways (analyses 24, 27–29) | ✓ both ways (analysis 38: HIVsim's as one intervention on any host, `care_on_host.py`) | Optima's into HIVsim: written, never run |
| Disease | progression only, ✓ both ways (analyses 27–29) | ✓ both ways, as one part (analysis 38) | not yet |
| Network | not yet (Optima's network is level 2, above) | ✓ both ways (analysis 38) | not yet |
| Population | not yet | ✓ both ways (analysis 38) | not yet |

The HIVsim ↔ EMOD′ path (analysis 16) ran in one order, swapping EMOD's parts into HIVsim one at a time, with both endpoints matching each model exactly. Since analysis 38, every subset of population, network, disease and interventions between HIVsim and EMOD′ runs (16 hybrids), with bridges for HIVsim's disease on EMOD′'s network and population (seeded in 1985 by its starting prevalence by group; mother-to-child transmission given at birth) and HIVsim's interventions on EMOD′'s disease (as one intervention through EMOD's host, matching STIsim's modules on HIVsim in distribution).

The three levers can also be swapped on their own:
- **ART logic:** both shared cascade tables already group their rows by pathway (testing, linkage, ART start, stopping, return, targets), so swapping just the stop and return rows, or just the target, is a change of table rows. HIVsim's interventions aren't a table yet; that's the main work to bring it in.
- **Infectiousness on ART:** a handful of numbers per model, swapped as parameters, nothing else changed.
- **The network:** a whole module, once Optima has one.

## Decisions needed

**1. Where ART's effect on the body belongs.** Optima′ keeps infectiousness, mortality and CD4 recovery on ART in the disease; HIVsim and EMOD′ keep them in the ART intervention, which hands them to the disease (corrected 13 Dec: this said EMOD′ kept them in the disease).
*Proposed:* in the disease. The disease says what ART does; interventions decide who is on which regimen. Then infectiousness on ART is a disease parameter in every model, and swapping interventions doesn't carry biology with it. For HIVsim this moves those effect sizes from STIsim's ART module into its HIV module, a small upstream change. *Alternative:* leave HIVsim as is and treat ART's effect sizes as intervention parameters in all three.
*Robyn, 13 Dec:* inclined to keep them in the intervention, but the disease is easier and fits decision 2 better. *Decided, 17 Dec:* in the intervention, as in STIsim and EMOD; Optima′'s effect sizes move out of its disease into its interventions (January). Either way the effect sizes stay a separable lever (analysis 32 swaps them as parameters). In the rebuilds as built, they travel with the disease when parts are swapped: H's model supplies the host that applies them (analysis 33).

**2. Who changes the outcome of a regimen after ART starts.** All three choose suppressive or not at the start, in interventions. Afterwards, EMOD's failure is a timer (biology); Optima's failure and re-suppression are cascade rules tied to viral-load testing; HIVsim has neither.
*Proposed:* failure is disease; re-suppression through viral-load testing is interventions.
*Decided (Robyn, 13 Dec):* yes. General rule: where HIVsim lacks a core feature the other models have, add it to HIVsim as an intervention.

**3. Optima's network from its mixing matrices** (the section above), replacing D12.
*Proposed:* yes: level 2 (one-off contacts, built as each person's own acts, with the heterogeneity factor kept as a multiplier) as the equivalent agent-based Optima; the network swap through the middle step of the other model's measured mixing, so no durations are chosen for Optima; levels 3 and 4 as sensitivity analyses.
*Decided (Robyn, 13 Dec):* yes.

**4. Where mother-to-child transmission belongs.** EMOD′ and HIVsim have it in the disease; Optima has it in its births.
*Proposed:* disease, in Starsim's own form (transmission over a mother–child link). The population reports births and mothers; interventions decide PMTCT.
*Decided (Robyn, 13 Dec):* disease.

**5. What "sex worker" means in the outputs.** Outputs currently say "high risk" by each model's own risk group. In EMOD′ and Optima′ that means sex workers and clients; in HIVsim it means risk group 2, a different group. So the FSW prevalence target measures something else in HIVsim.
*Proposed:* each model reports current sex workers and clients, and outputs and targets use those.
*Decided (Robyn, 13 Dec):* yes.

**6. Optima's start year.** All hybrids were to start in 1985 (decided 9 Nov), but Optima's starting state is for 1990, with no earlier data. Hybrids on Optima's population already start in 1990.
*Proposed:* keep 1990 for those, and record the change.
*Decided (Robyn, 13 Dec):* yes, switch to 1990.

**7. How infectiousness translates when the disease comes from another model.**
*Proposed (provisional since 3 Dec):* infectiousness relative to the model's own untreated chronic stage.
*Decided (Robyn, 13 Dec):* yes.

**8. Optima's PMTCT, infant diagnosis and PrEP.** These are interventions but sit in Optima's births and transmission code. They are switched off when another model's interventions come in, so the swap runs, but it isn't exactly one part.
*Proposed:* move them into Optima's interventions, and check the results stay within noise.
*Decided (Robyn, 13 Dec):* yes.

**9. Signing off Optima′.** Within 2% of Optima every year 2000–2020 except new infections in 2017 and 2020. The 2020 excess also shows up in Optima's own code run at a smaller time step, so it comes from how Optima holds its cascade shares from 2020, not from our rebuild.
*Proposed:* sign off, with the 2020 cause investigated but not blocking.
*Decided (Robyn, 13 Dec):* signed off.

**10. Scope for 15 December.**
*Proposed:* present the parts, the Optima path to a network, and the three levers as here; the interventions and progression swaps between EMOD′ and Optima′ both ways; the infectiousness-on-ART lever as a first lever swap (parameters only, so cheap); and the reference gaps (EMOD's total about 35% high; our Optima project is not the one MIHPSA published). Optima's network, the full network and population swaps, and HIVsim ↔ Optima′ move to January.
*Robyn, 13 Dec:* work on it today and see. The 15 Dec aim is a demonstration that the method works (`interim/README.md`).

## Problems found while writing this

- **EMOD's published campaign.** The campaign file is set in `scenarios.csv`. EMOD's naming rule then shows the published runs used `campaign_Malawi_20220422_recalib.json`, while we run a later file (`20251215`). The 2022 file is in the EMOD team's public repo: unlike ours, it has no non-suppressive ART at ART start and no PrEP. Analysis 30 (13 Dec): with the 2023 files EMOD gives the published total (median 32.8k in 2024 as published, 30.7k with the mortality fix, against 30,582) and Figure 3A's shares within 3 points. The campaign version explains the gap.
- **Stored runs could be reused by mistake.** The code that skips runs already done didn't check which parameter sets they used. No result was affected (every analysis so far used the same sets). Fixed 9 Dec: the runner refuses a stored run made with other sets.
- **EMOD′'s interventions saw only HIV deaths as people dying in the step;** the other models count all deaths. A difference between our rebuilds, not the models. Fixed 9 Dec; within noise (analysis 31).
- **HIVsim's reference isn't ready as an end point.** Its parameter set is provisional, fitted with mortality on ART switched off, and its general testing starts only in 2009.

## Order of work

1. Small fixes to the swap code (above).
2. The infectiousness-on-ART lever between EMOD′ and Optima′, both ways (for 15 Dec).
3. One meaning for sex work across models (decision 5).
4. The ART-logic lever: swap groups of cascade-table rows (stopping and return; the target) between EMOD′ and Optima′.
5. Optima's network: level 2 checked against level 1; then the middle step (another model's measured mixing as one-off contacts); levels 3 and 4 as sensitivity analyses.
6. Seeding and transmission between EMOD′ and Optima′ (completing the disease swap); then the network; then population.
7. HIVsim: its interventions as a table, a refit of its reference; then HIVsim ↔ Optima′. ART's effect sizes stay in the intervention (decision 1); Optima′'s move there.

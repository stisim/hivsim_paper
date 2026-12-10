# Components: code-level reference

*Companion to `components.md` (the proposal, in plain language). This file is the detail behind it: every claim about the code, with file and line references at `main` c9bbce4, 7 Dec 2026.*

**What this is for.** Swapping only works if every model is cut at the same places and the pieces talk through the same interfaces. This document sets out, for EMOD′, Optima′ and HIVsim:
- the slots, and what each one owns, provides and reads (§2);
- what each model has in each slot: the code, its mechanism, inputs and parameters, its quirks, and how it is verified (§3);
- every place where a piece reaches across a slot boundary today, and what to do about it (§4);
- which swaps can be built now and what each of the others needs (§5);
- problems found while writing this (§6);
- the decisions needed (§7) and the order of work (§8).

Once the boundaries in §2 and the decisions in §7 are agreed, the swaps themselves are engineering.

**How it was checked.** Every statement about the code was read from the code at `main` c9bbce4, with Starsim `rs-nov16` (6c92fa7b, `/tmp/ss-nov16`) and STIsim `rs-v4-art-mortality` (085c3f6, `/tmp/sti-pr`). File references are `path:line` at that commit. Optima′'s acceptance check was rerun on 7 Dec on this pin: unchanged from 30 Oct (§3.2).

**Conventions.**
- **Decided** cites who and when. Everything else is proposed.
- Short paths: `emod/` = `models/emod/v4/`, `optima/` = `models/optima/v4/`, `hivsim/` = `models/hivsim/`, `sti/` = STIsim's `stisim/`, `cascade/` = `common/cascade/`, `swaps/` = `common/swaps/`.
- Each model has three layers in each slot (**Decided**, `prompts.md`, 27 Oct): **mechanism** (the logic), **inputs** (data and time series), **parameters** (named values, fitted or fixed).

---

## 1. Principles

**P1. A slot is a role in the epidemic, not a piece of code.** Each slot has a contract: what state it owns, what it provides to other slots, and what it reads from them (§2). A model's code fills the slot if it meets the contract, whatever its internals.

**P2. One owner per piece of state.** Every state an agent carries (diagnosed, on ART, circumcised, FSW, ...) has one owning slot. Other slots read it through an interface; only the owner, or the owner's interface methods, write it. Where a model stores a state somewhere else for convenience (EMOD′ and Optima′ both keep the cascade's record inside H), that is allowed if only the owning slot's interface writes it. §4 lists every place this rule is broken today.

**P3. Interfaces are ours, enforced by our tests.** Starsim doesn't enforce interfaces (**Decided**, `prompts.md`, Starsim v4 notes). Two interfaces exist in code: `CascadeHost` (`cascade/interface.py:18-113`, C's only route to anything else) and the H interface (`swap_design.md` §2.3a, implemented by `EmodH` and `OptimaH`). §2.9 proposes the rest.

**P4. Optional pieces default to "changes nothing".** A model's quirk that another model lacks (Optima's death-before-move products, Optima's pregnancy record) is an optional interface method whose default is the identity. A foreign module then runs unchanged.

**P5. Two standards of equality.**
- **Endpoint identity:** a hybrid built from all of one model's slots equals that model's own `make_sim`, bit for bit, same seed (**Decided**, 27 Oct). Holds by construction when `make_sim` calls the same slot factories.
- **Re-expression in distribution:** when a model is rebuilt in a different form (Optima′ as modules vs declared; EMOD′'s split V vs one module with separate streams), it must agree in distribution over many seeds, not bit for bit.
- Fidelity of each rebuilt model against its original (P1/P2) is separate from both.

**P6. Where a model doesn't separate two slots, they swap together.** Optima has no network (N is inside T) and its 39 populations are both demography and risk (D and R are one block). So between Optima′ and the agent models, N and T swap as one step (NT) and D and R as one step (DR) (**Decided**, D12, 16 Nov). The finer slots stay defined, so the agent models can still swap them between themselves.

**P7. Granularity on the core path.** EMOD′ ↔ Optima′: X, C, H, S, NT, DR, with measurement as its own step on Optima paths (**Decided**, D6, D11, D12). HIVsim takes part at the coarse slots C, V (= T+H+S), RN, D until `sti.HIV` and `sti.ART` are split (§3.3, §7 Q14).

---

## 2. Slot contracts (proposed)

For each slot: what it is for, what it **owns** (state only it writes), what it **provides** (methods and events other slots call), and what it **reads**. Methods marked *(exists)* are in code with that name; *(new)* are proposed here.

### 2.1 D: demography

- **For:** the population: initial people and start year, births and pregnancy, background deaths, ageing, migration or population forcing, and the agent scale.
- **Owns:** alive, age, sex; the pregnancy record (pregnant, 12 weeks, due date); births with their mothers; background death; EMOD′'s node (as a place of residence).
- **Provides:**
  - life events each step: `born`, `mothers`, `twelve_weeks` *(exist on EMOD′ and Optima′ D under these names; HIVsim via `ss.Pregnancy`)*; `six_weeks` *(exists on Optima′ D; EMOD′ computes it in the host)*;
  - `bg_survival(uids)` *(exists, Optima′ only; default 1)*: the chance of surviving background death this step, for Optima's death-before-move products;
  - `SCALE` (people per agent), `DT`, `BURNIN` *(exist as module constants)*.
- **Reads:** H's `hiv_survival` (Optima′ only, for its products); for forcing, everyone's state class (Optima′).
- **Boundary decisions:**
  - **Births to infected mothers:** D creates the baby and reports the mother; whether the baby is infected is T's (mother-to-child transmission, 2.4). Today Optima′ computes MTCT inside D's births (§4 C9). Q1.
  - **Population forcing** (Optima) is D's. When forcing adds people it copies a resident's whole state, across all slots (`optima/modules.py:365-371`). Proposed: accept, documented as D's right to create people with a copied state (Q2).
  - **The 1985 state** (all hybrids start in 1985, **Decided** 9 Nov) belongs to D and S together: EMOD′'s burn-in from 1960.5 is saved with D's model.

### 2.2 R: risk and sex work

- **For:** who is at higher sexual risk and for how long: risk groups, female sex workers and clients, Optima's risk transitions between populations, EMOD′'s STI flag.
- **Owns:** risk group, FSW and client status (current and ever), the STI cofactor flag, and the Optima population label.
- **Provides** (proposed common form, Q3):
  - `fsw(uids)`, `client(uids)`: current sex work, the same meaning in every model *(new; today each model has its own field)*;
  - `risk(uids)`: the model's own risk group *(exists on hosts, meaning differs by model, §6.2)*;
  - `population(uids)`: Optima's 39-population label *(exists on every host, `optima/poplabel.py`)*;
  - `debuts` and `post_debut(uids)` *(exist on every host)*: sexual debut is R's event (Q4).
- **Reads:** D's age and sex.
- **Boundary decisions:**
  - **Debut:** both agent models draw debut ages inside the network (EMOD′ `emod/network.py:263-267`, HIVsim `StructuredSexual.debut`), and EMOD′'s R detects the event (`emod/risk.py:65-68`). Since R and N swap together in both agent models (RN), debut stays inside RN and is exposed through the host. Q4.
  - **Traditional (non-medical) circumcision** is a population characteristic, not a programme. Proposed: R (Q5). Today it's in EMOD′'s S, Optima's T (`propcirc`) and HIVsim's C (`VMMC traditional_prob`, 0).
  - **The STI flag** (EMOD′) is a T cofactor drawn by R at debut; it stays in R.

### 2.3 N: sexual contact

- **For:** partnerships, their types and durations, coital acts, condom use.
- **Owns:** the edges.
- **Provides:** edges with `p1` (man), `p2` (woman), `type`, `acts` this step, `condoms` (share of acts with a condom) *(exists de facto in both agent networks; the spec is to write, `swap_design.md:58`)*.
- **Reads:** D's age, sex, node; R's risk and sex work.
- **Boundary decisions:**
  - Optima has no N: its acts and condoms per population pair are inside its T. So Optima′ ↔ the agent models swap N with T (NT, **Decided** D12).
  - Mother-to-child "networks" (HIVsim's `ss.PrenatalNet`) are part of T's mother-to-child route, not N (Q1).

### 2.4 T: transmission

- **For:** who infects whom: per-act probability by direction and age, cofactors (condoms, circumcision, STI, PrEP), how acts combine within a step, and mother-to-child transmission.
- **Owns:** the infection event and its source and route.
- **Provides:** nothing to others except infections, passed to H as `infect(uids, source, route)`.
- **Reads:** N's edges (or, for Optima, its own acts per population pair); H's `infectiousness(uids)` and `chronic_infectiousness()`; the cofactors: `circumcised` (R/C), PrEP and PMTCT status (C), the STI flag (R); for Optima, the source's place in care and CD4 band (`care_place`, `cd4_band` on the host, for `effdx` and the force of infection's sum over states) and D's survival.
- **Boundary decisions:**
  - **Mother-to-child transmission is T's** (Q1). EMOD′'s T has it (`emod/hiv.py:480-489`); HIVsim's is inside `sti.HIV` (`mtct_prenatal`); Optima′'s is in D's births.
  - **Infectiousness when foreign H** (**Provisional**, 3 Dec, analysis 27): T reads H's infectiousness relative to H's own untreated chronic level and rescales to its own (`RELATIVE`, `emod/hiv.py:539`, `optima/modules.py:427-428`). Q6.
  - **Diagnosis lowering infectiousness** (Optima's `effdx`, 0 in Malawi) is T's, reading C's stage.

### 2.5 H: natural history and ART biology

- **For:** the course of infection and what ART does to it: stages, CD4, HIV deaths, infectiousness by stage; mortality on ART, CD4 recovery, infectiousness suppressed or not.
- **Owns:** infected, stage, CD4 or CD4 band, time since infection, HIV death, on ART and which arm (suppressed or not) as a biological state.
- **Provides** (the H interface, `swap_design.md` §2.3a, with what exists):

| Method | EmodH | OptimaH | sti.HIV + sti.ART |
|---|---|---|---|
| `infect(uids, source, route, fast_forward)` | `emod/hiv.py:159` | `optima/modules.py:572` (ignores fast_forward) | no (infection is a declared transition) |
| `seed(uids, band)` | `:210` | `:596` | no |
| `infected` | yes | yes | yes |
| `infectiousness(uids)` per act, man's insertive act | `:371` | `:604` | no (`rel_trans`, modified by ART) |
| `chronic_infectiousness()` | `:367` | `:610` | no |
| `cd4(uids)` | `:203` | `:620` (value in band, fixed per person) | `cd4` state |
| `who_stage(uids)` | `:245` | no (hosts derive from CD4) | `who_stage()` |
| `on_art(uids)` | `:362` | `:629` | via `sti.ART.on_treatment` |
| `start_art(uids, arm)` / `stop_art(uids)` | no (host maps to `go_on_art`/`go_off_art`, `:320`, `:341`) | `:632`/`:640`, plus EMOD's names `:646`/`:650` | via `sti.ART.start_art`/`stop_art` |
| `switch_arm(uids, arm)` | no | `:654` | no |
| `hiv_survival(uids)` (Optima's products) | no (callers default to 1) | `:614` | no |
| `suppressed(uids)` (in the 3 Dec spec) | no | no | no |
| events: `new_uids`, `sexual`, `n_new`, `dead_uids`, `newly_symptomatic` | `:385-407` | `:711-727` | no (infection log, `ti_infected`, `ti_dead`) |

- **Reads:** D's age (EMOD′ needs its own float32 `emod_age`; Optima′ needs the population band) and `bg_survival` (Optima′); C's ART starts and stops, through `start_art`/`stop_art`.
- **Boundary decisions:**
  - **Remove `suppressed(uids)` from the spec** and read suppression from `cascade_stage()['suppressive']`, as every host does today (Q7). Or add it to both H's; it's one line each.
  - **Who changes the arm after ART starts** (Q8). The arm at start is drawn by C in all three models (EMOD′ `cascade/cascade.py:190-201`; Optima's `p_suppressive` in the target rule, `cascade/pathways.py:218-222`; HIVsim's `vls_coverage`). After the start:
    - EMOD′: failure of the non-suppressive arm is a timer in H (`emod/hiv.py:276-286`);
    - Optima′: failure (`treatfail`) and regain through viral-load monitoring (`regainvs` × `numvlmon`) are cascade rows, switched off from 2020 (C, `switch_arm`);
    - HIVsim: off (`rate_failure` = `rate_regain` = 0).
    - Proposed: failure as biology is H's (EMOD's timer); regain through monitoring is C's (Optima's). Optima's `treatfail` is a rate with no programme in it, so it moves to H; that needs `OptimaH` to own it and the table to drop the row. Alternative: leave both where they are and say so.
  - **The cascade's record stored in H** (EMOD′: `ever_tested`, `diagnosed`, `last_test`, `lowest_cd4`, `ever_art`; Optima′: `place` = undx, dx, care, lost; HIVsim: `hiv.diagnosed`). Proposed: C owns it (P2); its storage in H is accepted when only the host writes it (§4 C1).

### 2.6 S: seeding

- **For:** how the epidemic starts: who is infected at the start and in what state.
- **Owns:** the initial infections and their stage, CD4 band, and initial place in care.
- **Provides:** nothing beyond the infections.
- **Reads:** R's groups (who gets seeded); D's age; H's `seed(uids, band)` or `infect(fast_forward=True)`; the host's `test`, `link_to_care`, `start_art` for people seeded already diagnosed or on ART (Optima's 1990 state).
- **Decided:** seeding is its own step (D11, 16 Nov); all hybrids start in 1985 (9 Nov).
- **Today:** EMOD′'s rule (HIGH risk × coverage at `SeedYr HIGH`, 1980.85 for set 0); HIVsim's 1985 prevalence by risk group × sex × sex work (`init_prev_hiv.csv`); Optima′'s 1990 state by population × 38 states, taken from the calibrated run's 1990 output (`optima/optima_prime.py:476-478`), not from Optima's own initialisation algorithm.
- **Boundary decision:** **Optima's start year** (Q9). Optima′'s S places people in 1990, and hybrids on Optima′'s D already start then. In a 1985 hybrid, Optima's S has no 1985 state. Options: run Optima's S at 1990 into a hybrid started in 1985 (it then overwrites the 1985–1990 epidemic, which is not a seeding); or start Optima-end hybrids in 1990 and treat 1985–1990 as part of the other model's D+S; or derive a 1985 state by running Optima back (not possible: Optima has no pre-1990 data).

### 2.7 C: care cascade and prevention programmes

- **For:** everything a health system does: testing (general, symptomatic, ANC, infant), linkage, pre-ART care, ART initiation and its arm, loss to follow-up and return, the number-on-ART targets and held shares, PMTCT, VMMC, PrEP and PEP.
- **Owns:** diagnosed, ever tested, place in care (in care, lost), ART decisions, PMTCT, PrEP and medical circumcision status, the knob `art_uptake`.
- **Provides:** `cascade_stage(uids)` (through the host) for M and T.
- **Reads and writes everything else only through `CascadeHost`** *(exists; the one interface that's fully enforced in the shared code)*.
- **Forms:**
  - the condensed cascade as a table (`cascade/cascade.py`, EMOD's form; analysis 06);
  - the pathways table (`cascade/pathways.py`, `TableCascade`, Optima's form; analysis 23): rate, target and hold pathways;
  - HIVsim's own interventions (`sti.HIVTest`, `ANCTest`, `ART`, `VMMC`), not yet a table (**Decided** D2, 9 Nov: to be written as one).
- **Boundary decisions:**
  - **The 2020 holds** (Optima's `fixproptx`, `fixpropsupp`) are C's. In Optima′'s modules form they are entirely in C (`hold` rows); in its declared form failure is switched off inside H's treatment block (`optima/optima_prime.py:408-409`). Settled by Q8.
  - **PMTCT:** the decision to give it (who, when, efficacy) is C's; its effect on the baby is T's mother-to-child route (Q1). Optima's own PMTCT is a *number* (`numpmtct`) whose share D applies at birth; the per-woman form exists only with Optima′'s pregnancy record (option A-i, **Decided** 3 Dec).
  - **Infant diagnosis** (Optima's babies of diagnosed mothers are diagnosed at birth, `optima/modules.py:256-257`) is C's, but lives in D. It is switched off when C isn't Optima's (`infant_dx=not foreign_c`). Q10.
  - **PrEP and PEP coverage in Optima** live in T's susceptibility (`alleff`, from `simpars`, not from the table; `optima/modules.py:397`). C's table has PrEP and PEP rows but no module reads them in the modules form. Q11.
  - **ART biology in HIVsim** (mortality on ART, CD4 recovery, infectiousness on ART) lives in `sti.ART`, an intervention that also holds the treatment decisions. Under any foreign C it must stay as a "holder" (`hivsim/components.py:185-190`). Q14.

### 2.8 M: measurement

- **For:** the policy outputs (`swap_design.md` §2.2) and each transmission's source stage.
- **Owns:** nothing in the dynamics. Must not change any draw (except where a model's T draws sources as part of its run, Optima′ modules).
- **Reads:** through the host only: age, sex, risk, infected, `cascade_stage`; plus H's infection and death events.
- **Today:** `common/outputs.py` (`Outputs`, appended by the runner, `swaps/runner.py:96-100`) and `common/transmission.py` (`TransmissionLog`). Sources: tracked for EMOD′'s T and HIVsim's (infection log); drawn from the force of infection's parts for Optima′'s T (`optima/modules.py:470-512`) and declared form (`optima/host.py:123-153`, separate stream).
- **Decided:** each end keeps its model's attribution method, and the switch of method is its own step (27 Oct). On EMOD′ ↔ Optima′ the switch comes with T (Optima's T has no pairs, so it must draw sources).
- **Boundary decision:** formalise H's events as part of the H interface (Q12): `new_uids` (this step's infections), `sexual` (with source), `dead_uids`. Today `Outputs` reads them straight off the disease named `hiv` (`common/outputs.py:30-59`), and has a separate code path for `sti.HIV`.

### 2.9 X: the solver (Optima only)

- **For:** Optima′ as an ODE or as agents.
- **Decided:** its own step, first or last on Optima paths (27 Oct); then placed after the compartmental segment (D6, 9 Nov). With Optima′ as modules, X is the switch from the declared ODE to the modules (`swap_design.md` §2.3a, 3 Dec).
- **Proposed:** X = declared ODE (form 1) → agent modules (form 3), with Optima's own C table in both. The declared agents (form 2) are a check on the way, not an endpoint (§3.2).

### 2.10 Interfaces: what exists and what is proposed

| Interface | Between | Status | Proposed |
|---|---|---|---|
| `CascadeHost` | C ↔ D, R, H; and M | **Exists**: seven hosts (`StisimHost`, `EmodHost`, `EmodHostOnSti`, `OptimaHOnEmodHost`, `ModulesHost`, `EmodHOnOptimaHost`, `OptimaHost`); method matrix in Appendix A | Keep. Add `fsw`/`client` (Q3). Fix `EmodHost.dying` (§6.3) |
| H interface | T, C, D, S, M ↔ H | **Exists** for EmodH and OptimaH (2.5 table); `sti.HIV` does not meet it | Settle `suppressed`, `switch_arm`, `who_stage`, events (Q7, Q8, Q12). HIVsim: Q14 |
| Life events | D → T, S, C | De facto: attributes `born`, `mothers`, `twelve_weeks` read by the name `emoddemog`; Optima′'s on `optima_dr`; HIVsim through `ss.Pregnancy` | One D interface with these names, reached through the host, not by module name (§4 C2) |
| Survival products | D ↔ H, T, C | **Exists** for Optima′ only: `bg_survival`, `hiv_survival`, `survival_by_pop`, host `rate_scale`; default 1 | Keep as optional (P4) |
| Contact edges | N → T | De facto (`ss.SexualNet` fields) | Write the spec (field meanings: acts per step; condom share); EMOD′'s `EmodTOnSti` already maps HIVsim's |
| Cofactor states | R, C → T | People states shared without an owner: `circumcised`, `pmtct`, `pmtct_until`, `prep_eff`, `prep_until`, `sti` | Assign owners (2.2, 2.7); T reads, owner writes (§4 C5) |
| Population label | R → C (Optima's table), T and S (Optima's) | **Exists**: `poplabel.stisim_label`, `emod_label`; `people.optima_pop` on Optima′'s D | Needed for Optima's T and S on agent D: write `optima_pop` from the label (§5) |
| Seeding rule | S | **Exists** as a callable (`EmodS(seeding=)`, HIVsim `seeding_for`) | Generalise to every S |
| Knobs | refit → T, C | **Exists**: `common/knobs.py`; `beta` on T, `art_uptake` on C (Appendix B) | Keep |

---

## 3. What each model has in each slot

### 3.1 EMOD′ (`models/emod/v4/`)

**Built from:** `emod/components.py` factories `make_D`, `make_R`, `make_N`, `make_RN`, `make_T`, `make_H`, `make_S`, `make_V`, `make_C`, `make_M`. `make_sim` uses `SLOTS = ['D', 'RN', 'V', 'C', 'M']` (`:36`). Constants: `HOST = EmodHost`, `SCALE = 100` people per agent, `BURNIN = 1985`, `FIXES = ('mortality', 'reenrol')` (the EMOD team's two fixes, the default since 3 Dec). Variants: `components_published.py` (the files as shipped, `FIXES = ()`), `components_fixed.py` (an alias), `components_fixed_scaled.py` and `components_fixed_seed5.py` (seeding variants).

**Time and scale:** monthly (`dt = 1/12`; inputs assert 365/12 days, `emod/inputs.py:155`); from 1960.5 (`Base_Year`), burnt in to 1985 and resumed (**Decided** 9 Nov; `tests/test_resume.py`); 36,600 agents in 1960 (1%).

**Step order** (Starsim's loop): `start_step` (R assigns Risk; H resets) → D (ageing, deaths, births) → S, T, H `step_state` (circumcision and seeding; MTCT and `p_act`; progression and HIV deaths) → N → R (debut, sex work), then C → S, T, H `step` (exposure and infection) → deaths → analyzers.

**Random streams:** NumPy, one per module from `rand_seed`: N +1 (Numba global +2), R +3, D +4, S/T/H `[+5, k]` each (D15, **Decided** 3 Dec), interpreted cascade +6, condensed `Holder` +7.

| Slot | Code | Mechanism | Inputs | Parameters (fitted per set unless noted) | Kept from EMOD, deliberately | Verified |
|---|---|---|---|---|---|---|
| **D** | `EmodDemography` (`emod/demography.py:40-131`) | 3 nodes; ages from the CDF; float32 `emod_age`; background death `rate·dt`; pregnancy 280 days, conception `r/(1−280r)·dt` at ages 14–45; births follow the mother's node | `Demographics_Malawi.json` (init pop × 0.01, age CDF, fertility, mortality × `ResultScaleFactor·365`) | None fitted. Mortality fix on by default (`inputs.FIXES`) | EMOD's float32 ages; Starsim's ageing off | Bit-identical to REF 5df2972 (`tests/test_components.py`); resume = continuous |
| **R** | `EmodRisk` (`emod/risk.py:23-90`) | Risk LOW/MEDIUM by node at start; debut detected from N's debut age; STI flag at debut; sex work drawn by node and sex with an uptake delay, HIGH while active, Weibull/uniform dropout | Risk overlay `Initial_Distribution` by node; campaign's sex-work and STI events | `Initial_Distribution__KP_Risk_<Province>` | | As D |
| **N** | `EmodNetwork` (`emod/network.py:191-453`) | EMOD's pair-forming algorithm: queues, 4 types (transitory, informal, marital, commercial), rates frozen after the 15-year burn-in (1975.5), Weibull durations, Poisson acts × dilution, forced first act, condoms by sigmoid by node | `PFA_Overlay_Malawi.json`, `Risk_Assortivity_Overlay_Malawi.json`, config | Formation rates, extra-relational probabilities, maxima, assortativity, debut Weibull | Numba matching; known differences in `emod/README.md` (queue removal; 50,000-candidate cap not applied) | As D; `emod/test_adapters.py` |
| **T** | `EmodT` (`emod/hiv.py:448-550`) | Per act: H's infectiousness × STI multiplier × beta; acquisition multiplier by female age or circumcision; PrEP; condom per act; acts in random order, first hit wins; source tracked. MTCT at birth: probability × ART or PMTCT multiplier | `config.json` HIV keys; circumcision efficacy from the campaign | `Base_Infectivity`, `Male_To_Female_Relative_Infectivity_Multipliers`; knob `beta` | EMOD's per-act arithmetic (probabilities multiplied, not hazards) | Split cases bit-identical to EmodHIV as one module (d7f950e) under a shared stream; separate streams within noise (analysis 27, `d15.txt`) |
| **H** | `EmodH` (`emod/hiv.py:73-445`) | Prognosis drawn at infection by age (Weibull); stage timers; √CD4 linear decline; symptoms; ART: CD4 recovery, suppression after 183 days, failure timer in the non-suppressive arm; ART mortality from `ARTMortalityTable` by CD4 at start and time on ART | `config.json`; ART tables from the campaign | Constants only (WHO stage, CD4 recovery); `Base_Infectivity` is fitted but used by T | EMOD's prognosis structure (CD4 follows time to death) | As T; `test_h_swap_hybrids` (runs) |
| **S** | `EmodS` (`emod/hiv.py:553-609`) | Traditional circumcision from `circ_year` by node; at `seed_year`, HIGH-risk × `seed_coverage` infected with fast-forward | Campaign `OutbreakIndividual`, `TraditionalMaleCircumcision` | `SeedYr HIGH` (set 0: 1980.85), `Demographic Coverage` (set 0: 0.0109) | | As T |
| **C** | Condensed cascade (`emod/components.py:215-248` → `cascade/cascade.py:233-319`) on `EmodHost` (`emod/cascade_host.py`); also `interpreted` (`EmodCascade`, the campaign as written) and `compiled` (`compile_campaign.py`) | Pathways from the campaign: HCT uptake by debut and interval, symptomatic presentation, staging and linkage (sigmoids), ANC, ART start with arm by sex and age, dropout and re-enrolment, VMMC and PrEP as numbers (flows, scaled to agents) | `campaign_Malawi_20251215.json` (§6.1); table derived at run time by `extract_cascade.extract`; written to `cascade/tables/malawi_emod_set000_*.csv` | ART link and pre-ART link sigmoids; knob `art_uptake` | The three forms agree within noise (analyses 04–06); the condensed is the one used in swaps | Bit-identical cases for all three; `test_emod_endpoint` (runner = harness) |
| **M** | `Outputs(EmodHost, scale=100)` (runner); `Snapshots`, `EmodReport` (`emod/harness.py`, added by `make_C`) | Tracked source from `hiv.sexual` | | | | `test_emod_endpoint`, `test_emod_run_and_outputs` |

**Fused or partly fused in EMOD′:** traditional circumcision in S; MTCT and acquisition cofactors in T reading D and C states; debut age in N, debut event in R; the cascade's record in H; measurement spread over H (logs), C (reports added by `make_C`), `harness.py` and the runner; six weeks old computed in the host, not D. R and N need each other (`risk` ↔ `debut`), so they swap as RN.

### 3.2 Optima′ (`models/optima/v4/`)

**Three forms**, all from the same Malawi project (`Malawi_20220912.prj`, saved by Optima 2.11.4) through `models/optima/reference/optima_malawi_ref.obj`:

| Form | Built by | What it is | Checked against | Result |
|---|---|---|---|---|
| **F1, declared ODE** | `optima_prime.make_sim(components=compare.COMPONENTS['E'])` (`:614-631`) | One disease `optima`: 38 states (6 CD4 bands × undx, dx, care, lost, usvl, svl, plus 2 susceptible) × 39 populations; `ForcePopsize` and `CascadeTargets` write the engine's compartments | Optima at dt = 0.2, each output and year 2000–2020, 2% standard | Within 2% except new infections in 2017 (2.18%) and 2020 (2.38%) (rerun 7 Dec, 38 s; same as 30 Oct). By population, small groups 6–7% (85+, 0–4) |
| **F2, declared as agents** | `agents.make_sim()` (`:153-172`) | F1's graph as agents; forcing as declared migration; ART targets by `ss.move`; host `OptimaHost`, sources drawn by `OptimaTracker` on its own stream | F1 | 400k agents: every output's mean over 2000–2020 within 0.35%, no year > 1.6% (analysis 20) |
| **F3, agent modules** | `components.make_sim()` (`:172-185`): `OptimaDR` (D+R), `OptimaS`, `OptimaT`, `OptimaH`, `TableCascade` (C) on `ModulesHost` | Separate modules talking through the H interface and the host | F2 in distribution (64 seeds); F1 at 2% | Within noise of F2 once the deliberate order difference is set aside (D16); stocks within 2% of F1 every year; flows in 2020 above 2% (deaths +8.5%, infections +4.9%) (analysis 26) |

The Optima end on agents is F3. X is F1 → F3 (2.9).

**Time and scale (F3):** dt = 0.02 years (`DT`, `components.py:326`), from 1990, 100,000 agents. Every rate is Optima's per-step probability at dt = 0.2 divided by 0.2 (**Decided** 30 Oct: Optima′ keeps Optima's handling of time, quirks included).

**Quirks kept** (**Decided** 30 Oct), and where each lives in F3:
- death before every other move (Optima's products `(1−d)(1−bg)`): `hiv_survival` (H), `bg_survival` and `survival_by_pop` (D), host `rate_scale`;
- at least one step per stage (stay ≈ τ + 0.1 y): `OptimaH`'s band moves per 0.2 years;
- 63% suppressed at ART start: `p_suppressive = 0.632` in the target rule (C);
- age-band skipping (version 2.11 ageing): `OptimaDR.transfers` (`modules.py:158-162`);
- Optima's dt = 0.2 input series;
- Optima's order: the cascade doesn't act on people dying in the step (D16, **Decided** 3 Dec);
- stepping within a step (`OptimaH.MIDSTEP`, on): people entering a band get its rates for the rest of the step, as the declared engine does;
- PMTCT counted twice for mothers on ART (`2·pmtcteff`), as Optima does.

**Random streams (F3):** from `rand_seed`: T +2203, C +2311, D +2401 (pregnancy +2402), H +2501, S +2601.

| Slot | F3 code | Mechanism | Inputs (`simpars` keys) | Parameters | Verified |
|---|---|---|---|---|---|
| **D (+R)** | `OptimaDR` (`modules.py:94-371`) | Each step, from the classes at its start (no HIV, HIV not on ART, on ART, diagnosed): forcing flows; background death and departures as competing risks (death before move); births by mother's class, drawn as Poisson agents; infected births through H; forcing arrivals as clones of residents; ageing and risk transfers in Optima's order; `people.age` and `female` set from the population | `death`, `popsize`, `forcepopsize`, `agetransit`, `agerate`, `risktransit`, `birth`, `birthtransit`, `mtctbreast`, `mtctnobreast`, `breast`, `effpmtct`, `numpmtct` | `OPTIONS` (`age_skip`, `age_scale`, `skip_scale`, `risk`); none fitted | `test_births_and_forcing` (F3 = F2 arithmetic, rtol 1e-10); pregnancy tests (A-i, A-ii) |
| **N** | none (inside T) | | | | |
| **T** | `OptimaT` (`modules.py:374-512`), `optima_t` | Start of step: sources grouped by place × CD4 band, weighted by H's infectiousness; Optima's force of infection (whole and fractional acts in 0.2 y, `inhomo` from prevalence, condoms per act type, circumcision, STI, PrEP/PEP coverage); after C: exposure of those present at the start and not dying; source drawn from the force's parts, then an agent in that cell | `cd4trans*`, `transnorm`, `effdx`, `efftx*`, `acts*`, `cond*`, `effcondom`, `transm*`, `force`, `inhomo`, `prep`, `pep`, `propcirc`, `stiprev`, ... | `force`, `inhomo` (Optima's calibration); knob `beta` | `test_force_of_infection` (F3 rate = F1 rate, rtol 1e-10) |
| **H** | `OptimaH` (`modules.py:515-727`), `hiv` | One competing draw per step over HIV death and band moves (death first); place and band per agent; ART into svl/usvl; symptomatic at band < 50 | `prog*`, `death*`, `deathsvl`, `deathusvl`, `svlrecov*`, `usvlprog*`, `usvlrecov*` | None fitted | `test_h_interface`; analysis 26 in distribution; no unit test of the draw or `MIDSTEP` |
| **S** | `OptimaS` (`modules.py:730-789`) | At init: exact split of each population into its 38 states; seeds into bands through H; diagnosis, care, ART through the host | 1990 state = the calibrated run's 1990 output (not Optima's initialisation algorithm) | | Only via `test_runner_endpoint` and the H-swap hybrids |
| **C** | `TableCascade` (`cascade/pathways.py:39-236`) on `ModulesHost`, table `cascade/tables/malawi_optima_params.csv` (35 rows, from `extract_cascade.py`) | Rates as competing risks × `rate_scale`; regain as a number spread over those on ART; number on ART filled from care, lowest CD4 first before 2018; held shares from 2020; PMTCT per woman when D keeps a pregnancy record | `hivtest`, `aidstest`, `linktocare`, `leavecare`, `returntocare`, `numtx`, `treatfail`, `regainvs`, `numvlmon`, `fixprop*` | Knob `art_uptake` (× `hivtest`, `aidstest`) | ODE with the table = own cascade (rtol 1e-9, `test_ode_table_is_own`); agents within 5% of the 2008 target |
| **M** | `Outputs(ModulesHost)` | Sources drawn by T (part of the run) | | | `test_outputs_match_disease` (F2) |

**Fused in Optima (structural, P6):** D with R (the 39 populations); N with T (acts per population pair). **Fused in F1/F2 only:** H with C (each state is a CD4 band × a place in care, and moves combine progression with the cascade's chance). F3 separates H from C, which is why the H swap needed F3.

**C pieces still outside C in F3:** Optima's own PMTCT share (`numpmtct`) and infant diagnosis in D (`modules.py:338-346`, `256-257`); PrEP, PEP and traditional circumcision coverage in T, read from `simpars`, not the table; the place record (undx, dx, care, lost) in H's `place`.

**Unexplained or untested in Optima′** (each for Q13):
- The 2020 jump in new infections (F1 vs Optima: 1.65% in 2019, 2.38% in 2020) also appears in the step-explicit harness at a small step (`docs/optima_inventory.md` line 91), so it comes from how the 2020 holds behave at a smaller step, not from the translation. Candidates found today: Optima′ takes the held proportion from the compartments when the intervention runs (`optima_prime.py:558-559`), Optima from `people[:,:,t]`, the start of its 0.2-year step; and holding `propsupp` switches off failure and regain at the same moment.
- `fixproppmtct = 2020` (Optima holds the PMTCT share from 2020) isn't implemented; probably no effect (the share is capped at 1 by then), not checked.
- The reverse risk transfer uses the `popsize` input series where Optima uses current counts (`optima_prime.py:473`, `modules.py:169`); equal only while forcing holds the sizes.
- In F3, Optima's "diagnosed and progressed in one step" is two independent draws (H and C); the marginal rates match by construction, not tested directly.
- F3 flows in 2020 depart from F1 by more than their SE (analyses 20, 26: target-driven ART on agents).

### 3.3 HIVsim (`models/hivsim/`, STIsim)

**Built from:** `hivsim/components.py` factories; `make_sim` uses `SLOTS = ['D', 'RN', 'V', 'C', 'M']`, builds an `sti.Sim` (`SIM`). `make_R`, `make_T`, `make_S` return `{}`: R is inside `StructuredSexual`; T, H and S are inside `sti.HIV`. `HOST = StisimHost` (`hivsim/stisim_host.py`).

**Time and scale:** monthly; from 1985; 10,000 agents (about 760 people per agent); stop 2021–2022.

**Reference parameters** (`hivsim/reference/pars.json`): **provisional** (9 Nov), the best run of hivsim_malawi experiment 03, fitted with on-ART mortality off. On-ART mortality is now on by default (`make_art`, EMOD's table), so the fit will change; the pairing design wants ≥ 10 accepted runs, which don't exist yet. `components.pars(pid)` returns the one set for every pid.

**Step order:** pregnancy → deaths → `hiv.step_state` → `structuredsexual` → `prenatalnet` → general testing → low-CD4 testing → ANC testing → ART → VMMC → `hiv.step` (transmission) → deaths.

**Random streams:** Starsim distributions throughout (per-agent common random numbers), except the condensed cascade's `Holder` (NumPy, +7) and `TableCascade` (+2311).

| Slot | Code | Mechanism | Inputs (`malawi/data/`) | Parameters (provisional fit in bold) | Verified |
|---|---|---|---|---|---|
| **D** | `sti.Sim.process_demographics` → `ss.Pregnancy`, `ss.Deaths`, `ss.People` | Declared Starsim demography; ageing on; no migration | `malawi_age_1985.csv`, `malawi_asfr.csv`, `malawi_deaths.csv` (WPP; non-AIDS deaths: 15+ by `dedup_deaths`, 0–14 by UNAIDS child AIDS deaths) | Starsim defaults (breastfeeding 0.75 y) | Identity cases `hivsim_*` |
| **R (in N)** | `StructuredSexual` (`sti/networks/mf.py`, `fsw.py`) | Risk groups 0/1/2 by sex; concurrency by group; sex work: ever-FSW/client share, age at start, duration | none | **`prop_f0` 0.832, `prop_m0` 0.613**, **`fsw_shares` 0.0547, `client_shares` 0.230** | STIsim tests |
| **N** | `StructuredSexual` + `ss.PrenatalNet` | Stable, casual, one-time, sex-work edges; age-difference matching; durations by age × risk; acts lognormal(80/y); condoms by partnership type × year | `condom_use.csv` × **`condom_scale` 1.286** | **`f1_conc` 0.0528, `m1_conc` 0.199**; debut lognormal(20, 3) F, (21, 3) M | STIsim tests |
| **T (in sti.HIV)** | `sti.HIV.infection` (`sti/diseases/hiv.py:93-99`) | Declared transmission on hazards; condoms as a modifier; MTCT by the prenatal network (no breastfeeding network in this setup) | | **`beta_m2f` 0.00798**, `rel_beta_f2m` 0.5, `beta_m2c` 0.025/month, `eff_condom` 0.9, `eff_circ` 0.6; acute ×5.3 (ART-naive), CD4 < 200 ×8; knob `beta` | STIsim `test_hiv.py` |
| **H (in sti.HIV + sti.ART)** | `sti.HIV` (natural history), `sti.ART` (ART biology, `sti/interventions/hiv_interventions.py:289-1090`) | Acute (1.7 months), latent (10 y), falling (3 y); CD4 from 800 to 500, falling to 0; death by CD4 band (0.3/y below 50), ×0.74 for women; ART stops progression, CD4 recovers logistically, falls after stopping; ART mortality from EMOD's table (CD4 at start × time on ART) | | CD4 death bins and rates; ART efficacy 0.99 / 0.35, 6-month ramp | STIsim tests (CD4, AIDS time, ART mortality) |
| **S (in sti.HIV)** | `sti.HIV(init_prev_data=)` | 1985 prevalence by risk group × sex × sex work, back-dated into stages | `init_prev_hiv.csv` | **`rel_init_prev` 1.084** | identity only |
| **C** | `make_C` (`components.py:168-182`): own = `HIVTest` (general, low-CD4) + `ANCTest` + `ART` + `VMMC`; or `condensed` / `table` (another model's table on `StisimHost`) | Testing scaled up linearly from **`test_start` 2009.09** to 2020, men × **`test_rel_m` 1.964**, × **`test_scale` 1.179**; ANC from 2004; ART to the number on ART, by CD4 and care seeking, with suppressed share from `vls.csv`; people stop after ~3 y and are refillable; VMMC by age | `n_art.csv`, `vls.csv`, `vmmc.csv` | as bold | STIsim tests; identity cases; analysis 07 |
| **M** | `Outputs(StisimHost)`; `ss.infection_log()` (added by `make_V`) | Tracked source from the infection log (sexual route only) | | | `hivsim_runner` identity case |

**Fused in HIVsim:** T, H and S are one module (`sti.HIV`); R and N are one (`StructuredSexual`); ART's biology and ART's programme are one module (`sti.ART`), and ART writes HIV's internals (`hiv.cd4`, `hiv.rel_sus`, `hiv.pars`) and modifies its transitions by name. HIVsim's C reads ART's state for testing eligibility (`malawi.py:55`). HIVsim's cascade isn't a table yet.

**What this means for swaps:** HIVsim can swap C (another model's table on `StisimHost`), V as a whole, RN as a whole and D. To swap T, H or S on their own with HIVsim, `sti.HIV` has to be split into T, H and S modules behind the H interface, and `sti.ART` into biology (H) and programme (C). That is STIsim work, upstream (Q14).

**HIVsim reference caveat:** with the provisional fit, general and low-CD4 testing are zero before 2009 (`malawi.py:45-46`) and ANC starts in 2004, so the number-on-ART input from 1991 (10,761 by 2004) can't be met before 2004, and men have no route onto ART before 2009 (as experiment 03 found). The reference needs refitting before it is an endpoint for anything but plumbing.

---

## 4. Couplings that cross slot boundaries

Every place found where a piece reaches across a boundary without an interface. **Treatment:** *interface* = route it through an interface (work in §8); *accept* = documented as allowed; *fix* = a bug or trap.

| # | Coupling | Model | Where | Blocks | Treatment |
|---|---|---|---|---|---|
| C1 | The cascade's record lives in H and is written by C directly, not through the host | EMOD′ interpreted/compiled cascades (`emod/emod_cascade.py:233-264`); HIVsim's `HIVTest`, `ANCTest`, `StisimHost.test` write `hiv.diagnosed` | | Accept: the interpreted and compiled cascades aren't used in swaps (the condensed form is); HIVsim's own C isn't swappable until it's a table. In the swap forms (condensed, table), C writes only through the host |
| C2 | D read by module name: `sim.demographics.emoddemog` (`born`, `mothers`, `preg_days`, `twelve_weeks`), `optima_dr` | EMOD′ T, S, host, cascades, reports; Optima′ T, H, host (`modules.py:74-77`) | Optima's D under EMOD′'s T/S (DR step) | Interface: one D life-events interface read through the host. Today `EmodPeople` fakes the name `emoddemog` on HIVsim's D (`emod/adapters.py:79`) |
| C3 | D-specific people fields: `emod_age` (EMOD′; read by R, T, H, host, Optima's poplabel, HIVsim's `seeding_for`); `optima_pop` (Optima′; read by T, S, host) | EMOD′, Optima′ | Optima's T, S on agent D; EMOD′'s T, S, H on Optima's D | Interface: `age_years(uids)` and `population(uids)` from the host (both exist); EMOD's float32 ages as an adapter field |
| C4 | N's `debut` read by R and C by network name `emodnet`; R's `new_debuts` by name `emodrisk` | EMOD′ | | Accept inside RN; route C's reads through the host (exist: `post_debut`, `debuts`) |
| C5 | Cofactor states with no owner: `circumcised`, `pmtct`, `pmtct_until`, `prep_eff`, `prep_until` (declared in `emod/hiv.py:66-70`; T owns `circumcised` in Optima′, `modules.py:393`) | all | NT step | Interface: owners per 2.2 and 2.7; T reads |
| C6 | T checks the type of H (`isinstance(self.hiv, EmodH)`) | EMOD′ (`emod/hiv.py:539`) | | Accept: it's the "relative to chronic" rule for a foreign H (Q6) |
| C7 | M reads H's step attributes straight off `sim.diseases.hiv` (`sexual`, `new_uids`, `dead_uids`), with a separate path for `sti.HIV` | shared (`common/outputs.py:30-59`) | | Interface (Q12) |
| C8 | Engine writes and reads: `ForcePopsize`, `CascadeTargets` write `engine.y`; `state_counts` reads it; a module-global count cache | Optima′ F1, F2 | Nothing in F3 | Accept: confined to F1/F2; F3 has none |
| C9 | C inside D: Optima's PMTCT share (`numpmtct`) and infant diagnosis in births | Optima′ (`modules.py:338-346`, `256-257`) | C step cleanliness | Interface: move PMTCT's decision to C and its effect to T's MTCT (Q1, Q10). Today switched off when C is foreign |
| C10 | C inside T: PrEP, PEP, traditional circumcision coverage | Optima′ (`modules.py:397`) | C step: EMOD's PrEP on Optima's people is a no-op (`ModulesHost.start_prep`) | Interface: T reads per-person status (Q11) |
| C11 | D clones every module's people arrays for forcing arrivals | Optima′ (`modules.py:365-371`) | | Accept (Q2) |
| C12 | ART ↔ HIV in STIsim: ART writes `hiv.cd4`, `hiv.rel_sus`, `hiv.pars`; modifies HIV's transitions by name; HIV calls ART's methods and folds in ART's deaths | HIVsim | Any fine swap with HIVsim | Upstream STIsim (Q14) |
| C13 | Hard-coded names: disease `hiv`, network `structuredsexual`, `emodnet` | all | | Accept, as the convention: H is always named `hiv` |
| C14 | `EmodHost` reads C's inputs (ART tables) through H (`self.hiv.inp.events`) | EMOD′ (`cascade_host.py:33`) | EMOD's C on another H: the tables must come with C | Interface: C passes its tables (works today because EMOD's C on a foreign H uses that H's host) |
| C15 | N calls R during warm-up (`EmodNetworkAt.warm_up` → `EmodRiskAt.start_history`) | EMOD′ adapters | | Accept inside RN |
| C16 | S reads R by forcing R's initialisation (`init_prev_by_group` calls `nw.init_post()`) | HIVsim (`sti/diseases/sti.py:276`) | | Upstream, small |

---

## 5. What can be swapped today, and what each other swap needs

Status: **built** (runs through the runner, tested at least for running), **untested** (code path exists, never run), **not built**. "A on B" = model A's slot in a hybrid where every other slot is B's.

### 5.1 EMOD′ ↔ Optima′ (the core path)

| Step | EMOD′'s on Optima′ | Optima′'s on EMOD′ | What's missing |
|---|---|---|---|
| X | n/a | n/a | Built: F1 and F3 (analysis 26); not a runner slot (`ORDER` has no X; it is two configs) |
| C | Built (analyses 24, 27–29; with pregnancies A-i, **Decided** 3 Dec) | Built (`test_optima_c_on_emod_draws_pmtct`) | Only Q1/Q10/Q11 cleanliness |
| H | Built (`EmodHOnOptima`, analysis 27) | Built (`OptimaHOnEmodHost`) | Q6 (units), Q8 (arm switching) |
| S | Not built: `EmodS` reads `people.risk` and `emoddemog.born` | Not built: `OptimaS` needs `optima_pop`; and the 1990 vs 1985 problem | Seeding rule through the host's `risk`/`population`; Q9 |
| NT | Not built: `EmodN`+`EmodT` on Optima's D need EMOD's people fields and a network on people with no partnerships | Not built: `OptimaT` needs `optima_pop` | EMOD's side: `EmodPeople`-style adapter on Optima's D (EMOD's network needs node, Risk, debut). Optima's side: write `optima_pop` from the label on EMOD's people each step |
| DR | Not built | Not built | Follows from NT: once both T's run on both D's, DR is the last swap |

### 5.2 HIVsim ↔ EMOD′

| Hybrid (D, RN, V, C) | Status |
|---|---|
| The five sequential hybrids, order C → V → RN → D (HHHH, HHHE, HHEE, HEEE, EEEE) | Built (analysis 16; `test_path_hybrids`); endpoints exact. Ran on STIsim ebbc8e7 with on-ART mortality off; the default is now on |
| HIVsim's C on EMOD′'s V | Not built: HIVsim's C builds `sti.ART`, which needs `sti.HIV` (needs HIVsim's cascade as a table, D2) |
| HIVsim's V on EMOD′'s RN or D | Not built: `sti.HIV` has no H interface |
| HIVsim's RN on EMOD′'s D, with EMOD′'s V | Not built (raises, `emod/components.py:150-151`) |
| HIVsim's S on EMOD′'s V | Untested (`seeding_for` exists) |

So the 16-hybrid lattice (Shapley) on these four slots isn't buildable; only the one order is.

### 5.3 HIVsim ↔ Optima′

| Step | HIVsim's on Optima′ | Optima′'s on HIVsim |
|---|---|---|
| C | Not built (HIVsim's cascade as a table) | **Untested**: `TableCascade` on `StisimHost` with HIVsim's `for_cascade`; analysis 23 smoke-ran HIVsim's own `cascade='table'` with Optima's table. `StisimHost` has no `switch_arm`, `link_to_care`, `lose_from_care`, so Optima's failure, regain and care moves are no-ops |
| H | Not built (`sti.HIV`) | Not built: Optima's host raises for any D other than Optima's or EMOD's (`optima/components.py:369`) |
| S, NT, DR | Not built | Not built (no `optima_pop`) |

HIVsim ↔ Optima′ becomes cheap once the Optima pieces of 5.1 exist and HIVsim's V is split (`swap_design.md` §2.3).

---

## 6. Problems found while writing this

1. **The campaign behind EMOD's published results.** The campaign named in `config.json` is overridden by `scenarios.csv`: `run_scenarios.py:108-113` names each experiment `<template set>-<campaign>-<scenario>` from that file, and the published transmission experiment is `Baseline-campaign_Malawi_20220422_recalib-transmission___2023_11_04` (`mwi_transmission.Rmd:37`). So the published runs used `campaign_Malawi_20220422_recalib.json`, while we run `campaign_Malawi_20251215.json`. The 2022 file is in the EMOD team's public repo (github.com/BershteynLab/MWI_MIHPSA, `InputFiles/Templates/`), with the `config_transmission.json` it was run with. Compared with ours, it has no random draw between suppressive and non-suppressive ART at ART start and no PrEP. This is the leading explanation of the ~35% excess in EMOD's total (analysis 25), and is being tested (analysis 30).
2. **"High risk" means different things.** `Outputs` stratifies by `risk == 2`, and `measure()`'s `fsw` target is women at risk 2. On EMOD′ that's current sex work; on Optima′ FSW and clients; on HIVsim it's StructuredSexual's risk group 2, not sex work (`stisim_host.py:167-168`). HIVsim's own `targetfit.py` uses current FSW. So the FSW prevalence target means something else on HIVsim's D. Fix: Q3.
3. **`EmodHost.dying` counts only HIV deaths** (`hiv.dead_uids`), while every other host counts all deaths. So EMOD's C acts on people dying of other causes in the step. Small, but it is a difference between hosts that isn't a model difference. Fixed 9 Dec (`ti_dead <= ti`, as `StisimHost`); analysis 31.
4. **The run store can reuse old runs when parameter sets change.** The hybrid ID (`swaps/runner.py:146-154`) hashes the choice, stop, code and pins but not the parameter-set IDs, and a run is skipped if its file exists (`:248`). No result so far is affected (every swap analysis used EMOD sets 0, 25, 50), but changing `pairs` would silently reuse runs. Fixed 9 Dec: `run` checks a stored run's pids in the store's manifest and refuses a mismatch (the ID is unchanged, so existing stores stay valid); `test_store_pids`.
5. **`own()` treats a slot absent from the choice as the model's own** (`emod/components.py:49-55`, `hivsim/components.py:53-59`). With a choice in fine slots (R, N or S, T, H), the coarse checks `own(ctx, 'RN')` and `own(ctx, 'V')` return True even when the fine slots are another model's. Fix: check the fine slots too.
6. **Two default mismatches that could bite:** `inputs.load(pid)` defaults to no fixes while EMOD′'s default is the EMOD team's two fixes (`emod/inputs.py:144` vs `components.py:40`; `adapters.make_sim` calls the former); `harness.make_sim` defaults to no cascade while the factories default to `condensed`.
7. **Random stream collisions:** `EmodPeople` and EMOD's interpreted cascade both use `rand_seed + 6` (never in one sim today); `OptimaT` and `OptimaTracker` both +2203 (different forms).
8. **Missing pieces in the runner:** Optima′ has no `make_M` (`M=optima` fails); `build` needs V or H in the choice to pick the host for `Outputs`; no X, NT or DR slot names (configs must list hybrids explicitly).
9. **Untested knob:** HIVsim's `beta` and `art_uptake` have no test (`test_knobs_act` covers EMOD′ and Optima′).
10. **HIVsim reference:** see the caveat in §3.3.

---

## 7. Decisions needed

The decisions to settle first are the ten in `components.md`; these are the code-level ones under them. Where they overlap: Q1 = decision 4, Q3 = 5, Q6 = 7, Q8 = 2, Q9 = 6, Q10 and Q11 = 8, Q13 = 9, Q15 = 10. Q15's scope is superseded by decision 10, and the network items below (NT, D12) by decision 3.

| # | Decision | Proposed |
|---|---|---|
| Q1 | Where mother-to-child transmission lives: T (with D giving births and mothers, C giving PMTCT status), or its own slot | T. Optima′'s births then report mothers' classes and T computes the infected share; Optima's PMTCT number moves to C |
| Q2 | Population forcing may create people by copying a resident's whole state across slots | Accept, documented |
| Q3 | One meaning for sex work across models: hosts provide `fsw(uids)` and `client(uids)` (current), and outputs and targets use them instead of `risk == 2` | Yes |
| Q4 | Debut stays inside RN (drawn by N, as in both agent models), exposed through the host | Yes |
| Q5 | Traditional circumcision belongs to R (a population characteristic); medical circumcision to C | Yes |
| Q6 | Infectiousness units when H is foreign: relative to H's own untreated chronic level, rescaled to T's | Yes (provisional since 3 Dec) |
| Q7 | Drop `suppressed(uids)` from the H interface; suppression read from `cascade_stage` | Drop |
| Q8 | Arm changes after ART start: failure as biology in H, regain through monitoring in C (moves Optima's `treatfail` from the table to `OptimaH`) | Yes; or leave as is and record |
| Q9 | Optima's 1990 start in 1985 hybrids: (a) Optima's S at 1990 overwrites; (b) hybrids on Optima's D start in 1990; (c) something else | (b), which is what happens today (hybrids on Optima′'s D start in 1990, `make_D`), with 1985–1990 part of the other model's D+S. It departs from "all hybrids start in 1985" (9 Nov), so it needs recording |
| Q10 | Optima's infant diagnosis at birth is C's | Yes (already off under a foreign C) |
| Q11 | Optima's PrEP, PEP and traditional circumcision coverage: T reads per-person status from C (and R), not coverage from `simpars` | Yes. In Malawi PrEP and PEP coverages are small; check the effect is within noise before and after |
| Q12 | H's events (`new_uids`, `sexual` with source, `dead_uids`) become part of the H interface, and `Outputs` uses them for every H | Yes |
| Q13 | Optima′ sign-off: accept F1 at "within 2% except new infections 2017 (2.2%) and 2020 (2.4%)", with the 2020 cause investigated but not blocking; F3 as the Optima end on agents, compared with F1 on stocks and on flows up to 2019 | Yes |
| Q14 | HIVsim at fine slots: split `sti.HIV` into T, H, S modules behind the H interface, and `sti.ART` into biology (H) and programme (C), upstream in STIsim; until then HIVsim swaps at C, V, RN, D only | Yes, for January; it's the largest piece of work here |
| Q15 | Scope for 15 Dec: present the component map (this document), the C and H steps both ways, and the reference gaps; S, NT, DR and HIVsim ↔ Optima′ in January | Yes |

---

## 8. Work to make every slot swappable

The order of work in `components.md` takes precedence; this is the code-level detail of the slot steps, in order. "Size": S = hours, M = a day, L = several days.

| # | Work | Unlocks | Size | Depends on |
|---|---|---|---|---|
| 1 | Fixes from §6: pids in the hybrid ID; `own()` on fine slots; `EmodHost.dying`; the `inputs.load` default; `make_M` for Optima′ | Safe runner | S | |
| 2 | Sex work and risk in hosts (`fsw`, `client`), outputs and targets (Q3) | Comparable FSW outputs | S | Q3 |
| 3 | Life-events and population interfaces through the host (C2, C3): Optima's T and S read `population()` and `age_years()`; EMOD's T and S read `born`/`mothers` and `risk` through the host | S step both ways | M | Q9 |
| 4 | Cofactor ownership (C5, C10; Q5, Q11): owners write, T reads | NT step cleanliness | M | Q5, Q11 |
| 5 | MTCT in T for Optima′ (C9; Q1) | NT and DR steps | M | Q1 |
| 6 | Optima's T on agent D: `optima_pop` written from the label every step on EMOD's people | NT (Optima's on EMOD′) | M | 3 |
| 7 | EMOD's N and T on Optima's D: an `EmodPeople`-style adapter (node, Risk, debut, float32 ages) on `OptimaDR` | NT (EMOD's on Optima′) | L | 3 |
| 8 | DR both ways, then the full core path with endpoint identity; the 6-slot Shapley lattice | The decomposition | M | 5–7 |
| 9 | H's events interface (Q12) and arm switching (Q8) | Clean M; H step consistency | S–M | Q8, Q12 |
| 10 | HIVsim's cascade as a table (D2) | HIVsim's C on others; the HIVsim ↔ EMOD′ lattice | M | |
| 11 | Split `sti.HIV` and `sti.ART` upstream (Q14) | HIVsim at fine slots; HIVsim ↔ Optima′ | L | Q14 |
| 12 | Refit HIVsim's reference with on-ART mortality and earlier testing | HIVsim as a real endpoint | L | |

---

## Appendix A. `CascadeHost` methods by host

Legend: line = implemented in that file; *inh* = inherited; *default* = the interface default; *no-op*; *raises*. Hosts: **St** `StisimHost` (`hivsim/stisim_host.py`); **Em** `EmodHost` (`emod/cascade_host.py`); **EmSti** `EmodHostOnSti` (`emod/adapters.py:153`); **OHE** `OptimaHOnEmodHost` (`optima/on_emod.py:28`); **Mod** `ModulesHost` (`optima/modules.py:792`); **EHO** `EmodHOnOptimaHost` (`emod/on_optima.py:135`); **Decl** `OptimaHost` (`optima/host.py:156`). EmodHost line numbers below are in its file.

| Method | St | Em | EmSti | OHE | Mod | EHO | Decl |
|---|---|---|---|---|---|---|---|
| `age_years` | people.age | emod_age/365 | inh | inh | 807 | inh | fixed in band |
| `female` | yes | yes | inh | inh | 810 | inh | 176 |
| `pregnant` | `Pregnancy.P` | `preg_days` | `Pregnancy.P` | inh | D's record, else all False | inh | all False |
| `post_debut` | yes | `emodnet.debut` | 166 | inh | age ≥ 15 | inh | 182 |
| `dying` | `ti_dead ≤ ti` | **HIV deaths only** | inh | inh | dead or removed | inh | 185 |
| `node` | default 1 | yes | inh | inh | default | default | default |
| `risk` | **risk group 0–2** | EMOD Risk | inh | inh | FSW/Clients → 2, else 1 | inh | same |
| `debuts` | yes | `emodrisk.new_debuts` | 170 | inh | `OptimaDR.debuts` | inh | 192 |
| `newly_symptomatic` | `new_symptoms()` | yes | inh | inh | 837 | EmodH's | 195 |
| `twelve_weeks_pregnant` | yes | previous step's | `EmodPeople` | inh | 840 | inh | empty |
| `six_weeks_old` | yes | yes | inh | 39 | 843 | inh | empty |
| `test` | writes `hiv.diagnosed` | writes H's record | inh | Mod's | 850 | 145 | 219 |
| `cd4` / `record_cd4` | yes / nadir only | yes / yes | inh | 55 / Mod's | 857 / 860 | 153 / EmodH | 224 / 232 |
| `who_stage` | `hiv.who_stage` | EmodH | inh | from CD4 | from CD4 | EmodH | from CD4 |
| `on_art` | `art.on_treatment` | yes | inh | inh | 869 | inh | 241 |
| `start_art` / `stop_art` | `ART.start_art(effective=)` / yes | ART tables by arm and sex / yes | inh | 64 / 68 | 872 / 875 | 159 / 166 | 244 / 250 |
| `start_pmtct` | yes | yes | inh | 71 | **raises** without D's pregnancy record | inh | **raises** |
| `circumcise` | yes | yes | inh | inh | 887 | inh | 259 |
| `start_prep` | yes | yes | inh | 76 | **no-op** | no-op | **raises** |
| `care_place` / `cd4_band` | default / default | default / default | default | 81 / 84 | 899 / 902 | None / default | 271 / 277 |
| `rate_scale` | default 1 | default 1 | default | H's survival | H × D survival | D's survival | 286 |
| `population` | `poplabel.stisim_label` | `poplabel.emod_label` | inh | inh | 905 | inh | 283 |
| `link_to_care` / `lose_from_care` | default no-op | default no-op | default | 90 / 93 | 912 / 917 | 183 / 186 | 298 / 302 |
| `switch_arm` | **missing** (default no-op) | default no-op | default | 96 | 922 | no-op | 305 |
| `cascade_stage` | yes | suppressive = `arm == 1` | inh | Mod's | 926 | 193 | 310 |

## Appendix B. Tier-2 knobs by model

| Knob | EMOD′ | Optima′ (F3) | Optima′ (F1, F2) | HIVsim |
|---|---|---|---|---|
| `beta` | T: × per-act probability | T: × `foi.trans` | × `transmfi/fr/mi/mr` | × `beta_m2f` (inside `sti.HIV`) |
| `art_uptake` | C: condensed table rows (probability p → 1 − (1 − p)^k; interval / k) | C: × `hivtest`, `aidstest` | × `hivtest`, `aidstest` | C: testing hazards (own), or the table's rows |

A knob acts in whichever slot owns it in the hybrid: with EMOD′'s T, `beta` goes to `EmodT` whatever the H.

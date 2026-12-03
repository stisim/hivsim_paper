# 27: The H step between EMOD′ and Optima′, both ways (and D15)

**Question** (`docs/core_question.md`; `docs/swap_design.md` §2.3a, step 3): how much of the EMOD–Optima difference in Bansi-Matharu 2025 Figure 3A (Malawi, 2020: total new infections, and the shares of sexual transmissions by the source's status: undiagnosed / diagnosed never treated / on ART / interrupted) does natural history and ART biology (H) carry, swapped on its own between our two ends, in each direction? With analysis 24's cascade step (C), what is each step's share of our ends' gap when it comes first and when it comes second (C then H, H then C), and how large is the interaction?

**Ends** (both rebuilt in Starsim v4 and measured the same way, `common/outputs.py`):
- **EMOD′**: `models/emod/v4/components.py` (Daniel's two fixes, the EMOD end; condensed cascade), with D15 (below). 1% scale, from 1960.5 (burn-in to 1985 resumed by the runner), monthly steps.
- **Optima′ as modules**: `models/optima/v4/components.py` (analysis 26: D with R, T, H, S, and C as Optima's table; Optima's order, D16). 100,000 agents in 1990, steps of 0.02 years. Our 2022 Optima project, not MIHPSA's.

## Before the H step: D15 (one random stream per EMOD′ module)

**Decided** (Robyn, 3 Dec): EmodS, EmodT and EmodH each draw from their own random stream (`hiv.stream(sim, inp, k)`: `default_rng([rand_seed + 5, k])`), so swapping H for Optima's doesn't move T's and S's draws. The one shared stream (EMOD′ before, and EmodHIV as one module) is kept behind `shared_stream` in the parameter set, off by default. The identity tests (`tests/test_components.py`: `split_*` against EmodHIV as one module, and EMOD′ against REF) run with it on and stay bit-identical.

**Check:** EMOD′ (one stream each) against EMOD′ with `shared_stream` (`variants/emod_shared_stream.py`), the same 48 cells (sets 0, 25, 50 × 16 seeds), condensed cascade, to 2025, through the runner (`run.py emod`'s `own`, and `run.py d15`). The draws differ from the first HIV draw (seeding, ~1983), so this is a comparison in distribution: per year 2000–2024, difference of means with Welch's SE, z, p, and the ratio of SDs with an F test (as analysis 26's `tables.py`), for population, PLHIV, diagnosed, on ART, new infections, sexual transmissions, HIV deaths and the four Figure 3A shares; and the paired-by-cell difference in 2020 and 2024 as well. Pass: about 5% of years at p < 0.05 per output, no run of one-signed z beyond what the year-to-year correlation explains, SDs alike.

## The H step

**Hybrids** (through the runner, `run.py emod` and `run.py optima`; slots D, RN, S, T, H, C for EMOD′ and D, S, T, H, C for Optima′; paired by cell):

| Direction | own | C | H | C+H |
|---|---|---|---|---|
| 1: into EMOD′ | EMOD′ | Optima's C (analysis 24's main arm, rerun with D15) | Optima's H (`OptimaH`) | both |
| 2: into Optima′ (modules) | Optima′ | EMOD's C (its condensed cascade, as agents) | EMOD's H (`EmodH`) | both |

**Cells:** as analysis 24: EMOD′'s parameter sets 0, 25 and 50 × 16 seeds = 48 cells (cell seed 100·i + s). In direction 2 the set is that of EMOD's H (its inputs) and EMOD's C (its table); Optima has one parameter set. Every hybrid of a direction runs every cell with the cell's seed.

**Outputs** per cell, 2020 (D13) and 2024 (check): new infections (all ages, scaled to people: EMOD′ × 100, Optima′ × its people per agent), sexual transmissions, mother-to-child (new infections − sexual), the four Figure 3A shares (of sexual transmissions, `common/transmission.py` coarse categories, D8), and PLHIV, ART coverage.

**Reported per direction:**
- paired Δ with 95% t interval over cells, for each step: C first (own → C), H first (own → H), C second (H → C+H), H second (C → C+H), and both (own → C+H);
- the share of our two ends' gap that each carries: the gap is Optima′ (modules) − EMOD′ (own arms, unpaired means); direction 1's Δ over the gap, direction 2's −Δ over it (1 = the step alone closes the gap);
- symmetry: the same step's share in the two directions;
- the order effect (interaction): Δ(C+H) − Δ(C) − Δ(H) = H second − H first = C second − C first, with its paired interval; and the two-slot Shapley values (each step's mean of first and second);
- D11 (provisional): everything over all cells, and over the cells where every hybrid of the direction took off (prevalence at all ages ≥ 0.5% at the end of 2020, as analysis 21), with take-off counts per hybrid.

## The interface between the two H's, and what bridges it

§2.3a's H interface (`infect`, `infectiousness`, `on_art`, `go_on_art`/`go_off_art`, HIV deaths, `new_uids`/`sexual`/`dead_uids`) carries both H's. What it doesn't cover, each as an optional piece whose default leaves each model as it was (the endpoints are unchanged, `tests/test_components.py`, `common/swaps/tests`):

1. **The host depends on whose D it is.** The cascade, the outputs and Optima's D, T and S read H through a `CascadeHost`. The host of a hybrid now combines the people (D's model) with the HIV (H's model): a model's factories give `host_for(ctx)`, which the runner (for `Outputs`) and both models' C, D, T and S factories use if it exists (else `HOST`, as before).
   - Optima's H on EMOD′'s people: `models/optima/v4/on_emod.py`, `OptimaHOnEmodHost` (EmodHost's people, events, nodes, risk and Optima populations by poplabel; ModulesHost's HIV side: places in care and CD4 bands kept by OptimaH).
   - EMOD's H on Optima's people: `models/emod/v4/on_optima.py`, `EmodHOnOptimaHost` (ModulesHost's people, events and order; EmodHost's HIV side: diagnosis in EmodH, ART by EMOD's mortality tables by arm and sex), and `EmodHOnOptima` (EmodH with ages from `people.age`, since Optima's D has no `emod_age`; `EmodH.age_years()` is the one place EmodH reads ages).
2. **Units of infectiousness (provisional, for Robyn).** §2.3a has `infectiousness()` per act, so the base per-act probability travels with H. The two bases differ a lot: EMOD's Base_Infectivity is 0.00104 per act (× 26 acute, × 10 AIDS, × 4.6 for a woman under 25), Optima's `transmfi` 0.0004 × cd4trans × transnorm (0.43 chronic, 2.4 acute, 1.5–3.1 AIDS), and each model's transmission is calibrated to its own (EMOD's Base_Infectivity; Optima's `force` by population, T). With the base in H, Optima's H on EMOD′ has 6× (chronic) to 28× (acute) less infectiousness than EMOD's and the epidemic doesn't take off (smoke run, cell p0_s1: 33 PLHIV agents in 2000 against 8,436). **Proposed and used:** the level is T's, H gives the shape. When a T's H is another model's, T takes H's `infectiousness()` relative to H's own untreated chronic level (`chronic_infectiousness()`: EMOD's Base_Infectivity; Optima's transmfi × cd4trans gt500 × transnorm) and puts it at its own model's chronic level (`EmodT.RELATIVE`, `OptimaT.RELATIVE`, default True; False gives §2.3a's per-act form). With its own H, T is unchanged (bit-identical). So the H step swaps how infectiousness changes with stage and ART (EMOD: acute 26, AIDS 10, ART multiplier ramping over 183 days; Optima: acute 5.6, gt50 3.5, lt50 7.2 relative to chronic; ART 0 suppressed, 0.5 unsuppressed), not the calibrated level.
3. **What Optima's T needs from H via the host** (`care_place`, `cd4_band`): EmodH keeps no place in care, so `EmodHOnOptimaHost.care_place()` is None and Optima's T and D read the diagnosed, on-ART and arm from `cascade_stage()` (care and lost count as diagnosed: the same effdx, so the force is unchanged; only the source groups merge). CD4 bands come from EmodH's CD4 count (no acute band, as on EmodHost).
4. **What EMOD's C reads from H through EmodHost:** WHO stage (OptimaH has none: from its CD4 band, stage 4 below 200, as ModulesHost), first symptoms (on reaching CD4 < 200, as ModulesHost), CD4 (a value inside the band, fixed per person), ART arms (OptimaH's svl/usvl for EMOD's suppressive/nonsuppressive), stopping ART (into lost). PMTCT and PrEP set the people's arrays EMOD's T reads.
5. **Seeding into another H:** EMOD's S seeds with `infect(fast_forward=True)`; OptimaH has no course to fast-forward, so seeds start in acute (analysis 26's choice). Optima's S seeds by CD4 band: `EmodH.seed(uids, band)` (new, used only by another model's S) starts an EMOD infection at a time since infection drawn uniformly among those whose CD4 is in the band (after acute; acute band: within acute). Optima's S's 1990 linkage and loss go into the table cascade's record on EmodHOnOptimaHost; its 1990 ART starts are EmodH's `go_on_art`.
6. **Optima's product structure** (death first, then other moves among survivors): with EMOD's H, `hiv_survival()` is absent, so D's background death and the table cascade's rates aren't scaled by HIV survival (`rate_scale()` is D's survival only). With Optima's H on EMOD's D, `rate_scale()` is OptimaH's survival (EMOD's D has no `bg_survival`: 1).
7. **Arm switching:** Optima's table switches arms (treatment failure, regaining suppression). On OptimaH it moves svl ↔ usvl; on EmodH it does nothing, as on EmodHost (analysis 23's provisional decision 5, accepted in D14), so with EMOD's H the arm is the one drawn at the start.
8. **EMOD's C on Optima's steps:** the condensed cascade took the host's events (debut, symptoms, ANC, infant) and the flows (VMMC, PrEP) once a month, which on Optima's 0.02-year steps would miss most events and spread the flows over too few steps. `condensed_cascade(every_step=True)` takes them at every step; EMOD's C sets it when D's model has a `DT` other than 1/12 (default False: unchanged). Flows are summed over EMOD's nodes on Optima's D. Optima's people have no pregnancies, so EMOD's ANC testing and PMTCT don't happen there; Optima's PMTCT stays inside its births (D). PrEP from EMOD's C does nothing there (`ModulesHost.start_prep`, which raised, is now a no-op: Optima's T has PrEP only as a coverage in its force, and keeps it); circumcision from EMOD's VMMC does act (Optima's T reads `people.circumcised`).
9. **Name clash:** both folders have `extract_cascade.py`; EMOD's C now loads its own by path (`components.own_module`).

**Checks:**
1. Endpoint identity: the repo suite (`tests/`, `common/swaps/tests`, `models/emod/v4/test_adapters.py`), including EMOD′'s and Optima′'s runner endpoints and the new `test_h_swap_hybrids` (the four foreign-H hybrids build and run through the pool with HIV spreading and finite outputs).
2. Direction 1's C arm against analysis 24's main arm (stored, shared stream): within noise.
3. Direction 2's own arm against analysis 26's modules (stored): within noise (same code but the stop year).

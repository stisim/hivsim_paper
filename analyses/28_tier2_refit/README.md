# 28: Tier 2, the compensated refit in the runner, shown on the cascade step (analysis 24's hybrids)

**Question** (`docs/swap_design.md` §3, decided 9 Nov): each hybrid is run compensated, with two knobs refitted to the P3 stopping-rule targets, and the compensated results are the headline. How far do the knobs move for each hybrid and endpoint, how well does a two-knob refit restore the fit, and what does calibration absorb: how do the cascade step's paired Δs in new infections and the Figure 3A shares (2020; 2024 as a check) change between uncalibrated and compensated?

## Knobs (`common/knobs.py`)

Two scalars, `ctx.knobs = dict(beta=1.0, art_uptake=1.0)`, that the runner gives every slot factory (`build(..., knobs=)`). Each model applies them in the slot that owns them in the hybrid; at 1 they change nothing (the endpoint identity tests still pass bit-identically, and the hybrid ID is unchanged, so uncompensated runs stay stored).

| Knob | EMOD′ | Optima′ (modules; ODE and declared agents) | HIVsim |
|---|---|---|---|
| `beta`, transmission scale | T: `EmodT(beta=)` multiplies the per-act probability of sexual transmission (not mother-to-child) | T: `OptimaT(beta=)` multiplies Optima's per-act probabilities (`Transmission.trans`). ODE and declared agents: `optima_prime.with_knobs()` multiplies `transmfi`, `transmfr`, `transmmi`, `transmmr` | V (T is inside `sti.HIV`): `beta_m2f` × beta (female-to-male is relative to it) |
| `art_uptake` | C, condensed cascade only (the default; the interpreted and compiled campaigns raise): the table's rates into ART, `common.cascade.params.UPTAKE`: HCT at debut and from uptake, the test interval and the uptake interval, immediate ART, ANC testing (decided 3 Dec), presentation with symptoms (both), linkage to ART once staged | C: Optima's table, testing rates only (`hivtest`, `aidstest`), since its number on ART is a target. ODE and declared agents with Optima's own cascade: `hivtest` and `aidstest` in its inputs (which Optima also uses for the return of the lost with AIDS) | C: own cascade (stock target, ART to the numbers on ART), the hazard of general and low-CD4 testing; condensed or table cascade, as the table's |

A probability p is scaled by its hazard (1 − (1 − p)^k), an interval divided by k, a rate multiplied by k. Infant testing, losses, pre-ART and the number on ART are left as they are. The same table scaled the same way runs on any host, so EMOD's cascade carries its knob into Optima′ and Optima's into EMOD′.

## Refit (`common/swaps/refit.py`)

- **Targets and score (provisional):** the stopping rule's four parts, each scored with `targetfit.score()` (mean squared distance in sds), then averaged over parts so each weighs the same: UNAIDS ART coverage 2010–2021 (sd from the rule's ±10 points as a 95% interval), MPHIA 2020-21 ART coverage and suppression by sex (the same ±10 points: decided 3 Dec, since the survey intervals, about 1 point as an sd, let these four rows decide the fit, which the hybrids met by shrinking the epidemic), UNAIDS PLHIV from 2005 (sd from the rule's factor 1.5), survey prevalence by age and sex (their intervals).
- **Design:** per hybrid and parameter-set pair (pairs sharing the sets of the models in the hybrid share a fit), a 3 × 3 design on the log knobs, 0.5–2 around 1, with the first 3 seeds of the pair (common random numbers across design points), run to 2022 (the last target is 2021.5). Each target's value is fitted by a quadratic in the log knobs over the 27 runs (an emulator of the outputs, so seed noise averages out and the score is computed exactly on the emulated values), and the knobs minimise score + 0.1 × Σ(log k / log 2)² on a fine grid in the box. The weak prior keeps a direction the targets don't see at 1. Stage 2: the same around the optimum, half as wide in log (0.71–1.41×); further stages only if the optimum is on its box's edge (at most 3; knobs within 1/4–4).
- **Cost:** 2 stages × 9 points × 3 seeds = 54 short runs per fit; here 10 fits (EMOD′ endpoint and Optima's C on EMOD′: 3 pairs each; Optima′'s endpoint: 1, one parameter set; EMOD's C on Optima′: 3, one per EMOD table), so about 540 runs at 40–130 s each.
- **Bookkeeping:** design runs are ordinary runner runs (their knobs in the manifest and `hybrid.json`); each fit is stored in `raw_results/swaps/refit/<hybrid id>.json`; `refit.compensated(config, fits)` gives the config with `knobs` (by hybrid and pair) and `fits`, and the compensated runs store their knobs and fit in `hybrid.json`.

## Runs

Starsim `/tmp/ss-nov16`, STIsim `/tmp/sti-pr`, env `hp_rc3`. `run.py`:
1. `python run.py fit` — the refit of the four hybrids below, pairs (EMOD′ sets 0, 25, 50) × Optima′'s one set.
2. `python run.py runs` — each hybrid uncalibrated and compensated, 3 pairs × 16 seeds, to 2025.
3. `python run.py tables` — `outputs/`: fitted knobs, fit quality, paired Δs.

Hybrids (analysis 24's, through the runner; EMOD′ is EMOD′-fixed, now the default; Optima′ is its agent modules, analysis 26, 100,000 agents):

| Name | D | RN | V (S, T, H) | C |
|---|---|---|---|---|
| EMOD′ | EMOD′ | EMOD′ | EMOD′ | EMOD′ (condensed) |
| EMOD′ + Optima's C | EMOD′ | EMOD′ | EMOD′ | Optima's table (PMTCT per person) |
| Optima′ | Optima′ | — | Optima′ (S, T, H) | Optima's table |
| Optima′ + EMOD's C | Optima′ | — | Optima′ (S, T, H) | EMOD′'s condensed table, per agent on Optima′'s modules |

The last is new: analysis 24's direction 2 ran EMOD's table in Optima′ as an ODE and as declared agents (as Optima′'s compartmental rates), not as EMOD's agent cascade on Optima′'s people. On Optima′'s modules (`ModulesHost`), Optima's D keeps a pregnancy record at Optima's birth rates when C isn't Optima's (`OptimaDR(pregnancy=True)`, decided 3 Dec, option A-i of `docs/archive/pregnancy_options_2026-12-03.md`), so EMOD's ANC testing, eligibility in pregnancy, PMTCT and infant testing act; D's births then take PMTCT from EMOD's C instead of Optima's numpmtct, and no longer diagnose infected newborns (Optima's own C pieces), and EMOD's PrEP numbers act on nothing (`ModulesHost.start_prep` is a no-op: Optima's T reads PrEP as a coverage); its VMMC numbers are applied.

**Reported:** fitted knobs per hybrid and pair; the score and its parts at the fitted knobs and at 1 (from the 16-seed runs, seed means), and the stopping rule's checks; per direction, paired Δs (95% CI over cells) of new infections and the Figure 3A shares in 2020 and 2024, uncalibrated and compensated, and their difference (what calibration absorbs); each endpoint's refit against itself (the calibration-choices component).

**Provisional choices (Robyn's):** the score's parts and their equal weight; the tolerances as sds; the prior's weight; which cascade rows `art_uptake` scales (testing, ANC testing included, and linkage to ART); beta on sexual transmission only; the fit's horizon and seeds; EMOD's PrEP a no-op on Optima′.

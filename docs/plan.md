# Sprint plan

*Weekly sprints, Tuesday to Monday. Read with `core_question.md`, `components.md` (the parts and decisions) and `swap_design.md` (paths, attribution, calibration; decisions D1–D16).*

*Updated 17 Dec 2026, at the end of sprint 9. Work resumes 4 Jan 2027. Scope and timing are open and get refined as the work goes; the earlier plans are kept below as they were.*

## From January 2027

**Decided 17 Dec, after the interim feedback:**
- January's priority is what the swap explorer shows (below). The other work is ordered by what the explorer needs.
- Structure against parameters: one worked example (a part's structure with the other model's parameter values), not a general split.
- Core outputs for the explorer: new infections, HIV deaths, PLHIV, % on ART, % suppressed, the Figure 3A source shares, and one intervention effect.
- ART's effect sizes sit in the intervention, as in EMOD and HIVsim (decision 1, `components.md`); Optima′'s move out of its disease.
- CRN-safe draws for EMOD′ and Optima′ merged (analysis 41), with the repo re-pinned to Starsim 4.0.3, where newborns' slots come from their parent's by default.
- Optima's full reference exports (7 MB each) are out of git: Optima′ runs from a 0.7 MB slim file, and the checks against Optima make the full ones from the project file (`models/optima/reference/export_ref.py`).

### The explorer in January

1. **Time series.** One chart per output, yearly from 1990, one colour per model, with a band across cells. Hybrids can be added as further lines, and the targets and published points are drawn where they exist. No new runs needed: every stored hybrid run already has yearly outputs (`raw_results/swaps_*/<hybrid>/<cell>.csv.gz`, 1990 or earlier to 2022–2025). `build_data.py` reduces them to a committed yearly table (mean and 2.5–97.5% across cells for each hybrid), which replaces `data/trajectories.csv`.
2. **What drives the difference.** Pick models A and B and an output (and a year). The answer: the percentage of the A–B difference due to each part (S, T, N, D, RN, H, C, …), as signed bars that add up to 100%, with paired 95% intervals. These are Shapley values over the complete lattice, which the Lattice tab already computes in absolute terms. Additions:
   - Percentages of the difference, and how they change over the years (from the yearly table).
   - A toggle between the average over all orders (Shapley) and one chosen order as a waterfall (e.g. EMOD′ → Optima′ with the network first).
   - Uncalibrated and compensated side by side. Parts pulling in opposite directions show up as bars above 100% and below 0, which is the test of the compensation hypothesis: offsetting parts in the outputs the models were fitted to, drift elsewhere.
   - When the A–B difference is not clearly away from zero, absolute values instead of percentages, with a note.
3. **An intervention effect.** The treatment-interruption scenario (2026–2035) run on each end model and every hybrid of a lattice, so the effect itself can be decomposed the same way.
4. **A reference network**, a simple one (random mixing by risk group, or published network structures), as one more choice for the network part.

**What the explorer needs from the runs.** A clean answer for EMOD′ ↔ Optima′ needs a complete lattice with fine parts. The current ones are coarse (analysis 33: D+RN+S+T, H, C) or one-sided (analysis 37: subsets of {C+H, S, T} into EMOD′, {C+H, N, S, T} into Optima′). Still missing are the population part both ways, the network into EMOD′, and C and H as separate parts in the same lattice. That is the "core path" item above, and it comes first. HIVsim ↔ EMOD′ already has a complete lattice (analysis 38: D, RN, V, C), so the percentage view can be built and checked on it first.

### Sprints

| Sprint | Dates | Work | Delivers |
|---|---|---|---|
| **10** | 4–11 Jan | The yearly table from the stored runs and the time-series view. The percentage view on the complete lattices there are (analysis 38, HIVsim ↔ EMOD′; analysis 33, EMOD′ ↔ Optima′ coarse), uncalibrated and compensated, with the compensation check across outputs | Explorer: time series and percentages on the existing lattices |
| **11** | 12–18 Jan | The complete EMOD′ ↔ Optima′ lattice: population both ways, the network into EMOD′, C and H as separate parts; Optima′'s ART effect sizes into its interventions (decision 1); runs on Starsim 4.0.3 with per-person draws, uncalibrated and compensated; endpoint identity | The percentage answer for EMOD′ ↔ Optima′ on every core output |
| **12** | 19–25 Jan | The treatment-interruption scenario (2026–2035) on every hybrid of that lattice, and its decomposition; the reference network as a choice for N; the worked path EMOD′ → Optima′ (network first) as a waterfall | Explorer: an intervention effect, decomposed |

**After that** (order to be set at the end of sprint 12): one structure-against-parameters example; the model teams' review of the rebuilds (condoms first) and, for each model, the effect of the points to clarify beside the model as written; EMOD′ on the 2023 campaign; HIVsim as a third model (its interventions as a table, its refit, HIVsim ↔ Optima′); Synthesis′ and the TLO port in the swaps (the deaths decomposition with the TLO port's natural history is on the unmerged branch `deaths-swap`, on the history before the 14 Dec rewrite, so it has to be replayed); the write-up.

**Further out:** other models (Goals and Spectrum), other countries after Malawi, and priors, sensitivity analysis and value of information over each model's parameters.

## Sprint 9 review (16–18 Dec)

The interim was presented on 15 Dec (`interim/README.md`, the docs site and the swap explorer). In sprint 9 the feedback was gathered and answered, and the decisions above were taken. CRN-safe draws were merged and the repo re-pinned to Starsim 4.0.3 (all 88 tests pass). The repo was cleaned for a public audience: superseded and internal docs removed, wording made neutral, the large Optima files moved out of git. Readout: `readouts/2026-12-18_sprint9.md`.

## Sprints 4–6 review (10–30 Nov)

Planned: the P4 checkpoint, the V/RN/D design and the references (sprint 4); the V step both ways and the compensated refit (5); RN and D, and the full core path (6). What happened:

- **Sprint 4, mostly done** (all by 16 Nov):
  - Decisions D11–D14 made: seeding is its own step; D12 is Optima's force of infection on agents, with N and T swapped together; 2020 is the headline year; analysis 23 accepted.
  - The H step is designed (`swap_design.md` §2.3a), and EMOD′'s HIV is split into seeding, transmission and natural history (S, T, H), bit-identical.
  - Re-pinned to Starsim #1614 and STIsim #613; Starsim #1614 and #1615 merged.
  - Not recorded: the slot boundaries approved by all three, Optima′'s sign-off, and the HIVsim exp 05 decision.
- **Sprints 5–6: no work from 17 Nov to 2 Dec.**
- **3 Dec:**
  - **The EMOD reference is settled.** The fixed files (PR #4) are the version that reproduces the manuscript. EMOD′'s default is now the fixes.
  - The total is still ~35% high (41k against 30.6k in 2024). Open: which campaign and population scaling the manuscript used (analysis 30: the 2022 recalib campaign).
  - **Analysis 26 closed:** Optima′ as agent modules matches its declared form in distribution, so the H swap can be run. D15 (one random stream per EMOD′ module) and D16 (Optima's order for its cascade) were decided.
  - **Started:** the H step both ways (analysis 27) and the tier-2 refit in the runner (analysis 28).

## Replan to 15 Dec (proposed 3 Dec)

The core path is X, C, H, S, NT, DR (§2.3a). By 15 Dec: C and H, both ways, in both orders, uncalibrated and compensated. The rest of the path moves to January.

| Dates | Robyn | Daniel | Cliff | Deliverable |
|---|---|---|---|---|
| **3–9 Dec** | H step both ways and C+H (analysis 27); tier-2 refit in the runner, shown on analysis 24's hybrids (28); sign off Optima′ (ODE, agents, modules: analyses 20, 23, 26) | Answer the campaign and scaling questions (the ~35% total) | Review STIsim #612/#613 | C and H steps, uncalibrated and compensated |
| **10–15 Dec** | Interim figures: Figure 3A for our two ends, the C and H waterfalls both ways, what the refit absorbs, the reference gaps (total ~35% high; our Optima ≠ MIHPSA's); results outline; January plan | Review the EMOD side of analyses 24 and 27 | Interim code review | **Interim deliverable (15 Dec)** |

## Moved to January

- S, NT and DR steps; the full core path with endpoint identity; the Shapley lattice (16 hybrids).
- HIVsim ↔ Optima′ and EMOD′ → HIVsim; the HIVsim recalibration (exp 05 under the relaxed stopping rule, with mortality on ART).
- The treatment-interruption scenarios and the intervention ranking (2026–2035).
- MIHPSA's Optima project if it becomes available; otherwise decompose against our 2022 project, as stated in the risks.
- Manuscript, co-author round and submission (by 31 March 2027).

## Sprint 3 review (3–9 Nov)

Planned: HIVsim calibrated to the stopping rule; P4 drafted; a CRN test; EMOD rerun with reference outputs (Daniel); STIsim #607 merged and a pin agreed (Cliff). What happened:

- **The question sharpened (Robyn, 9 Nov):** the core question is now Figure 3A of Bansi-Matharu et al. 2025: why EMOD and Optima HIV disagree, in Malawi, on who new infections come from (undiagnosed, diagnosed never treated, on ART, interrupted) and on how many there are. HIVsim becomes the common architecture rather than one of the two ends, and **EMOD′ ↔ Optima′ becomes the core path** (`core_question.md`).
- **Engineering is well ahead of plan.** Items planned for sprints 5–8 and January are done (analyses 10–24 on `starsim-rc3`):
  - EMOD′ reproduces EMOD within run-to-run noise, piece by piece and whole (analyses 02–06, 09). The condensed cascade is the common cascade interface.
  - Swap runner, slot factories, endpoint tests and the outputs analyzer (`common/swaps/`, `common/outputs.py`; analyses 11, 15). This was the sprint 6 deliverable.
  - **First path HIVsim → EMOD′ run end to end with exact endpoints** (analysis 16, 1,000 runs). This was the sprint 7 checkpoint, though uncalibrated rather than compensated.
  - Optima′ as agents agrees with its ODE (≤0.35% at 400k agents; analysis 20; sprint 5). Population label, `OptimaHost`, Optima's cascade as a table (analyses 22–23; January items).
  - **First step of the core path: the cascade swapped both ways between EMOD′ and Optima′** (analysis 24). The cascade carries most of the share split, not the gap in totals. Optima's PMTCT, skipped on agent hosts as a shortcut, is now on by default (Robyn, 10 Nov).
- **The references moved.** Daniel's two fixes (PR #4: the dropout loop and background mortality) make the EMOD binary reproduce the published Figure 3A shares within 5 points (analysis 18; EMOD′-fixed agrees, analysis 17), but its total is ~35–40% high. Our Optima (2022 project) is not the calibration MIHPSA published (analysis 19).
- **HIVsim calibration: not done.** Exp 04 (testing for advanced HIV, EMOD's mortality on ART): 2 of 600 runs meet the stopping rule, PLHIV before 2010 too low. A provisional reference set is in `models/hivsim/reference/` (endpoint identity doesn't depend on fit). Along the way two STIsim bugs were found and fixed: declared STIsim ignored condoms (prevalence 19% → 8%) and HIVsim's mortality on ART was 5–10× too low (analysis 13).
- **CRN decided:** pairing helps stocks a lot, flows a little, cascade shares not at all (analysis 14); a Starsim engine leak fixed (starsim#1574). Use pairing and more seeds.
- **Starsim / STIsim:** pin is Starsim v4 with #1614 (`rs-nov16`, 6c92fa7b; #1573 and #1574 merged) and STIsim #613 (`rs-v4-art-mortality`, 085c3f6, on #612); #607 and #609 closed. Five more Starsim frictions fixed on a local branch (not pushed).
- **Not done:** P4 sign-off by all three (the slot boundaries in `swap_design.md`, figure in this sprint's readout); Optima′ sign-off; Daniel's P0 (we reran the binary ourselves, analyses 01, 09, 18); the compensated (tier 2) refit in the runner.

## Sprint 2 review (27 Oct–2 Nov)

Planned: both originals rerun with reference outputs, and draft prompts P1–P4. What happened:

- **Optima (Robyn), ahead of plan.**
  - P0 done: Malawi project rerun on Optima HIV 2.12.2, reference outputs in `models/optima/reference/`, component inventory in `optima_inventory.md`.
  - P2's first pass also done: Optima′ (`models/optima/`) is within 2% of Optima overall each year 2000–2020, except new infections in 2017 (2.2%) and 2020 (2.4%). By population, about half the 39 groups are 2–4% off somewhere, the worst 6–7% (85+ and 0–4 on ART). Not yet signed off.
  - Optima's ~6 components (demography, population forcing, natural history, transmission, cascade, treatment rules) agreed as a starting point for P4.
- **HIVsim (Robyn), ahead of plan.**
  - Re-ported onto Starsim 4.0.0rc1 (pinned; `envs/starsim.yml`), with ART split from HIV and an optional care module (STIsim PR #607, open). Its Optima-style options (care, loss and return, ART priority, failure and regain) default to HIVsim's behaviour, so the cascade swap is a change of settings.
  - P3, first half done: target set agreed (`targets.md`, `common/targets.csv`). Second half started: experiments 01–03 (`experiments/` in hivsim_malawi). ART coverage and viral suppression can be matched, but only with late testing, and AIDS deaths on ART are too low.
- **EMOD (Daniel):** the Malawi calibrated model is in `models/emod/reference/source/` (PR #1, merged 3 Nov): config, campaign, demographics and overlays, 250 resampled parameter sets, calibration targets and form, and the dtk-tools scripts that ran it on NYU's cluster. No outputs yet, so no rerun or reference outputs. Rerunning needs the EMOD binary it names (`EradicationMalaria-Ongoing_2023_01_05`), dtk-tools and a cluster.
- **Starsim (Cliff):** 4.0.0rc1 released (the pin). STIsim pinned to Starsim v3 on main (#608). Upstream fixes from the Optima′ build merged (Starsim #1492, #1498).
- **Not done:** P4 (component map and interfaces), the CRN test, and the prompt drafts (P1–P4 are still one-liners).

## Plan from sprint 4

Sprints 1–3 are in the reviews above. EMOD′ is no longer the critical path; the critical path is now **the references** (which EMOD and which Optima we decompose) and **the design of the V, RN and D steps between EMOD′ and Optima′** (Optima's transmission has no network).

| Sprint | Dates | Robyn | Daniel | Cliff | Deliverable |
|---|---|---|---|---|---|
| ✅ **1–3** | 20 Oct–9 Nov | See the reviews above | | | ✅ Core question; EMOD′ verified; Optima′ ODE and agents; runner; HIVsim → EMOD′ path; cascade swap EMOD′ ↔ Optima′ |
| **4** | 10–16 Nov | **P4 checkpoint:** slot boundaries and interfaces (D7, the decomposition figure). Decide the V/RN/D design for EMOD′ ↔ Optima′, D11 (seeding) and analysis 23's provisional decisions. Sign off Optima′. HIVsim exp 05: early PLHIV, or relax the stopping rule | Which EMOD files were calibrated; whether EMOD′-fixed needs a refit for the total (~40% high). Review analyses 17–18 and 24 (EMOD side) | Review and merge Starsim #1573 and #1574; STIsim #612/#613; take the friction batch | **Checkpoint:** boundaries approved by all three; references for both ends agreed (or a dated plan to get them) |
| **5** | 17–23 Nov | EMOD′ ↔ Optima′: the V step (natural history and transmission), both ways, on the agreed design. Compensated refit (tier 2: transmission scale, ART uptake) in the runner | Sign off EMOD′-fixed as the EMOD end (or refit it) | Unblock v4 issues; re-pin once #1573 lands, rerun the endpoint tests | V step both ways; runner refits each hybrid |
| **6** | 24–30 Nov | EMOD′ ↔ Optima′: RN and D steps; full path with endpoint identity; Optima′ on MIHPSA's project if it becomes available | Review the EMOD side of the path | Support the runner | **Checkpoint:** core path complete, uncalibrated and compensated |
| **7** | 1–7 Dec | Shapley lattice on the core path; HIVsim ↔ Optima′ and EMOD′ → HIVsim if cheap; treatment-interruption scenario set up (re-engagement rate in HIVsim) | Sign off the EMOD side | Interim review of the code | Decomposition of Figure 3A (shares and total) with intervals |
| **8** | 8–15 Dec | Results outline and interim figures; January plan | Interim review | Interim review | **Interim deliverable (15 Dec):** verified ends, the core path decomposed, interim figures, January plan |

## Still to schedule

These are left for January:
- the treatment-interruption scenarios and the intervention ranking (2026–2035);
- finer slots (V split into T, H, S) after the refactor, and the final orderings;
- the full manuscript, co-author round and submission (by 31 March 2027).

## Risks

| Risk | Fallback |
|---|---|
| **MIHPSA's Optima Malawi project isn't available** | decompose against our 2022 project (Optima′ = our Optima), stated as such; the published panel is a check, not the end |
| **The calibrated EMOD files are unknown, and EMOD′-fixed's total is ~40% high** | use the fixed files uncalibrated with the compensated refit (tier 2) as the headline; report the total gap with that caveat |
| Optima has no network, so V/RN/D steps on EMOD′ ↔ Optima′ need a design choice (mean-field force of infection on agents, or an agent network fitted to Optima's mixing) | do the cascade and natural history steps first; put transmission and network together in one step |
| Tests and runs slow the loop (the test suite takes ~35 min serially) | short horizons in tests (to 1995, `swap_design.md` §3), parallel runs; full horizon once per milestone |
| ~~Common random numbers don't reduce variance across swaps~~ Checked (analysis 14): they help stocks, not cascade shares | more seeds (cheap); engine leak fixed (starsim#1574) |
| ~~The EMOD′ rebuild can't reach tolerance~~ Done: EMOD′ reproduces EMOD within noise (analyses 02–06, 09) | |
| v4 API changes mid-rebuild | pinned to released Starsim and STIsim (env `hp_v4`, `envs/starsim.yml`: Starsim 4.0.3 since 17 Dec, 4.0.1 from 13 Dec; analysis 33); re-pin deliberately and rerun the endpoint test |
| HIVsim calibration runs on (a calibration can always be improved) | the stopping rule in `experiments/03_testing_art/SUMMARY.md` in hivsim_malawi; whatever meets it by 9 Nov goes forward |
| HIVsim's low mortality on ART is a model gap, not a parameter | fix it in STIsim before the swaps, since deaths on ART are a main output of the analysis |
| ~~MIHPSA Optima turns out to be legacy Optima HIV, not Atomica~~ Confirmed 28 Oct: legacy Optima HIV ([optimamodel/optima](https://github.com/optimamodel/optima)) | hand rebuild (declared, for its ODE form); Malawi files from Rowan |

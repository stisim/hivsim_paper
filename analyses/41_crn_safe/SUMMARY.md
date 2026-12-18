# 41: EMOD′ and Optima′ with draws by person — summary

*Branch `crn-safe`; not merged into main before the 15 Dec review. Merging changes every stored EMOD′ and Optima′ run and every hybrid ID.*

**Result.** EMOD′ and Optima′, and the condensed and table cascades, draw per person: Starsim distributions keyed to each agent's slot (`common/crn.py`), not their position in an array. Both models are within noise of their previous selves. With Starsim's newborn-slot fix on (`ss.options.crn_newborns`, Starsim PR #1680), the variance reduction in the C+H swaps rises from about 1.1–1.6 to about 1.5–2.4 for counts. Shares stay near 1.

## What was converted
The inventory, with file:line, is in README.md.
- Positional call sites converted: 51 in EMOD′ (including HIVsim's seeding rule on EMOD′'s V), 23 in Optima′ (4 of them `fixed_fraction` by UID), 7 in the cascades, and 9 that came in with analysis 38 (`EmodRiskOnSti`'s STI flag, `bridges.HIVOn`'s seeding, 7 in `care_on_host.HostCare`). All 90 are converted.
- Left as they were: 2 already used Starsim distributions (compile_campaign), and 1 is a fixed-seed table (rates.py).
- `uniforms()` is a float64 `ss.random` declared on the module and called with UIDs. `AgentDraws` gives each agent its own stream for the step, for call sites whose number of calls per step varies. Expected values are unchanged.
- **EMOD′'s pair formation:** each man's queue entry has its own three uniforms, and each woman's entry has a key; a man takes the next unmatched woman of his class whose key comes after his uniform. Against the old matching on the same synthetic queues (100,000 trials each), matches per queue are 89.675 in both and matches per class agree to three decimals. The only difference is second-order: women already partnered with a man in the queue are matched about 0.1% more often.
- **Optima′'s births are given mothers.** Each woman has Poisson(r·dt) births at her population's rate, with Optima's split of children across populations and its mother-to-child transmission for her place in care. Summed over women this is exactly Optima's births (`test_births_per_mother`). Arrivals are Poisson copies of each resident, created with the births with the resident they copy as parent (cleared afterwards).

## Validity
Analysis 33's method (flag if |z| > 2 and the difference is over 1%); branch on Starsim 4.0.1 against main.
- Optima′, 48 cells: 0 of 36 flagged.
- EMOD′, own arm, 288 cells: every count within ±0.7% (|z| < 1.3). The ~3% shift seen at 48 cells was noise.
- Two EMOD′ shares are flagged, both in 2010, both transmission shares by the source's stage: undiagnosed sources 51.1% → 50.5% (z −3.45) and its complement, diagnosed-naive (z +2.5). A one-year blip: z +1.7 in 2009 and +1.0 in 2011; over 1995–2024 the z-scores have mean 0.22, sd 1.09. The diagnosed share of PLHIV in 2010 is unchanged (z 0.99).
- The diagnosed share of PLHIV may be about 0.07 points lower from 2013 on (z −1 to −2.3 in autocorrelated years, under 0.1% relative). Not material.
- The fit to EMOD's reference is unchanged.

## Variance reduction
(var own + var CH)/var(CH − own), 48 cells, 95% bootstrap; before → after (with `crn_newborns`), 2010 / 2020 / 2024:

| Into | Output | Before | After |
|---|---|---|---|
| EMOD′ | new infections | 1.31 / 1.39 / 1.60 | 1.54 / 2.41 / 2.29 |
| EMOD′ | PLHIV | 1.36 / 1.37 / 1.42 | 1.55 / 1.50 / 1.57 |
| EMOD′ | on ART (count) | 1.15 / 1.40 / 1.42 | 1.27 / 1.52 / 1.57 |
| EMOD′ | HIV deaths | 1.25 / 1.20 / 1.07 | 2.04 / 1.32 / 1.21 |
| Optima′ | new infections | 1.14 / 0.88 / 1.08 | 2.22 / 1.49 / 1.35 |
| Optima′ | PLHIV | 1.16 / 1.27 / 1.30 | 1.56 / 2.02 / 1.98 |
| Optima′ | on ART (count) | 1.02 / 1.16 / 1.19 | 1.01 / 2.09 / 2.34 |
| Optima′ | HIV deaths | 1.03 / 0.88 / 1.23 | 1.18 / 0.94 / 1.17 |

- The four transmission shares stay between 0.8 and 1.3 before and after.
- Without the newborn fix (`after_nofix`) the gain mostly disappears, because births and arrivals still take slots by UID.
- The gain stays modest because C+H moves the epidemic a long way (EMOD′'s PLHIV falls by about 40%), so the two arms diverge whatever the draws.
- Intervals and paired-variance ratios: `outputs/vrf.csv`, `outputs/vrf_wide.csv`.

## Still positional, or still leaking
- Optima's T/Tracker picks the source agent within a group by position (logs only).
- OptimaActs picks the partner by position in the partner population (level 2 only).
- EMOD matching: competition between men for the same woman, men's queue order, and the class counts that weight Risk level.
- Choose-n flows with a fixed n.
- Rules driven by aggregate counts: Optima's force of infection, population forcing, and the table cascade's targets.
- An `AgentDraws` agent's draws depend on its own earlier draws in the step.
- Newborn and arrival slots are CRN-safe only with `crn_newborns`.
- Synthesis′ (and `tests/synth_mock.py`) is not converted.

## Starsim points to raise (not filed)
1. `ss.random(dtype=np.float64)` still hashes float32 under CRN; `hash_dtype` is set on the instance, as Starsim's networks.py does.
2. float32 CRN draws are too coarse for probabilities near 1e-6 a step, such as EMOD's background mortality.
3. No API for a per-agent stream across a variable number of calls per step (what `AgentDraws` provides).
4. No slots API for agents created as copies of others; `parent=` is used and then cleared.

## Tests
- `tests/test_components.py`: the split_* cases removed (they compared three modules on a shared NumPy stream against the one-module hiv.py; with per-person draws there is no shared stream). EMOD_CASES and HIVSIM_CASES unchanged and pass.
- New `tests/test_crn.py`: removes one isolated woman from a copy of the sim at 2006 and counts how many other agents' states differ after 4 steps: EMOD′ 0 of 116,361 (main: 5.3%); Optima′ 2 of 27,517 (main: 3.4%).
- New `tests/test_optima_modules.py::test_births_per_mother`.
- `models/emod/v4/test_adapters.py::test_numba_stream` now checks only that compiled and interpreted runs match.
- Full suite on the branch: 47 passed.

## To rerun after merging
Every EMOD′ and Optima′ run changes, and hybrid IDs change: analyses 14, 24–36 and 38 (including its HostCare check), 37 and 39, 40's network hybrids, the network figures, Figure 3A and the 15 Dec numbers. Analysis 27's d15 variant (`emod_shared_stream.py`) no longer does anything, because the `shared_stream` flag is gone.

**Merged 17 Dec 2026**, with the repo re-pinned to Starsim 4.0.3, where newborns' slots come from their parent's by default (4.0.2, from PR #1680; the opt-in `crn_newborns` option is gone). The adapters added on main after this branch (Optima's transmission on EMOD′, EMOD′'s network and STI flag on Optima′) were made per person in the merge, and the network's warm-up draws from its own range (`common/crn.py`, `warmup_draws`). The stored outputs of earlier analyses are from Starsim 4.0.1 and positional draws.

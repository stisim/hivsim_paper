# 40: Common random numbers for newborns — summary

**Answer:** the cause is in Starsim 4.0.1, not in our models. Every newborn's slot is its UID. The declarative `ss.Pregnancy` dropped v3's slots drawn from the mother (`choose_slots`/`slot_scale`; `converters/migrate.py` says they were removed "since nothing read it"). So once two arms' births differ, a newborn's draws, its sex first among them, are unpaired.

A fix on a local Starsim branch (`newborn-crn`, in `~/src/starsim-newborn-crn`, commit 97be8619; since opened as Starsim PR #1680, see the addendum) gives matched births the same slot and sex in 100% of cases. On analysis 14's swap it raises the variance reduction factor (VRF) of PLHIV from 3.4 to 4.8 in 2020 and from 2.1 to 2.3 in 2024, and cuts the paired variance of stocks and HIV deaths by 1.2–1.7×. Flows, ART coverage and transmission shares stay at VRF ≈ 1: they lose their pairing through cascade-driven divergence among the starting agents, not through newborns.

**Analysis 14's engine leak is fixed in 4.0.1** (Starsim commit 7fce2260, first in v4.0.0rc4). Paired all-HIVsim runs now share every newborn until 2000, when the condensed cascade starts; analysis 14 saw divergence from 1990–91.

## Cause

- `People.grow(new_slots=None)` makes the slots the UIDs, and nothing passes slots for births.
- `ss.Births.add_births()` calls `grow(parent=...)` without slots.
- `ss.Pregnancy` goes through `grow_children()` → `add_people()` → `grow(total, placed=True)`, and the parent is only set afterwards.
- STIsim 2.0.0 has no births of its own; HIVsim's D uses `ss.Pregnancy`. `EmodDemography` passes `parent=`, so it gets the fix for free.
- Reproduction (`repro.py`): among 1,477 matched births after extra deaths, 100% have a different slot and 49% a different sex (with fetuses as agents: 90% and 43%). With the fix: 0% and 0%.

## Fix (Starsim branch `newborn-crn` from v4.0.1; Starsim PR #1680)

- `people.child_slots()` hashes (parent's slot, step, which child of the parent it is) into [2^30, 2^31); a chance clash between two children has probability 2^-30 per pair. `People.grow()` uses it whenever `parent` is given.
- `grow_children()` / `add_people(parent=)` pass the parents in, so slots exist before sex and other attributes are drawn.
- Test `test_demographics.py::test_newborn_crn` (`ss.Pregnancy` with and without fetuses as agents, `ss.Births`): fails on 4.0.1, passes on the branch.
- Starsim suite: 325 passed; the 3 failures are environmental and also fail on 4.0.1. Baselines pass.
- No downstream workaround.

## Measured effect (C = hivsim vs hivsim_cx, 60 seeds, 10,000 agents, 1985–2025)

Matched births with the same sex (same slot), 4.0.1 → fixed: 2000s 0.81 (0.63) → 1.00; 2010s 0.50 (0.005) → 1.00; 2020s 0.50 (0.00) → 1.00.

| Output | Year | VRF 4.0.1 | VRF fixed | Paired variance, 4.0.1 ÷ fixed |
|---|---|---|---|---|
| PLHIV | 2020 | 3.4 (2.0–5.5) | 4.8 (3.4–6.9) | 1.63 |
| PLHIV | 2024 | 2.1 (1.3–3.4) | 2.3 (1.7–3.4) | 1.34 |
| Population | 2020 / 2024 | 86 / 50 | 102 / 53 | 1.39 / 1.19 |
| HIV deaths | 2020 / 2024 | 1.17 / 1.05 | 1.14 / 1.16 | 1.72 / 1.45 |
| New infections | 2020 / 2024 | 1.03 / 1.23 | 1.14 / 0.83 | 1.24 / 0.69 |
| ART coverage | 2020 / 2024 | 1.00 / 1.00 | 0.92 / 0.94 | 1.41 / 1.03 |
| Transmission shares | 2020–24 | 0.88–1.30 | 0.86–1.29 | 0.78–1.63 |

Differences in flows and shares are within the bootstrap noise of 60 seeds (`outputs/vrf.csv`).

Network-figure hybrids (RN = hivsim vs emod; D = hivsim; V = C = emod; 4 seeds): 55–56% → 99.95–99.98% of matched births with the same sex. The remainder are false matches by the mother's UID (a mother born after 1985 can be a different person under the same UID); matching by the mother's slot removes them.

## Remaining leaks (downstream, not fixed)

Positional numpy RNGs (`np.random.default_rng(seed+k).random(len(uids))`) in `EmodDemography` (deaths, conceptions, birth timing), `EmodPeople` (STI flag at debut, sex-work uptake), EMOD′'s network (debut, pair formation, durations, acts), and Optima′'s modules, host and acts. Optima′'s births are Poisson counts with no mothers, so they can't be paired by mother. Making these CRN-safe would change all EMOD′/Optima′ runs and break the identity tests in `tests/test_components.py` (they compare against older commits); a decision for Robyn. Until then, size seeds for steps involving EMOD′/Optima′ parts by unpaired variance, as analysis 14 recommended.

## Hybrid IDs

No `models/` or `common/` changes, so no hybrid IDs changed. Installing the fixed Starsim will change all hybrid IDs (the runner hashes Starsim's version and commit), so stored runs will look stale and any run with births gives different numbers.

## Addendum (13 Dec)
The fix is open as Starsim PR #1680 (starsimhub/starsim). Downstream exact-baseline tests (STIsim, FPsim) change when newborns' random numbers change, so the PR makes it opt-in: `ss.options.crn_newborns` (default `False`). With the option off, results are bit-identical to Starsim main; the numbers above are with it on. This repo's pinned Starsim 4.0.1 doesn't have it, so no stored run here uses it.

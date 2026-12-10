# 32: The infectiousness-on-ART lever, EMOD′ ↔ Optima′

**Question.** `components.md` names three places where the models are likely to differ most. The cheapest to swap is how infectious people on ART are, since it is a handful of numbers. Per act, relative to an untreated person in the chronic stage:

| | EMOD′ | Optima′ |
|---|---|---|
| Suppressed | 0.04, after a 183-day ramp from 1 | 0 (`1 − efftxsupp`) |
| Not suppressed | 0.65, then 1 once ART fails (EMOD's failure timer) | 0.5 (`1 − efftxunsupp`) |

How much of the gap in new infections and in the Figure 3A shares (notably "on ART") does swapping these numbers explain, each way?

**Lever.** Parameters only; each model's mechanism stays.
- EMOD′ with Optima's: the multiplier in each ART arm's `ARTMortalityTable` (two arms × two sexes) set to 0 and 0.5 (`variants/emod_optima_artinf.py`). The ramp to the multiplier and full infectiousness after failure stay.
- Optima′ with EMOD's: `OptimaH.txfactor` for suppressed and unsuppressed set to 0.04 and 0.65 (`variants/optima_emod_artinf.py`). There's no ramp and no failure timer; Optima's svl/usvl moves stay.
- Optima's `effdx` (lower transmission once diagnosed, again on ART) is 0 in Malawi, so there is nothing behavioural to separate from the biology.

**Runs** (`run.py emod|optima`): each direction's own model and the lever hybrid, sets 0, 25, 50 × 16 seeds (cells as analysis 27), to 2025, uncalibrated, on the code with analysis 31's change (`EmodHost.dying`). Store `raw_results/swaps_a32`. Optima′ as modules (agents), as analyses 27–29.

**Measured** (`run.py tables`): for 2020 and 2024, the paired lever − own Δ (95% t interval over the 48 cells) in new infections, sexual transmissions, PLHIV, number on ART, HIV deaths, and the four shares; as a share of the gap (other model's own − this model's own).

**Expected.** EMOD′ with Optima's numbers: fewer transmissions from people on ART, so a lower "on ART" share and fewer new infections. Optima′ with EMOD's: the reverse. If the lever explains a large part of the on-ART share gap, it's a headline for 15 Dec. A refit (as analyses 28–29) would follow, since calibration absorbs part of any step.

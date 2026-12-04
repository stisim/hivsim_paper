# 28: Tier 2, the compensated refit, on the cascade step — summary

**Answer:**
- **With the score decided on 3 Dec, the two-knob refit is sane for every hybrid and pair.** beta fits at 0.79–0.99, ART uptake at 1.10–1.94, and PLHIV stays within ×1.5 everywhere. No fit ends on its box's edge.
  - An earlier run scored MPHIA by its survey intervals, about 1 point as an sd. Those four rows then decided the fit, and the hybrids met them by switching the epidemic off: beta 0.25–0.49, PLHIV 74–119k. Decided: MPHIA gets UNAIDS's ±10 points (`common/swaps/refit.py`).
- **Calibration absorbs most of the C step's effect on infections into EMOD′; into Optima′ the step is small uncalibrated and grows when compensated.** In both directions calibration keeps the C step's effect on the shares.
  - **Optima's C into EMOD′:** new infections in 2020 go from +15.8k (95% CI 13.5 to 18.1) uncalibrated to +2.2k (0.7 to 3.7) compensated. Diagnosed never treated is +17.8 → +17.1 points; on ART −9.6 → −5.4.
  - **EMOD's C into Optima′:** −1.5k (−2.7 to −0.3) → +6.9k (6.0 to 7.8). Diagnosed never treated is −28.1 → −39.7; on ART +17.2 → +16.6.
  - Most of direction 2's "absorbed" +8.4k is the **endpoint's own refit**, not the hybrid's. Optima′ refitted to these targets takes ART uptake 1.73, and its new infections fall from 35.3k to 21.9k. Optima′ + EMOD's C moves less (knobs about 1; 33.8k → 28.8k).
  - 2024 gives the same picture (`outputs/deltas.csv`).
- **Pregnancies on Optima′'s people (option A-i, decided 3 Dec) closed direction 2's ART gap.** Before them, Optima′ + EMOD's C reached only 38% ART coverage uncalibrated and 55–73% refitted. Now it reaches 81% uncalibrated and 83% compensated, because EMOD's ANC testing, PMTCT and infant testing act.
  - Two bugs in the first version of the record were found and fixed before these results (analysis 29's checks): the per-woman PMTCT was averaged over pregnancies before their 12-week visit, and mothers on ART lost Optima's protection when the cascade gave no PMTCT (Option B+), which put mother-to-child infections under EMOD's C at 20k a year in 2020 (now 5.2k uncalibrated against Optima′'s own 5.0k).
- **Optima's C on EMOD′'s people can't meet UNAIDS's ART coverage curve, at any knobs.**
  - Optima's C gives Optima's number on ART, so on EMOD′'s people coverage rises too early: 49 / 57 / 63% in 2011–13 against 35 / 43 / 49%. Then it flattens.
  - `art_uptake` only scales testing there, so the shape stays. Its MPHIA suppression is also low: 55–57% against 80–86%.
  - This is a limit of the C swap (a cascade that targets numbers, put on another epidemic), not of the refit.

## Runs

- **Code:** main merged in (D15, analysis 27's H swap), the score as decided, and Optima′'s pregnancy record (`models/optima/v4/modules.py`, `OptimaDR(pregnancy=True)` when C isn't Optima's), with both fixes (60a6a73). Also, `art_uptake` now scales ANC testing too (decided 3 Dec). Optima′ on its own refits to the same knobs and score in every version, to the last digit, as designed (the record is off with Optima's own C).
- **Hybrids:** analysis 24's four, as in the README. Cells: EMOD′ sets 0/25/50 × 16 seeds, paired.
- **Refit (`python run.py fit`):** 10 fits, up to 5 stages (3 left two fits on the edge), 648 design runs to 2022, no errors.
- **Arms (`python run.py runs`):** uncalibrated and compensated, 192 runs each, 0 errors. The no-MPHIA arm from the first run is dropped; `sensitivity.py` still re-emulates the alternative scores (`outputs/sensitivity.csv`).
- **Tables (`python run.py tables`):** `outputs/fits.csv`, `quality.csv`, `levels.csv`, `deltas.csv`, `cells.csv`, `report.txt`.
- **Tests:** 53 pass, including three new ones on the pregnancy record (pregnancies a year within 5% of births under EMOD's C, with PMTCT given; the per-woman PMTCT share near Optima's 0.9 from 2010; mothers on ART keeping Optima's MTCT).

## Fitted knobs and fit quality (16-seed means)

| Hybrid | Pairs | beta | art_uptake | Score at 1 → at knobs | UNAIDS within 10 pts | MPHIA in CI (of 4) | PLHIV within ×1.5 |
|---|---|---|---|---|---|---|---|
| EMOD′ | 0 / 1 / 2 | 0.88 / 0.98 / 0.98 | 1.10 (all) | 2.2–2.4 → 2.0–2.4 | yes | 2 | yes |
| Optima′ | one fit | 0.97 | 1.73 | 2.8–3.0 → 2.1 | yes | 2 → 4 | yes |
| EMOD′ + Optima's C | 0 / 1 / 2 | 0.79 / 0.89 / 0.90 | 1.94 / 1.83 / 1.64 | 7.0–7.5 → 5.2–6.1 | **no** | 0 → 2 | yes |
| Optima′ + EMOD's C | 0 / 1 / 2 | 0.98 (all) | 1.10 / 1.12 / 1.11 | 3.2–3.5 → 3.0–3.1 | no (+10 pts in 2015, at the tolerance) | 2 | yes |

- EMOD′ + Optima's C pair 2 (beta 0.64, art_uptake 0.79 when fitted without MPHIA in the first run) is now in line with pairs 0 and 1. That earlier value came from re-emulating inside a box centred on the MPHIA-driven optimum, so it was on the box's edge. No stronger prior was needed.
- Optima′'s prevalence part stays at about 6, at any knobs: neither knob changes the shape by age and sex.

## Levels, 2020 (means over 48 cells)

| Arm | Hybrid | New infections | Undiag / dx never treated / on ART / interrupted (% of sexual transmissions) | PLHIV | ART coverage |
|---|---|---|---|---|---|
| uncalibrated | EMOD′ | 38.6k | 35.7 / 4.6 / 45.5 / 14.2 | 915k | 79.9 |
| uncalibrated | EMOD′ + Optima's C | 54.3k | 38.4 / 22.4 / 35.9 / 3.3 | 1124k | 73.5 |
| uncalibrated | Optima′ | 35.3k | 41.0 / 41.6 / 12.0 / 5.4 | 1129k | 78.4 |
| uncalibrated | Optima′ + EMOD's C | 33.8k | 28.9 / 13.5 / 29.2 / 28.5 | 1104k | 80.8 |
| compensated | EMOD′ | 33.3k | 30.6 / 3.8 / 50.1 / 15.5 | 847k | 82.4 |
| compensated | EMOD′ + Optima's C | 35.5k | 30.0 / 21.0 / 44.7 / 4.3 | 880k | 81.7 |
| compensated | Optima′ | 21.9k | 26.1 / 48.4 / 16.5 / 8.9 | 999k | 85.6 |
| compensated | Optima′ + EMOD's C | 28.8k | 25.8 / 8.7 / 33.1 / 32.3 | 1027k | 82.9 |

## Paired Δs, 2020 (95% CI over 48 cells)

| Comparison | Quantity | Uncalibrated | Compensated | Absorbed (comp. − uncal.) |
|---|---|---|---|---|
| Optima's C into EMOD′ | new infections | +15.8k (13.5, 18.1) | +2.2k (0.7, 3.7) | −13.5k |
| | dx never treated (pts) | +17.8 | +17.1 | −0.6 |
| | on ART (pts) | −9.6 | −5.4 | +4.2 |
| | ART coverage (pts) | −6.4 | −0.7 | +5.6 |
| EMOD's C into Optima′ | new infections | −1.5k (−2.7, −0.3) | +6.9k (6.0, 7.8) | +8.4k |
| | dx never treated (pts) | −28.1 | −39.7 | −11.6 |
| | on ART (pts) | +17.2 | +16.6 | −0.6 |
| | ART coverage (pts) | +2.4 | −2.8 | −5.2 |
| Gap: Optima′ − EMOD′ | new infections | −3.3k (−5.4, −1.1) | −11.4k (−13.0, −9.7) | −8.1k |
| | dx never treated (pts) | +37.0 | +44.6 | +7.7 |
| | on ART (pts) | −33.5 | −33.5 | 0.0 |

- The C step's share effects (diagnosed never treated and on ART) survive calibration in both directions. This is analysis 24's finding, now compensated.
- In direction 1, calibration absorbs about 85% of the effect on infections.
- In direction 2, the compensated step is larger than the uncalibrated one, and changes sign. That is because Optima′'s own refit lowers its infections more than the hybrid's does.
- Calibration widens the gap in totals between the endpoints (−3.3k → −11.4k), and it doesn't touch the on-ART share gap.

## Open

- **The endpoint refits are a component of their own** (calibration choices). Optima′ refits to ART uptake 1.73 under these targets, which moves its 2020 infections by −13.4k: about as much as either C step. Report it as its own step, as the README plans ("each endpoint's refit against itself").
- **Optima's C on EMOD′ is limited by its curve's shape** (above). If that hybrid must meet the stopping rule, it would need a third knob (the timing of Optima's number on ART), not more of these two.
- **A-ii (Optima's C drawing its PMTCT per pregnant woman on its own D) is within noise of A-i** (analysis 29): mother-to-child infections +0.04k (−0.25, +0.32) in 2020, new infections +0.5k (−0.6, +1.6). So the change of PMTCT's form in direction 2's C step doesn't move the result.
- **Analysis 27's "+2.0k vs −4.6k" item:** with pregnancies, direction 2's C step on agents is −1.5k uncalibrated, close to analysis 24's compartmental −4.6k (which had pregnancies at Optima's birth rate). The missing ANC and PMTCT were most of the difference.
- **Next:** the same refit on analysis 27's H step: analysis 29.

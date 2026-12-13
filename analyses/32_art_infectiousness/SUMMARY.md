# 32: The infectiousness-on-ART lever, EMOD′ ↔ Optima′ — summary

**Answer:**
- **New infections: the lever is large, larger than the whole gap between the two ends.** Swapping only how infectious people on ART are (per act, relative to untreated chronic: EMOD 0.04 suppressed / 0.65 not suppressed; Optima 0 / 0.5):
  - EMOD′ with Optima's numbers: −4.7k new infections in 2020 (95% CI −5.6k to −3.7k; −12%), −6.9k in 2024 (−18%). That is 1.5 and 0.8 times the gap (−3.2k, −8.4k).
  - Optima′ with EMOD's numbers: +11.3k in 2020 (+9.7k to +12.9k; +32%), +14.1k in 2024 (+47%). That is 3.5 and 1.7 times the gap.
  - The response is asymmetric: Optima′ gains more from suppressed people transmitting at 4% than EMOD′ loses when they stop. Optima′ has more people on ART (885k against 733k in 2020) and almost all of them suppressed.
- **The "on ART" share: the lever explains little of the gap.** It moves the share by −4.2 points in EMOD′ and +3.9 in Optima′, about 12% of the 34-point gap both ways. The gap in that share is about who is on ART and for how long (the cascade, analyses 24 and 27), not about how infectious they are per act.
- **The undiagnosed share moves towards the other model** (EMOD′ +1.8 points, Optima′ −4.4: 0.3 and 0.8 of the gap in 2020). The interrupted share moves away from it in both directions (EMOD′ +2.2, Optima′ −0.7).
- So the ends' near-agreement on the total again hides large offsetting differences, as with natural history (analysis 27). These Δs are uncalibrated; a refit would absorb part of them (28–73% for the H step, analysis 29).

## Runs

- Each direction: its own model and the lever hybrid, sets 0, 25, 50 × 16 seeds, to 2025, uncalibrated, with analysis 31's change. 192 runs, 0 errors (`logs/emod.log`, `logs/optima.log`). Store `raw_results/swaps_a32` (not committed).
- Lever variants: `variants/emod_optima_artinf.py` (the multiplier in each ART arm's `ARTMortalityTable`, two arms × two sexes; ramp and failure timer kept) and `variants/optima_emod_artinf.py` (`OptimaH.txfactor`; no ramp or failure timer).
- Note: in EMOD′ this lever sits in the cascade (the campaign's ART intervention hands the multiplier to the disease), in Optima′ in the disease. See `components.md`, decision 1.

## 2020 and 2024 paired Δs (lever − own)

From `outputs/report.txt` (95% t intervals over 48 cells); share of gap = Δ / (other model's own − this model's own).

| Direction | Year | New infections | Undiagnosed | Diagnosed never treated | On ART | Interrupted |
|---|---|---|---|---|---|---|
| EMOD′ ← Optima's | 2020 | −4.7k (−5.6, −3.7) [1.46] | +1.8 [0.31] | +0.3 [0.01] | −4.2 [0.13] | +2.2 [−0.26] |
| EMOD′ ← Optima's | 2024 | −6.9k (−8.2, −5.6) [0.82] | +0.8 [0.12] | +0.0 [0.00] | −4.2 [0.13] | +3.4 [−0.36] |
| Optima′ ← EMOD's | 2020 | +11.3k (9.7, 12.9) [3.52] | −4.4 [0.77] | +1.3 [−0.03] | +3.9 [0.11] | −0.7 [−0.09] |
| Optima′ ← EMOD's | 2024 | +14.1k (12.2, 16.1) [1.68] | −4.7 [0.69] | +2.4 [−0.07] | +3.7 [0.11] | −1.5 [−0.16] |

Tables in `outputs/steps.csv` and `cells.csv`.

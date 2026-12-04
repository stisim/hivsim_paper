# 29: The H step (with C and C+H), both ways, uncalibrated and compensated; and the A-ii check — summary

**Answer (2020; 2024 the same picture, `outputs/steps.csv`):**
- **H drives new infections in both directions, and calibration absorbs much of it into EMOD′ but less into Optima′.** EMOD's H gives more infections than Optima's on either model's people (as analysis 27).
  - H's two-slot Shapley value is −32.3k (95% CI −34.5 to −30.0) uncalibrated and −8.8k (−10.7 to −6.8) compensated into EMOD′, so about 73% absorbed.
  - Into Optima′ it is +38.8k (37.6 to 40.0) → +28.0k (26.8 to 29.2), about 28% absorbed.
  - The interaction of C and H on infections is large uncalibrated (−17.3k into EMOD′, −25.8k into Optima′) and shrinks by about 70% compensated (−5.3k, −7.5k).
- **C carries the split between diagnosed never treated and on ART, in both directions and with or without calibration.**
  - Diagnosed never treated: Shapley C +25.0 → +29.5 points into EMOD′, −20.5 → −29.5 into Optima′.
  - On ART: −18.9 → −15.2 and +12.6 → +11.8.
  - C and H together close the whole diagnosed-never-treated gap between the ends (share of the gap 1.0 in both directions, both calibrations).
  - H's part of that split is smaller but not nil: diagnosed never treated +10.7 → +15.7 into EMOD′, −17.1 → −16.9 into Optima′.
- **H carries the undiagnosed share, and C and H pull "interrupted" in opposite directions.**
  - Undiagnosed: Shapley H +26.3 → +28.0 points into Optima′, and C ≈ 0 after calibration in both directions.
  - Interrupted: C −16.2 → −14.5 (into EMOD′) and +15.3 → +16.0 (into Optima′); H +11.2 → +10.3 and −11.7 → −14.0.
- **C's effect on infections is small once compensated:** −0.4k (−2.3 to +1.4) into EMOD′, +3.2k (2.2 to 4.2) into Optima′. Uncalibrated it was +7.1k and −14.4k.
- **A-ii is within noise of A-i:** Optima's C drawing its PMTCT number per pregnant woman, against numpmtct's share in D. Mother-to-child infections +0.04k (−0.25 to +0.32), new infections +0.5k (−0.6 to +1.6), PLHIV +0.7%, shares within 1 point. So the change of PMTCT's form under EMOD's C doesn't move direction 2's results.
- **Analysis 27's open item is mostly explained.** With pregnancies, direction 2's C step (uncalibrated, as agents) is −1.5k (−2.7 to −0.3), against +2.0k without them (analysis 27) and −4.6k compartmental (analysis 24). The missing ANC and PMTCT were most of the difference.

## Two bugs found and fixed before these results

These checks found two bugs in the pregnancy record (`models/optima/v4/modules.py`, built 3 Dec). Both are fixed, each with a test, and every run here is on the fixed code (60a6a73):
1. **The PMTCT share was averaged over all pregnant women diagnosed and not on ART,** including those before their 12-week visit, who can't have PMTCT yet. So it was about 0.6 where Optima's is 0.9. Now it's averaged over pregnancies past the visit, and is 0.82–0.86 from 2010. The rest is women diagnosed after the visit.
2. **Mothers on ART lost Optima's protection when the cascade gave no PMTCT.** Optima's births protect them partly through the numpmtct share. Under EMOD's C, Option B+ puts pregnant women on ART rather than PMTCT, so that share was near 0. Mother-to-child infections in Optima′ + EMOD's C were 20k a year in 2020, against 5k. Now mothers on ART keep Optima's MTCT at full PMTCT coverage (2 × pmtcteff, its double count), whatever the cascade.

Analysis 28 was rerun on the fixed code; its direction-2 numbers changed (its SUMMARY).

## Runs

- **Hybrids:** analysis 27's eight (`analyses/27_h_swap/run.py`): EMOD′ with Optima's C, H or both; Optima′ (modules) with EMOD's C, H or both; and the two ends. EMOD′'s sets 0, 25, 50 × 16 seeds, paired. Plus A-ii (`variants/optima_aii.py`), 48 cells.
- **Refit:** analysis 28's (score b, prior 0.1, up to 5 stages, 3 seeds per design point): 22 fits, no errors, none on its box's edge. The two ends and analysis 28's C hybrids refit to the same knobs as analysis 28.
- **Arms:** uncalibrated and compensated, 384 runs each, plus A-ii 48, with 0 errors. Tables from analysis 27's `tables.py` (`steps`), per calibration.
- **Outputs:** `outputs/fits.csv`, `cells.csv`, `steps.csv`, `absorbed.csv`, `aii.csv`, `report.txt`, `steps_2020.png`, `steps_2024.png`.
- **Tests:** 53 pass.

## Fitted knobs (beta / art_uptake; score at the knobs, its MPHIA part)

| Hybrid | Pairs 0 / 1 / 2 | Score (MPHIA part) |
|---|---|---|
| EMOD′ | 0.88–0.98 / 1.10 | 1.9–2.1 (4.3–4.7) |
| EMOD′ + Optima's C | 0.79–0.90 / 1.64–1.94 | 4.6–5.6 (14–17) |
| EMOD′ + Optima's H | 1.14 / 1.35 / 1.30; 1.03–1.05 | 1.7–2.0 (4.0–4.3) |
| EMOD′ + Optima's C and H | 1.09 / 1.27 / 1.19; 1.61 / 2.17 / 1.81 | 1.8–2.3 (2.5–3.6) |
| Optima′ | 0.97 / 1.73 (one fit) | 2.1 (0.9) |
| Optima′ + EMOD's C | 0.98 / 1.10–1.12 | 3.0–3.2 (4.7–4.8) |
| Optima′ + EMOD's H | 0.90–0.91 / 2.08–2.38 | 7.5–8.3 (17–19) |
| Optima′ + EMOD's C and H | 1.01 / 1.21–1.22 | 3.9–4.1 (5.8–5.9) |

- **Optima's H on EMOD′ needs transmission raised (beta 1.14–1.35).** Uncalibrated, that hybrid's PLHIV falls to 554k (EMOD′ 915k). Optima's H is less infectious than EMOD's in acute and late infection, with its level set relative to chronic (analysis 27, adapter 2). Compensated, PLHIV is 980k.
- **The two worst fits both have Optima's C on an epidemic not Optima's.**
  - EMOD′ + Optima's C (analysis 28) and Optima′ + EMOD's H: art_uptake 2.1–2.4, MPHIA part 17–19.
  - Optima's C gives Optima's numbers on ART. On another epidemic's PLHIV, coverage takes the wrong shape over time, which neither knob changes (analysis 28).

## Levels, 2020 (means over 48 cells)

| Calibration | Direction | Arm | New infections (of which MTCT) | PLHIV | ART cov. | Undiag / dx never treated / on ART / interrupted |
|---|---|---|---|---|---|---|
| uncal. | into EMOD′ | own | 38.6k (1.7k) | 915k | 79.9 | 35.7 / 4.6 / 45.5 / 14.2 |
| | | C | 54.3k (3.9k) | 1124k | 73.5 | 38.4 / 22.4 / 35.9 / 3.3 |
| | | H | 14.9k (0.7k) | 554k | 82.7 | 24.8 / 8.1 / 36.5 / 30.7 |
| | | C+H | 13.4k (1.1k) | 542k | 79.3 | 42.2 / 40.3 / 8.3 / 9.2 |
| | into Optima′ | own | 35.3k (5.0k) | 1129k | 78.4 | 41.0 / 41.6 / 12.0 / 5.4 |
| | | C | 33.8k (5.8k) | 1104k | 80.8 | 28.9 / 13.5 / 29.2 / 28.5 |
| | | H | 87.0k (7.3k) | 1255k | 70.0 | 62.6 / 16.8 / 19.1 / 1.5 |
| | | C+H | 59.7k (7.1k) | 1058k | 77.5 | 59.9 / 3.9 / 27.1 / 9.0 |
| comp. | into EMOD′ | own | 33.3k (1.6k) | 847k | 82.4 | 30.6 / 3.8 / 50.1 / 15.5 |
| | | C | 35.5k (1.8k) | 880k | 81.7 | 30.0 / 21.0 / 44.7 / 4.3 |
| | | H | 27.2k (1.7k) | 980k | 83.4 | 24.5 / 7.1 / 39.3 / 29.1 |
| | | C+H | 24.1k (1.6k) | 912k | 80.7 | 25.6 / 49.0 / 14.2 / 11.2 |
| | into Optima′ | own | 21.9k (3.4k) | 999k | 85.6 | 26.1 / 48.4 / 16.5 / 8.9 |
| | | C | 28.8k (5.2k) | 1027k | 82.9 | 25.8 / 8.7 / 33.1 / 32.3 |
| | | H | 53.7k (4.0k) | 944k | 79.4 | 52.1 / 21.3 / 24.2 / 2.3 |
| | | C+H | 53.1k (6.0k) | 1021k | 81.7 | 55.7 / 2.1 / 31.3 / 10.9 |

## Steps, 2020: two-slot Shapley values and interaction (paired, 95% CI over 48 cells)

| Direction | Quantity | Shapley C, uncal. → comp. | Shapley H, uncal. → comp. | Interaction, uncal. → comp. |
|---|---|---|---|---|
| into EMOD′ | new infections | +7.1k → −0.4k | −32.3k → −8.8k | −17.3k → −5.3k |
| | undiagnosed (pts) | +10.1 → +0.2 | −3.6 → −5.3 | +14.7 → +1.7 |
| | dx never treated | +25.0 → +29.5 | +10.7 → +15.7 | +14.5 → +24.7 |
| | on ART | −18.9 → −15.2 | −18.3 → −20.7 | −18.6 → −19.7 |
| | interrupted | −16.2 → −14.5 | +11.2 → +10.3 | −10.6 → −6.7 |
| into Optima′ | new infections | −14.4k → +3.2k | +38.8k → +28.0k | −25.8k → −7.5k |
| | undiagnosed | −7.4 → +1.7 | +26.3 → +28.0 | +9.5 → +3.9 |
| | dx never treated | −20.5 → −29.5 | −17.1 → −16.9 | +15.2 → +20.4 |
| | on ART | +12.6 → +11.8 | +2.5 → +2.9 | −9.1 → −9.6 |
| | interrupted | +15.3 → +16.0 | −11.7 → −14.0 | −15.6 → −14.8 |

Each step in each order (C first, H first, C second, H second, both), with its share of the gap: `outputs/report.txt` and the figure.

- The gap between the ends in total new infections is small (−3.3k uncalibrated, −11.4k compensated) next to the steps, so shares of the gap in infections aren't meaningful. The steps' Δs are the result.
- **Calibration shrinks the H step and the interaction on infections, but leaves the C step's share effects alone, or makes them larger.** The share structure of Figure 3A is set by the components, not by how the hybrids were fitted.

![Steps, 2020](outputs/steps_2020.png)

## Open

- **The endpoint refits as a step of their own** (analysis 28): Optima′'s own refit (ART uptake 1.73) moves its 2020 infections by −13.4k. That's part of every direction-2 compensated step.
- **Optima's C on another model's epidemic can't take the right coverage shape** with these two knobs (EMOD′ + Optima's C; Optima′ + EMOD's H). If those hybrids must meet the stopping rule, they need a timing knob for Optima's number on ART.
- **Infectiousness units when H is foreign** (analysis 27, decision 1, provisional relative-to-chronic): the size of H's step on infections depends on it, though compensation absorbs much of the level.
- **Next:** the remaining slots (S, NT, DR), and the paper's decomposition figure from the compensated steps.

# Decomposition figures for the 15 Dec review

Made by `make_decomposition_figures.py` (from the repo root: `python docs/interim/make_decomposition_figures.py`). It reads stored outputs only and runs no simulations. Figures are in `figures/`, as PNG (200 dpi) and SVG (text kept as text). Running the script also prints every number quoted here.

**Terms.** C = cascade and interventions; H = natural history and ART biology (EMOD′'s `EmodH`, Optima′'s `OptimaH`). Direction 1 is EMOD′ taking Optima′'s parts; direction 2 is Optima′ taking EMOD′'s. Names as in `docs/naming.md`. The shares are Figure 3A's, as % of sexual transmissions, by the source's status. Δ is paired over 48 cells (EMOD′ parameter sets 0/25/50 × 16 seeds), with 95% t intervals. The gap is the other model's own value minus this model's own value.

**Caveats for every figure**
- **Hybrids are counterfactuals, not predictions.** An uncalibrated hybrid shows what one part does with everything else held fixed. No hybrid has been checked against data, and the compensated arms fit only two knobs.
- **Units when H is foreign (decided 13 Dec, components.md decision 7):** infectiousness is relative to the model's own untreated chronic stage. So H swaps the *shape* of infectiousness over stage and ART, while T keeps each model's calibrated level. The size of H's effect on new infections depends on this choice.
- **Our ends, not the published models.** The gap is between EMOD′ and Optima′ as we run them. Our Optima project is not the one MIHPSA published, and EMOD′ uses the 2025 campaign file (analysis 30).
- The PNGs are static, with no hover or table view. The numbers are in the source CSVs and in the script's printout.

---

## Figure 1: waterfalls, both ways

Files: `decomp1_waterfall_{emod,optima}_{2020,2024}_{uncalibrated,compensated}.png/.svg`. The main slides are the two `2020_uncalibrated` files. 2024 and the compensated versions are backups.

**What it shows.** One panel per quantity: new infections and the four shares. Each panel walks from the own model to the other model:
1. the own model;
2. + C, then + H, as two-slot **Shapley values**. Each bar is the mean of that part's Δ when swapped first and when swapped second. The ▽ and ▼ markers show where the bar would end if the part were swapped first or second, so the order effect is visible. Shapley C + Shapley H equals the C+H hybrid's paired Δ exactly (checked to 1e-11), so the running total after H is the C+H hybrid.
3. + "parts not yet swapped": the other end minus the C+H hybrid. Its interval is unpaired (Welch), because the ends are different models.
4. the other model.

Below a gap, the **ART-infectiousness lever (analysis 32)** is drawn as a separate hatched bar starting from the own value. It was run alone on each own model, not on top of C+H, so it is not part of the chain and must not be added to it.

**Key numbers, 2020, uncalibrated.** Δs below are Shapley values; the fraction after each is its share of the gap.

| | New infections | Undiagnosed | Dx never treated | On ART | Interrupted |
|---|---|---|---|---|---|
| **Direction 1: EMOD′ → Optima′** | 38.6k → 35.3k (gap −3.3k) | 35.7 → 41.0 | 4.6 → 41.6 | 45.5 → 12.0 | 14.2 → 5.4 |
| C | +7.1k [5.8, 8.4] | +10.1 | +25.0 (0.68) | −18.9 (0.56) | −16.2 |
| H | −32.3k [−34.5, −30.0] | −3.6 | +10.7 (0.29) | −18.3 (0.55) | +11.2 |
| C+H | −25.2k (7.7× gap) | +6.4 (1.22) | +35.7 (0.97) | −37.2 (1.11) | −5.0 (0.57) |
| not yet swapped | +21.9k | −1.2 | +1.2 | +3.7 | −3.8 |
| lever alone | −4.7k | +1.8 | +0.3 | −4.2 (0.13) | +2.2 |
| **Direction 2: Optima′ → EMOD′** | 35.3k → 38.6k (gap +3.3k) | 41.0 → 35.7 | 41.6 → 4.6 | 12.0 → 45.5 | 5.4 → 14.2 |
| C | −14.4k [−15.6, −13.2] | −7.4 | −20.5 (0.55) | +12.6 (0.38) | +15.3 |
| H | +38.8k [37.6, 40.0] | +26.3 | −17.1 (0.46) | +2.5 (0.08) | −11.7 |
| C+H | +24.4k (7.5× gap) | +18.9 | −37.6 (1.02) | +15.1 (0.45) | +3.6 (0.41) |
| not yet swapped | −21.2k | −24.2 | +0.6 | +18.4 (0.55) | +5.1 |
| lever alone | +11.3k | −4.4 | +1.3 | +3.8 (0.11) | −0.7 |

**Takeaways**
- **C+H closes the "diagnosed, never treated" gap in both directions, in both years, with or without the refit** (0.97–1.16 of the gap). That is the clearest sign the method works: a part-by-part account of a 37-point disagreement.
- **H moves new infections by 10–12 times the gap in totals (Shapley; 7–16× swapped alone).** The ends agree on the total only because other parts offset H, mainly each model's calibrated transmission level in T. Hence the large "not yet swapped" bar for new infections.
- **The on-ART share is asymmetric.** C+H closes it going into EMOD′'s parts the other way (direction 1, 1.11), but only 0.45 into Optima′ (direction 2). There, about half of the on-ART gap sits in parts not yet swapped (network, transmission, seeding, population), and that half is a target for the next swaps.
- The interrupted share: C and H pull in opposite directions in both directions (C ≈ ±16, H ≈ ∓11), and C+H leaves 0.4–0.6 of its gap.

**Caveats**
- The order matters a lot. For new infections in direction 1, C is +15.8k if swapped first and −1.5k if second; H is −23.6k first and −40.9k second. The interaction is −17.3k (−19.5, −15.1). Shapley values are one fair split, not the only one, which is why the markers are on the bars.
- In direction 1, the interrupted panel's Shapley-C bar runs below 0%. That is an artefact of averaging the two orders (C first gives −10.9; C second −21.5, from the H hybrid's 30.7%). No hybrid has a negative share.
- The undiagnosed panel's share-of-gap numbers are large because that gap is small (5 points, and 1 point in 2024 compensated). Read the Δs, not the shares of the gap.
- **Compensated versions:** both ends are refit too, so the ends and the gap change. In 2020, EMOD′ is 33.3k and Optima′ 21.9k, a gap of −11.4k, not −3.3k. The lever has no compensated run, so these versions have no lever bar.

**Source.** `analyses/29_h_refit/outputs/steps.csv` (unconditioned rows; every run took off) and `cells.csv` for the ends and the remainder. Direction 1 is identical to analysis 27. For direction 2, analysis 29's uncalibrated arm supersedes analysis 27's (see the inconsistencies section). The lever comes from `analyses/32_art_infectiousness/outputs/steps.csv`.

**Adding analysis 33 (C+H+lever together).** When `analyses/33_*/outputs/cells.csv` exists, the script adds a violet step, "+ lever, after C+H", between H and "not yet swapped", and the remainder shrinks to match. The order is labelled on the row. Set the arm names in `A33` at the top of the script (default `own` / `CH` / `CHL`). If analysis 33 has its own C+H arm on the same cells, the step is paired with an interval. If not, it falls back to a33's (C+H+lever − own) minus a29's (C+H − own), with no interval and an asterisk on the figure. The remainder then loses its interval (a TODO in `waterfall_rows`). This was tested with a mock file. Once analysis 33 lands and its code version is known, check that its own arms match analysis 29's (analysis 32's did not quite match; see below).

---

## Figure 2: what refitting absorbs

Files: `decomp2_calibration_absorbs_{2020,2024}.png/.svg`.

**What it shows.** For each part swapped *alone* into the own model ("C first" and "H first"; the same comparison as analysis 28's C step), the paired Δ uncalibrated (light blue) against compensated (dark blue; the hybrid and the own model each refit on beta and ART uptake), with 95% intervals. One panel per quantity.

**Key numbers, 2020** (uncalibrated → compensated)

| Swap | New infections | Dx never treated | On ART | Undiagnosed |
|---|---|---|---|---|
| Optima′'s C into EMOD′ | +15.8k → +2.2k | +17.8 → +17.1 | −9.6 → −5.4 | +2.7 → −0.6 |
| Optima′'s H into EMOD′ | −23.6k → −6.1k | +3.5 → +3.3 | −9.0 → −10.8 | −11.0 → −6.1 |
| EMOD′'s C into Optima′ | −1.5k → +6.9k | −28.1 → −39.7 | +17.2 → +16.6 | −12.1 → −0.3 |
| EMOD′'s H into Optima′ | +51.7k → +31.8k | −24.8 → −27.1 | +7.1 → +7.7 | +21.6 → +26.0 |

**Takeaway.** Calibration absorbs most of each part's effect on new infections into EMOD′ (C 86%, H 74%), and less into Optima′ (H 39%). The share shifts in "diagnosed, never treated", "on ART" and "interrupted" survive the refit, so the structure of Figure 3A is set by the parts, not by the fitting.

**Caveats**
- **Compensated Δs into Optima′ include Optima′'s own refit.** Optima′ refits to ART uptake 1.73, which lowers its 2020 infections by 13.4k. That is why C into Optima′ *grows* (−1.5k → +6.9k). Analysis 28 recommends reporting the endpoint refit as a step of its own; it isn't one here.
- The undiagnosed share is the exception. Its C-step shift is largely absorbed (−12.1 → −0.3 into Optima′), so "the share shifts survive" applies to the treatment shares, not to undiagnosed.
- Two hybrids, both with Optima′'s C on an epidemic that isn't Optima′'s (EMOD′ + Optima′'s C; Optima′ + EMOD′'s H), can't meet UNAIDS's ART coverage curve at any knobs. Their compensated arms are the worst fits (analyses 28, 29).
- The Shapley versions (analysis 29 SUMMARY table) tell the same story: H on infections −32.3k → −8.8k into EMOD′, +38.8k → +28.0k into Optima′.

**Source.** `analyses/29_h_refit/outputs/steps.csv`, steps "C first" and "H first", by calibration. These match analysis 28's `deltas.csv` for the C step (+15.8k → +2.2k; −1.5k → +6.9k).

---

## Figure 3: the ART-infectiousness lever

Files: `decomp3_art_infectiousness_lever_{2020,2024}.png/.svg`.

**What it shows.** The per-act infectiousness on ART, swapped as parameters only, with each model keeping its mechanism. Optima's numbers are suppressed 0, unsuppressed 0.5; EMOD's are 0.04 after a 183-day ramp, and 0.65 rising to full after failure. The Δ in new infections and in the on-ART share each way, as a share of the gap between analysis 32's own arms, with the 95% paired interval divided by the gap.

**Key numbers (`analyses/32_art_infectiousness/outputs/report.txt`)**

| | 2020: new infections | 2020: on ART | 2024: new infections | 2024: on ART |
|---|---|---|---|---|
| EMOD′ with Optima′'s numbers | −4.7k (−5.6, −3.7) = **1.46×** gap −3.2k | −4.2 pts = **0.125** of −33.9 | −6.9k = **0.82×** gap −8.4k | −4.2 = 0.127 |
| Optima′ with EMOD′'s numbers | +11.3k (9.7, 12.9) = **3.52×** gap | +3.9 pts = **0.113** | +14.1k = **1.68×** | +3.7 = 0.113 |

**Takeaway (2020).** A handful of parameters moves new infections by 1.5–3.5 times the whole gap, but moves the on-ART share by only 11–13% of its 34-point gap. So the totals are sensitive to this lever while the on-ART share isn't. The on-ART share gap sits in who is on ART and who transmits (C, H and the parts not yet swapped), not in how infectious people on ART are.

**Caveats**
- **"More than the whole gap" holds in 2020, not in 2024 for direction 1.** EMOD′ with Optima′'s numbers moves 2024 infections by 0.82× the gap (the 2024 gap is larger, −8.4k). The 2024 figure's title says "0.82–1.68× the gap". The on-ART result (~12%) holds in both years.
- Uncalibrated and not refit. Calibration would absorb part of the effect on infections, as it does for C and H (Figure 2).
- The share of the gap uses analysis 32's own arms, with the gap treated as fixed (the interval covers only the paired Δ). The gap in totals is small (3.2k), so the infections ratio is sensitive to it. Read the Δ (−4.7k, +11.3k).
- The lever isn't symmetric in form. Optima′ gets EMOD′'s two numbers without EMOD′'s ramp or failure timer, while EMOD′ keeps its ramp and failure on Optima′'s numbers.

## Figure 4: HIVsim → EMOD′, every combination (analysis 38)

Files: `decomp6_hivsim_emod_shapley_{2020,2024}.png/.svg`, made by `make_hivsim_shapley_figure.py` from `analyses/38_hivsim_bridges/outputs/shapley.csv`.

**What it shows.** Each part's Shapley value over all 16 subsets of D, RN, V (S+T+H) and C between HIVsim and EMOD′, paired by cell with 95% t intervals, and their sum (EMOD′ own − HIVsim own). In 2020 the network carries most of the difference in the shares (undiagnosed −30.4 points, on ART +22.4, interrupted +8.0); the cascade carries undiagnosed −16.2 and interrupted +11.6; the disease mostly raises new infections (+11.1k); population moves no share by more than 1.3 points.

**Caveats.** Uncalibrated; HIVsim's parameters provisional. New infections over 48 cells, shares over the 35 cells where every combination has shares defined. Differences between these builds, not the published models.

---

## Inconsistencies and gaps found between analyses

1. **Direction 2 (into Optima′), uncalibrated: analysis 27's numbers are superseded by analysis 29's.** Analysis 29 added Optima′'s pregnancy record and fixed two bugs in it. Analysis 27 → 29: C first +2.0k → −1.5k; Shapley C −10.2k → −14.4k; Shapley H +39.6k → +38.8k; interaction −24.3k → −25.8k. Analysis 27's SUMMARY table for direction 2 is therefore out of date. The figures use analysis 29's. Direction 1 is identical in both analyses.
2. **Analysis 32's own arms are not analysis 29's.** They were run on code with analysis 31's change (`EmodHost.dying`). EMOD′ 2020: 38.5k vs 38.6k; shares 35.3 / 5.0 / 45.9 / 13.8 vs 35.7 / 4.6 / 45.5 / 14.2; gap −3.21k vs −3.27k. This is within noise, but the lever's cells are not paired with analysis 29's. That is a second reason, besides run order, not to stack the lever on the C/H chain. Figure 1 draws the lever's Δ from analysis 29's own value; figure 3 divides by analysis 32's gap (1.46 there; 1.43 if divided by analysis 29's gap).
3. **The brief's "lever moves totals by more than the whole gap" is true for 2020 only** (see figure 3's caveats). "~12% of the on-ART gap" checks out: 0.125 and 0.113.
4. **C+H closes the on-ART share gap in direction 1 (1.11) but not in direction 2 (0.45; 0.28 compensated in 2024).** Not inconsistent, but the asymmetry is worth a sentence on the slide.
5. **No compensated lever run.** Figure 1's compensated versions have no lever bar.
6. **Analysis 33** (C+H+lever) has not landed. The hook is in place, as described under figure 1.
7. **Palette check.** The `dataviz` validator script needs `node`, which isn't installed here, so it wasn't run. The figures use the skill's reference palette slots 1–3 (blue / orange / aqua), which are documented as passing all pairs in light mode, plus neutral greys and an ordinal blue pair (steps 250 and 600).

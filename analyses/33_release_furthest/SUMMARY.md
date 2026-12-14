# 33: Release check, and the furthest hybrid both ways — summary

**Answers:**
- **(a) The released Starsim 4.0.1 / STIsim 2.0.0 give the same models.** Optima′ is bit-identical to analysis 32's own runs on the old pin, 48 of 48 cells. EMOD′ is identical to 2002, then its cascade's draws diverge; in distribution it is the same model: 1 of 36 comparisons (2020, 2024) is flagged, HIV deaths in 2024, −3.2% (z −2.15). Over 2000–2024 that series has |z| > 2 in 3 of 25 years, mean −0.1%: read as chance. All EMOD′ count differences lean slightly negative (mean z about −0.4, at most −1.7%), as with D15 in analysis 27; not chased.
- **(b) The furthest hybrid we can build today is C+H, and it already carries the infectiousness-on-ART lever.** In both rebuilds, infectiousness on ART is applied by H and the hybrid's host is H's model's: Optima's H brings `txfactor` 0 / 0.5 into EMOD′; EMOD's H on Optima′'s people reads EMOD's ART tables, 0.04 / 0.65 with the 183-day ramp (`outputs/artinf.txt`). So no separate lever arm is needed, and in the rebuilds as they stand ART's effect sizes travel with the disease (relevant to decision 1 in `components.md`). Mother-to-child transmission on ART is not carried by H.
- **Into EMOD′, C+H reproduces Optima′'s Figure 3A shares** (all within 6 points; "interrupted" is the weakest, 0.43 of its gap), **but not its new infections**: C+H moves them by −24.3k against a gap of −2.8k, leaving +21.6k for the parts not yet swappable. **Once compensated (refit at analysis 29's knobs), C+H is consistent with Optima′ in new infections too**, though the interval is wider than the uncalibrated gap and the knobs are analysis 29's, not a new refit: what remains is −2.2k (95% CI −6.3k to +1.8k), and every share is within 3 points.
- **Into Optima′, C+H closes "diagnosed, never treated" but less than half of "on ART" and "interrupted"**, and pushes "undiagnosed" away from EMOD′. The parts not yet swappable (population, network, seeding, transmission) carry about 20 points of "on ART" and 25 of "undiagnosed", calibrated or not. That is where the next steps, starting with the network now that Optima′ has one (analysis 34), should look.

## Gap closure by C+H, 2020 (uncalibrated)

Gap = the other model's own − this model's own; Δ = C+H − own, paired by cell (95% t interval, 48 cells); share closed = Δ / gap; remains = the other model's own − C+H. Share closed isn't given for new infections: the step dwarfs the gap.

| Direction | Quantity | Gap | Δ | Share closed | Remains |
|---|---|---|---|---|---|
| into EMOD′ | new infections | −2.8k | −24.3k (−26.2, −22.5) | – | +21.6k (19.9, 23.2) |
| | undiagnosed | +6.8 | +8.5 | 1.26 (1.00, 1.52) | −1.8 |
| | diagnosed never treated | +36.6 | +33.9 | 0.93 (0.89, 0.96) | +2.7 |
| | on ART | −34.8 | −38.7 | 1.11 (1.07, 1.15) | +3.9 |
| | interrupted | −8.6 | −3.7 | 0.43 (0.29, 0.56) | −4.9 |
| into Optima′ | new infections | +2.8k | +24.3k (22.6, 26.0) | – | −21.5k (−23.6, −19.4) |
| | undiagnosed | −6.8 | +18.6 | −2.75 (−2.93, −2.57) | −25.4 |
| | diagnosed never treated | −36.6 | −37.7 | 1.03 (1.00, 1.06) | +1.1 |
| | on ART | +34.8 | +15.3 | 0.44 (0.41, 0.47) | +19.4 |
| | interrupted | +8.6 | +3.7 | 0.43 (0.37, 0.49) | +4.9 |

2024 shows the same pattern (`outputs/report.txt`, `closure.csv`). Steps and Shapley values agree with analysis 27 within its intervals (C+H into EMOD′, new infections −24.3k here against −25.2k there). Shapley shares in 2020 (diagnosed never treated / on ART): into EMOD′, C 0.65 / 0.58 and H 0.27 / 0.53; into Optima′, C 0.56 / 0.37 and H 0.47 / 0.07.

## Runs

- (a) Analysis 32's own arms rerun on the new environment (`hp_v4`), sets 0, 25, 50 × 16 seeds, to 2025; compared paired by cell with analysis 32's stored runs, as analysis 31 compares (`outputs/release.txt`, `release.csv`, `release_z_by_year_*.csv`). Analysis 32's runs equal analysis 31's cell for cell, so the release is the only difference.
- (b) Analysis 27's own, C, H and C+H arms both ways on the new environment, same cells: 384 runs, 0 errors, all took off. Compensated: the same hybrids at analysis 29's fitted knobs (not refitted; the fits predate analysis 31's within-noise change), 384 runs, 0 errors.
- Store `raw_results/swaps_a33` (not committed). Optima′ runs took about 245 s each at 60 in parallel.

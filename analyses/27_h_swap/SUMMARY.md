# 27: The H step (natural history and ART biology) between EMOD′ and Optima′, both ways, with C+H — summary

*Direction 2 (into Optima′) is superseded by analysis 29's uncalibrated arm, which has Optima′'s pregnancy record and its fixes (2b4397d, 60a6a73): e.g. C first +2.0k → −1.5k, Shapley C −10.2k → −14.4k, Shapley H +39.6k → +38.8k. Direction 1 is unchanged.*

**Answer:**
- **New infections: natural history (H) has a large effect, in the same direction in both hosts.** EMOD's H gives far more infections than Optima's: −24k (−61%) when Optima's H goes into EMOD′, and +52k (+147%) when EMOD's H goes into Optima′, in 2020.
  - Each effect is 7–16 times the gap in totals between our two ends (−3.3k).
  - So the ends agree on the total only because other components, mainly each model's calibrated transmission level in T, offset H.
- **Shares: the cascade (C) still carries the split between "diagnosed, never treated" and "on ART",** in both directions and both orders (Shapley shares 0.55–0.68 and 0.32–0.56), as in analysis 24.
- **H moves the undiagnosed share away from the other model, in both directions.** EMOD's H raises it in either host. The likely reason is that EMOD's acute stage is far more infectious relative to chronic (26× against 5.6×).
- **C and H interact strongly.** Swapped together they close about the whole gap in diagnosed never treated (0.97 and 1.03). The order matters, and the interactions are large with tight intervals.

Before this, D15 was implemented (one random stream per EMOD′ module). It gives the same model in distribution. The size of H's effect on infections depends on a provisional choice of units (item 2 under Decisions).

## D15: one random stream per EMOD′ module

`EmodS`, `EmodT` and `EmodH` now each draw from their own stream (`hiv.stream(sim, inp, k)`). The shared stream is kept as `inp.shared_stream`, off by default; the identity tests switch it on.

Same 48 cells, separate against shared streams, 2000–2024 (`outputs/d15.txt`):
- Within noise year by year: PLHIV −1.8% (0/25 years p < .05), new infections −2.5% (1/25), on ART −0.1%, shares ≤ 0.2 pts.
- But z is negative in all 25 years for PLHIV, diagnosed and infections. The years are correlated within a run, so this is about one 0.8-SE draw. Noted, not chased.
- Paired, 2020: new infections −1.1k (95% CI −3.0 to +0.8).
- The shared-stream arm reproduces analysis 24's own arm exactly (48/48 cells), so D15 is the only change.
- **D15 didn't reduce noise:** the SD of the paired C-step Δ in 2020 infections is 7.9k, against 7.6k before. Pairing by cell buys almost nothing for EMOD′ (as analysis 14 found for flows).

## Runs

- **Hybrids:** own, C, H and C+H in each direction, through the runner.
  - Direction 1 is EMOD′ with Optima's pieces.
  - Direction 2 is Optima′ as modules (100k agents) with EMOD's.
- **Cells:** EMOD′ sets 0/25/50 × 16 seeds, paired.
- 384 runs, 0 errors, all took off (so the D11 conditioning changes nothing).
- **Checks:**
  - Optima′ own is identical to analysis 26's modules.
  - EMOD′ own and its C arm are within noise of analysis 24's (largest |z| 2.3).
  - Repo suite: 42 pass (one new test, `test_h_swap_hybrids`).

**Ends, 2020:**

| | New infections | Shares: undiagnosed / diagnosed never treated / on ART / interrupted | PLHIV |
|---|---|---|---|
| EMOD′ | 38.6k | 35.7 / 4.6 / 45.5 / 14.2 | 915k |
| Optima′ | 35.3k | 41.0 / 41.6 / 12.0 / 5.4 | 1,129k |
| Gap | −3.3k | +5.3 / +37.0 / −33.5 / −8.7 | |

## 2020 paired Δs

Δ with 95% CI over 48 cells; [share of the gap the step carries; 1 = closes it]. Full tables, including 2024 (same pattern), are in `outputs/report.txt` and `steps.csv`; figures in `steps_2020.png` and `steps_2024.png`.

**Direction 1: into EMOD′**

| Step | New infections | Undiagnosed | Diagnosed never treated | On ART | Interrupted |
|---|---|---|---|---|---|
| C first | +15.8k (13.5, 18.1) | +2.7 [0.51] | +17.8 [0.48] | −9.6 [0.29] | −10.9 [1.25] |
| H first | −23.6k (−25.5, −21.8) | −11.0 [−2.08] | +3.5 [0.09] | −9.0 [0.27] | +16.5 [−1.89] |
| C and H | −25.2k (−27.2, −23.1) | +6.4 [1.22] | +35.7 [0.97] | −37.2 [1.11] | −5.0 [0.57] |
| Shapley C | +7.1k | +10.1 [1.91] | +25.0 [0.68] | −18.9 [0.56] | −16.2 [1.85] |
| Shapley H | −32.3k | −3.6 [−0.69] | +10.7 [0.29] | −18.3 [0.55] | +11.2 [−1.28] |

**Direction 2: into Optima′**

| Step | New infections | Undiagnosed | Diagnosed never treated | On ART | Interrupted |
|---|---|---|---|---|---|
| C first | +2.0k (0.8, 3.1) | −8.2 [1.55] | −27.5 [0.74] | +15.6 [0.47] | +20.0 [2.29] |
| H first | +51.7k (49.6, 53.9) | +21.6 [−4.09] | −24.8 [0.67] | +7.1 [0.21] | −3.9 [−0.45] |
| C and H | +29.4k (27.9, 30.8) | +21.8 [−4.14] | −38.2 [1.03] | +13.2 [0.40] | +3.1 [0.35] |
| Shapley C | −10.2k | −4.0 [0.75] | −20.4 [0.55] | +10.9 [0.32] | +13.5 [1.55] |
| Shapley H | +39.6k | +25.8 [−4.89] | −17.7 [0.48] | +2.4 [0.07] | −10.4 [−1.19] |

Interactions (C and H − C first − H first): direction 1 −17.3k (−19.5, −15.1), direction 2 −24.3k.

## Adapters

All optional; the defaults leave both models bit-identical.

1. **Host by whose D it is** (`host_for(ctx)`):
   - `models/optima/v4/on_emod.py` (Optima's H on EMOD′'s people);
   - `models/emod/v4/on_optima.py` (EMOD's H on Optima′'s people, ages via `EmodH.age_years()`).
2. **Infectiousness when T's H is another model's: relative, not per act** (`EmodT.RELATIVE`, `OptimaT.RELATIVE`).
   - T takes H's infectiousness relative to H's own untreated chronic level, and puts it at T's own chronic level.
   - The per-act form (§2.3a) didn't take off with Optima's H on EMOD′ (33 PLHIV agents in 2000, against 8,436).
   - So H swaps the shape of infectiousness over stage and ART, not its level.
3. **Optima's T on EMOD's H:** places in care come from `cascade_stage` (care and lost count as diagnosed). CD4 bands come from EMOD's CD4 count, with no acute band.
4. **EMOD's C on Optima's H:** WHO stage 4 and first symptoms at CD4 < 200; a CD4 value fixed within the band; arms map to svl/usvl; stopping goes into lost.
5. **Seeding:**
   - EMOD's seeds start in Optima's acute band.
   - Optima's S seeds EMOD's H by CD4 band (`EmodH.seed`). Optima's 1990 care and loss go into the table cascade's record.
6. **Optima's product structure:** `rate_scale` is the survival of whichever H and D are present.
7. **Arm switching:** a no-op on EMOD's H (D14); svl ↔ usvl on Optima's.
8. **EMOD's C on 0.02-year steps:** the condensed cascade at every step (`every_step`), flows summed over nodes. Optima's people have no pregnancies, so EMOD's ANC testing and PMTCT don't happen. EMOD's PrEP acts on nothing (`ModulesHost.start_prep` is a no-op). EMOD's VMMC does act.
9. **Name clash:** EMOD's C loads its own `extract_cascade` by path.

## Decisions for Robyn

1. **Units of infectiousness (adapter 2).** This sets the size of H's effect on new infections.
   - Proposed: keep the relative form (H swaps shape, T keeps each model's calibrated level).
   - Normalising to chronic is itself a choice: normalising over an untreated course would weigh EMOD's acute peak differently.
   - With the tier-2 refit (analysis 28), the transmission scale would absorb much of the level anyway.
2. **EMOD's C on Optima's people lacks pregnancies** (adapter 8): EMOD's ANC testing and PMTCT are missing in direction 2. Accept for now, or give Optima's D pregnancies?

## Open

- **Direction 2's C step differs from analysis 24's.** As agents on the modules it gives +2.0k new infections; as compartmental rates (analysis 24) it gave −4.6k. The shares move the same way in both. Likely the missing ANC/PMTCT (decision 2) and the form; not checked.
- D15's consistent −2% lean in PLHIV and infections: probably one correlated draw, not confirmed.
- Next: the compensated versions of these steps (analysis 28's refit), then S, NT and DR.

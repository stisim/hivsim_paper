# 29: The H step (with C and C+H), both ways, uncalibrated and compensated; and the A-ii check

**Question:** analysis 27's steps between EMOD′ and Optima′ (C first, H first, C second, H second, both; interaction and two-slot Shapley values), on the code as of 3 Dec. Two changes since 27: Optima′'s pregnancy record under another model's C (A-i), and the tier-2 knobs. What does each step do to 2020 new infections and the Figure 3A shares, uncalibrated and compensated (each hybrid refitted with analysis 28's two knobs and score), and what does calibration absorb, step by step? Also: is A-ii (Optima's own C drawing its PMTCT number per pregnant woman) within noise of A-i (numpmtct's share in D) for Optima′ on its own?

## Design

- **Hybrids:** analysis 27's (`analyses/27_h_swap/run.py`'s `config`), both directions: own, C, H, C+H. EMOD′ slots D, RN, S, T, H, C; Optima′ (modules) slots D, S, T, H, C. Cells: EMOD′'s sets 0, 25, 50 × 16 seeds, paired. No burn-ins saved (as analysis 28).
- **What changed for direction 2:** EMOD's C on Optima′'s people now has pregnancies (`OptimaDR(pregnancy=True)`: ANC testing, eligibility in pregnancy, PMTCT, infant testing). Optima's numpmtct and its newborn diagnosis are off there. So direction 2's C and C+H arms differ from analysis 27's. The H arm, with Optima's own C, doesn't have the record: the record goes with whose C it is.
- **Refit:** `common/swaps/refit.py` as in analysis 28 (score b, MPHIA ±10 points; prior 0.1; up to 5 stages; 3 seeds per design point). Every hybrid is fitted per parameter-set pair: 8 hybrids, 3 pairs each (Optima′'s own, one). The endpoints' fits are the same as analysis 28's when the code is (the runner's store is shared with that worktree).
- **Knobs on a foreign H:** `beta` acts in T, as before. With the other model's H, T uses H's infectiousness relative to H's own chronic level (analysis 27, adapter 2; provisional). So beta scales T's level whatever the H.
- **A-ii:** `variants/optima_aii.py` (`components.PREGNANCY = True`). Optima′ on its own, its D with the pregnancy record, and Optima's C's PMTCT number drawn per pregnant woman (`TableCascade(pmtct=True)`, as on EMOD′). D's births read the per-woman PMTCT in place of numpmtct's share, and D still diagnoses infected newborns (`infant_dx`). It's compared to Optima′'s own uncalibrated arm, paired by cell (the same seeds; the draws differ once PMTCT starts).

## Runs

`run.py`:
1. `fit`: the refit of all 8 hybrids × pairs.
2. `runs`: both directions, uncalibrated and compensated (8 × 48 each), and A-ii (48).
3. `tables`: `outputs/cells.csv`, `steps.csv` (analysis 27's tables, per calibration), `absorbed.csv` (compensated Δ − uncalibrated Δ per step, paired by cell), `aii.csv`, `fits.csv`, `report.txt`, `steps_<year>.png`.

**Reported:** fitted knobs and fit quality per hybrid; each step's paired Δ (95% CI) and share of the gap, uncalibrated and compensated; the interaction and Shapley values; what calibration absorbs per step. Also the A-ii − A-i difference (2020, 2024) in new infections, mother-to-child infections, PLHIV and the shares. Pass: within noise, the 95% CI covering 0 or under 2%.

**Also rechecked:** analysis 27's open item, direction 2's C step, +2.0k as agents vs −4.6k compartmental (analysis 24). Pregnancies were the suspected cause.

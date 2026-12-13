# 31: EMOD′'s interventions see deaths from any cause — summary

**Answer: accepted. The change is within noise.** `EmodHost.dying` now counts deaths from any cause in the step, as every other host does. Rerunning analysis 27's `own` and `C` arms on EMOD′ (sets 0, 25, 50 × 16 seeds, to 2025), paired by cell with the runs before the change, 1 of 40 comparisons is flagged (|z| > 2 and > 1%). About 2 would be expected by chance.

- The flagged row: the "interrupted" share of new infections on EMOD′'s own model in 2024, 16.6% → 15.6% (z = −2.14). Its 2020 counterpart is −0.4 points (z = −0.9), and in the C arm the 2024 change has the other sign (+0.2 points, z = 1.3).
- New infections, HIV deaths, PLHIV and the number on ART: no |z| above 1.5 in either arm or year, all within 2.3% (largest: own 2024 new infections, +2.3%, z = 1.45).
- No cell is bit-identical. The change alters which people the cascade draws in the step, so the random streams diverge.

Since the change is within noise, EMOD′'s fidelity check against EMOD stands, and analysis 32 (run with the change) is comparable to analyses 27–29 (run without it).

## Runs

- 96 runs to 2025 (2 arms × 48 cells), store `raw_results/swaps_a31` (not committed); runs before the change are in the h-refit worktree's store (hybrids `08abe74f0eea`, `74c5122f8f4b`, commit 60a6a73).
- `python run.py compare` was run on 13 Dec (the chain had stopped after the runs): `outputs/compare.csv`, `outputs/report.txt`.

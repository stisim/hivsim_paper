# 33: Released Starsim and STIsim; the furthest hybrid both ways

Two questions.

**(a) Release check.** We moved from a dev pin (Starsim 4.0.0rc4@6c92fa7, STIsim 1.7.2@085c3f6, env `hp_rc3`) to released Starsim 4.0.1 and STIsim 2.0.0 (env `hp_v4`, e317a28). The only code changes in `models/` and `common/` are that `ss.BoolArr` takes no `result` argument. Do EMOD′ and Optima′ (as modules) give the same results within noise?

- Rerun analysis 32's `own` arms (EMOD′ and Optima′, every slot their own) on the new env: sets 0, 25, 50 × 16 seeds, to 2025, the same cells (cell seed 100·i + s).
- Compare paired by cell with analysis 32's stored own runs (`raw_results/swaps_a32` in the main checkout, old pin), as analysis 31: per output and year, the mean paired difference, its standard error and the run-to-run sd.
- Outputs: new infections, sexual transmissions, PLHIV, number on ART, HIV deaths and the four Figure 3A shares, in 2020 and 2024.
- Runs won't be bit-identical (the release changed Starsim's internals), so the question is distribution.
- **Pass** if no output has |z| > 2 and a difference over 1% of its value (shares: 1% relative, as analysis 31). If some do, look at them before (b) is read.

**(b) The furthest hybrid today.** What can be swapped between EMOD′ and Optima′ today (`docs/components.md`): the interventions (C, the cascade) and disease progression (H), both ways (analyses 27–29), and infectiousness on ART as parameters (analysis 32).

Does C+H already carry the other model's infectiousness on ART? From the code, yes, both ways:
- Sexual infectiousness on ART is read from H in both rebuilds (`EmodH.infectiousness()`, `OptimaH.infectiousness()`), and the host of a hybrid is the one of H's model (`host_for(ctx)`).
- Into EMOD′: with Optima's H, `OptimaH.txfactor` (Optima's `1 − efftxsupp`, `1 − efftxunsupp`: 0 and 0.5) applies, whatever the cascade. ART starts go through `OptimaHOnEmodHost` into svl or usvl. EMOD's campaign multipliers aren't read.
- Into Optima′: with EMOD's H, `EmodHOnOptimaHost` reads the ART tables from EmodH's own inputs (EMOD's campaign for the cell's set). So each ART start carries EMOD's multiplier (0.04 suppressive, 0.65 non-suppressive), its 183-day ramp, and the failure timer.
- So the lever comes with H, not with C. In analysis 27's terms it's inside the H step, with H alone too. Analysis 32 moved these numbers inside each model's own H, which is not the same as H's step (H also swaps the mechanism: ramp, failure, svl/usvl moves).
- Not carried: mother-to-child transmission on ART. It is in EMOD's T (`Maternal_Transmission_ART_Multiplier`) and in Optima's births (D). Neither swaps today.
- `run.py artinf` checks this on the built C+H hybrids (the multipliers they hold at the start).

So the furthest hybrid each way is C+H, analysis 27's `CH` arm. Nothing else is swappable today. What's left is the parts not yet swappable: population (D), network (RN; Optima's force of infection in T), seeding (S) and transmission (T, including each model's calibrated level).

**Runs** (`run.py runs`): analysis 27's four arms (own, C, H, C+H) in each direction, the same 48 cells, to 2025, uncalibrated, on the new env. Stored in `raw_results/swaps_a33`. The own arms are (a)'s runs. C and H are cheap to add and give the two-slot decomposition (Shapley) of C+H's step.

**Measured** (`run.py tables`, analysis 27's `tables.steps`):
- For 2020 and 2024: the gap (other model's own − this model's own; Optima′ − EMOD′ for direction 1, the reverse for 2), for new infections and each share.
- C+H − own, paired by cell, with its 95% t interval, and as a share of the gap (1 closes it).
- What remains: the other model's own − C+H (Welch 95% interval, unpaired). That's attributed to the parts not yet swappable.
- Shapley C and H, and the interaction, as analysis 27.
- The gap in new infections is small next to the steps (analysis 27), so its share is not meaningful; the Δ and what remains are.

**Then, only if (a) and (b) are done:** the compensated view as analysis 29 (each hybrid refit with the `beta` and `art_uptake` knobs). If (a) passes, analysis 29's fits can be reused, so it's 384 more runs, not a refit.

    python run.py artinf          # the ART multipliers held by each direction's C+H at the start
    python run.py runs [CORES]    # both directions' four arms, 48 cells each
    python run.py check           # (a): outputs/release.csv, release.txt
    python run.py tables          # (b): outputs/cells.csv, steps.csv, closure.csv, report.txt

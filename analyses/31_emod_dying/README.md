# 31: EMOD′'s interventions see deaths from any cause

**Change.** `EmodHost.dying` counted only HIV deaths in the step (`hiv.dead_uids`), so the shared cascade (EMOD′'s default `condensed` C, and Optima's C on EMOD′) could test, link or start ART for people who die of other causes in that step. Every other host counts all deaths. It now counts both (`ti_dead <= ti`; background deaths are requested in D's step and HIV deaths in H's, both before C). `components_reference.md` §6, problem 3.

**Check.** It changes EMOD′'s own endpoint, which matches EMOD within noise, so: does it move anything beyond noise? Rerun analysis 27's `own` and `C` arms on EMOD′ (EMOD's C and Optima's C on EMOD′'s people; sets 0, 25, 50 × 16 seeds, to 2025) with the change, paired by cell with the runs at 60a6a73 (the code before it; hybrids `08abe74f0eea` and `74c5122f8f4b` in the h-refit worktree's store). Compared: new infections, HIV deaths, PLHIV, number on ART and the Figure 3A shares in 2020 and 2024: the mean paired difference and its standard error, against the run-to-run sd.

**Accept** if no mean difference exceeds 2 standard errors or 1% of the value. Otherwise the change stays (it is the right one), but EMOD′'s fidelity check against EMOD is rerun.

    python run.py run [CORES]   # the 96 runs, store raw_results/swaps_a31
    python run.py compare       # outputs/compare.csv, outputs/report.txt

# 26: Optima′ as agent modules — summary

**Answer:** yes. Optima′ built as separate agent modules (D with R, T, H, S, C on `ModulesHost`), which talk only through the H interface it shares with EMOD′ (§2.3a), matches Optima′ declared as agents **in distribution**. The one exception is a known, deliberate difference in ordering: the cascade doesn't act on people dying in the step. When that difference is switched off (`modules_seedying`), every output is within noise. The runner's `build(D, T, H, S, C = optima)` is bit-identical to `components.make_sim()`. The modules run about twice as fast as the declared form (213 s against 449 s per run at 100,000 agents). This is step 2 of §2.3a, so the H step between EMOD′ and Optima′ (step 3) can go ahead.

## Results

64 seeds per arm; 100,000 agents in 1990; dt 0.02; 1990–2021; compared 2000–2020. The seeds are unpaired, so the comparison is a Welch test per year (`outputs/compare_100000*.txt`, `by_year_*.csv`).

**Modules against declared** (`compare_100000.txt`):
- Population, PLHIV, diagnosed, suppressed, HIV deaths and the four Figure 3A shares are within noise. Each has 0–2 of 21 years at p < 0.05, the mean differences are ≤ 0.3% (≤ 0.3 pts for the shares), and the SD ratios are 0.94–1.19.
- **On ART:** +0.13% on average, at p < 0.05 in 11 of 21 years (mean z 2.8). This is cause 2 below.
- **Sexual transmissions and new infections:** +0.7% on average (largest +3.5% in 2020), with z positive in 16 and 14 of 21 years, and p < 0.05 in only 1 and 2 years. Small, but probably not chance. It goes away with cause 2 switched off.

**Modules with the cascade seeing the dying, against declared** (`compare_100000_modules_seedying_vs_declared.txt`):
- Within noise everywhere. On ART is at p < 0.05 in 2 of 21 years, sexual transmissions in 0, and no output has a run of one sign (PLHIV has z negative in 16 of 21 years, mean z −0.8, mean −0.26%; noted, not chased).
- So cause 2 accounts for every difference in the main comparison.

**The two causes, found from the first sweep** (README addendum; pieces left out in `scratch/`):
1. **Stepping within a step.** The declared engine gives people who enter a state during a step that state's rates for the rest of the step. The first modules drew rates over whole steps, so every stay was about half a step too long, and PLHIV came out +1.1% (z 3.1).
   - **Fixed:** `OptimaH.MIDSTEP`, on by default.
   - Confirmed by `modules_wholestep` against `declared`: PLHIV +1.06%, at p < 0.05 in 20 of 21 years.
2. **The cascade and those dying in the step.** The declared engine flags deaths and departures only after the interventions, so its cascade still tests people and starts them on ART in their last step. Optima's own ODE (and the modules) apply the cascade after the step's deaths.
   - **Kept** as Optima's order (the default); `modules_seedying` is the diagnostic.
   - Effect: on ART +0.1%, sexual transmissions +0.7%.

**Against the ODE** (Optima′ with Optima's table, 2022 project; `acceptance.py`'s 2% standard):
- **Stocks** (population, PLHIV, diagnosed, on ART, suppressed): within 2% every year in both agent arms. The largest gap is diagnosed in 2000 (+1.3%).
- **Flows in 2020** are over 2% in both agent arms:
  - HIV deaths: declared +4.4%, modules +8.5% (SE about 0.9% each).
  - New infections: declared +1.5%, modules +4.9%.
  - Analysis 20 found the same thing for the declared agents. It comes from Optima's rules that drive ART to a target, which become a random walk on agents.
  - Between the two agent arms, the 2020 differences (deaths +3.9%, z 1.7; infections +3.3%, z 2.0) are borderline and shrink with cause 2 off.
- **Figure 3A shares:** within 2.8 pts in every year in both arms; the modules are closer to the ODE than the declared form in 2020 (undiagnosed −0.9 pts, diagnosed never treated +1.6 pts).

**Runner and tests:**
- The runner's build equals `components.make_sim()` exactly: 0 results differ, seed 1, 1990–1995; 3,556 sexual transmissions logged in both (`runner_identity.txt`).
- Repo suite: 41 passed (`logs/tests.log`).

## Decisions for Robyn

1. **Keep Optima's order (the cascade doesn't see the dying) as the modules' default?** Proposed: yes, since it is Optima's ODE's order.
   - Its cost is a small on-ART and transmission difference from Optima′ declared (+0.1% and +0.7%), which is not the reference.
   - The alternative is to flip the default to `seedying`, which makes the modules equal to the declared form.
2. In the write-up, the agent form of Optima′ (modules) should be compared with the ODE on stocks, and on flows up to 2019. In 2020, the target-driven ART rules make the agent flows noisy (analysis 20).

## Open

- Why 2020 flows on agents depart from the ODE by more than the agent SE, in both arms. Known since analysis 20, not explained beyond "target-driven ART on agents".
- PLHIV −0.26% (z mostly negative) in `modules_seedying` against declared: small, not chased.
- `scratch/` (diagnostic scripts and pools) and `logs/` per run are left uncommitted.

## Next

Step 3 of §2.3a: the H swap both ways between EMOD′ and Optima′ through the runner.

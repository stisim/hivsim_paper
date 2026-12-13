# 34: Optima′ with a network (level 2) — summary

**Answer: yes.** Level 2 moves Optima's mixing out of the disease into a network part (`OptimaActs`: each person's own acts, one-off contacts with a partner drawn from the partner population, by Optima's acts per year between populations and its condom use), with transmission over it (`OptimaNetT`). It reproduces level 1 (Optima's average force of infection inside T) within agent noise. So Optima′ now has a network part like the other models, and its network can be swapped.

At 100,000 agents, 40 unpaired seeds per arm, 2000–2020 (`outputs/compare_100000.txt`; Welch test per year):
- **Counts:** new infections, sexual transmissions, PLHIV, diagnosed, on ART and HIV deaths are within −0.14% to +0.12% on average, with at most 1 of 21 years at p < 0.05 each. SD ratios are 0.89–1.12.
- **Figure 3A shares:** within 0.25 points on average. In 2020: level 1 40.8 / 41.3 / 12.2 / 5.7, level 2 40.1 / 41.8 / 12.6 / 5.5 (undiagnosed / diagnosed never treated / on ART / interrupted).
- **Prevalence by group:** within 0.11 points, except MSM (below).
- **New infections in 2020:** 35,322 ± 548 against 34,948 ± 522.
- **Run time:** 322 s per run against 274 s.

At 20,000 agents, every count and share is within noise, with 0–2 of 21 years at p < 0.05 (`compare_20000.txt`).

**Expected infections on the same people.** This is the arithmetic without the noise of the dynamics: a level-2 run also computed level 1's rates on its own people each step. Over 1995–2010, level 2's expected infections are 0.995 of level 1's overall, 0.9995 for FSW, 1.002 for clients and 0.985–1.018 for the largest general-population groups.

**Two borderline items, read as noise but not settled:**
- **The on-ART share:** +0.25 points, z > 0 in 17 of 21 years, 3 years at p < 0.05. The years are correlated within a run, and the difference is smaller at 20,000 agents (+0.15).
- **MSM prevalence** (0.2% of the population, about 200 agents at 100,000):
  - At 20,000 agents: −3.7 points, all 21 years below.
  - At 100,000 agents: +0.77 points, all 21 years above, none at p < 0.05.
  - Expected MSM infections on the same people agree within 0.1–2%.
  - More seeds would settle it.

## Design

- **Acts.** For each of Optima's acts rows (regular, casual, commercial; Malawi has no injecting, which the module asserts), a person has Binomial(whole, dt/0.2) + Bernoulli(frac·dt/0.2) acts per step. Here whole + frac is Optima's acts per 0.2-year step, so Optima's step enters through the act counts while Starsim's dt stays 0.02.
  - Each act is one edge, lasting one step, from a partner drawn uniformly from the partner population (at the step's start, the person included, as in Optima's denominators) to the person. It carries the act type and the condom factor.
  - It is not a two-sided partnership network, since Optima's acts don't balance between populations.
- **Transmission.** Each act's hazard is −log(1 − q), where q is Optima's per-act probability for the pair's sexes × condom factor × the partner's infectiousness.
  - The hazard is multiplied by `alleff`, `force`, `inhomo` (from the exposed person's population prevalence) and (1 − background death).
  - The person is infected with probability 1 − exp(−Σ hazards). The source is drawn in proportion to hazard.
- **Switch.** `components.make_sim(network=True)`, or `network=True` in the runner's context. The default is level 1, unchanged (the same results hash as before).
- **Tests:** `tests/test_optima_network.py`. Acts per person-year by pair and type equal Optima's inputs; expected infections equal level 1's on the same people; with the switch off, nothing changes. Each test was checked to fail on a deliberately broken version.

**Choices (all agreed by Robyn, 13 Dec):**
1. Optima's multipliers act on each act's hazard rather than on its probability per 0.2-year step. The two agree to first order, and Optima's cap is never reached.
2. Condom use (the share of acts with a condom) sits on the network's edges; condom efficacy and the per-act probability by direction sit in T. This is the split EMOD′ and HIVsim already have (EMOD's `Condom_Transmission_Blocking_Probability`, STIsim's `eff_condom` in the disease; condom use by year on the network). Decided by Robyn 13 Dec, with choices 1 and 3. (The first runs had the efficacy on the edge; moved 13 Dec, same arithmetic, tests pass.) So in the middle step (EMOD′'s measured mixing), the network supplies acts and condom use by population pair, and T stays Optima's.
3. Act counts are independent across 0.02-year steps (the mean is exact; a second-order difference from Optima's sub-steps).

## Next

The middle step: one-off contacts with EMOD′'s measured mixing (`OptimaActs`' acts per pair replaced by counts measured on EMOD′'s network). Then the network swap through the runner, and levels 3 and 4 as sensitivity analyses.

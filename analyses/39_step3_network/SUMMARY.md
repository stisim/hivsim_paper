# 39: Step 3 of the network swap: EMOD′'s actual network in Optima′ — summary

**Answer: with C+H, compensated, EMOD′'s partnership network closes what analysis 36 left of the shares, but the refit needs Optima's per-act transmission probability (`beta`) at about 5×, and new infections then overshoot EMOD′ by about 7k.**

- **Step 2 → step 3 with C+H (C+H+N3 − C+H+N), 2020, compensated:**
  - on ART: +10.5 points (0.33 of the gap). C+H+N3 closes 1.03 of the gap; what remains falls from 9.6 points to −1.0 (−2.1, +0.1);
  - undiagnosed: −8.4. What remains falls from −8.9 to −0.6 (−1.9, +0.7);
  - interrupted and diagnosed never treated stay closed (1.07 and 1.05 of their gaps).
- **New infections overshoot:** 45.0k against EMOD′'s 38.1k (−6.9k remains; analysis 36's C+H+N left +10.3k).
- **2024 shows the same:** C+H+N3 closes 1.02 of the on-ART gap (−0.4 points remain); undiagnosed remains −1.2 (−2.6, +0.3); new infections 44.3k against 38.1k.
- **On its own,** compensated N3 moves the shares less, but toward EMOD′ where N (step 2) moved them away: on ART +3.3 (0.10 of the gap, against N's −2.2); interrupted 0.36 of its gap (N: 0.04).
- **Shapley split** of C+H+N3 − own, on ART, 2020: N3 +9.6 (0.30 of the gap), C+H +23.2 (0.73), interaction +12.6 (0.40). In analysis 36 the network's own part was +1.6 and its interaction +7.6. Partnership structure has an effect of its own, and a larger one through C+H.

**Uncalibrated, EMOD′'s network under Optima's T can't sustain Optima′'s epidemic, even less than step 2 could.**
- New infections in 2020: N3 1.0k, N 3.8k, own 35.2k. PLHIV: 0.20M, 0.46M and 1.12M.
- Two likely reasons: someone in a lasting partnership with an infected person is exposed again and again (saturation), and EMOD′'s commercial partnerships have about one act each.
- The refit needs `beta` 3.7–4.3 for N3 and 4.9–5.7 for C+H+N3, against 1.3–1.4 and 1.5–1.6 for step 2's arms. Scores are 1.8–2.4, against 4.3–5.6 for step 2's N arms.
- So, as in analysis 36, only the compensated rows support a reading of the shares.

## Design: option (a)
EMOD′'s network factory on Optima′'s people, as the runner's `N=emod` on Optima′'s D (`EmodNetworkOnOptima` in `models/emod/v4/on_optima.py`). D and R stay Optima's: Risk HIGH means Optima's FSW and Clients; LOW or MEDIUM and the node are drawn when a person is first seen. Formation rates follow EMOD's rule on Optima′'s population after a 5-year frozen warm-up, then are frozen. Optima's per-act T applies to each act (acts × per-act hazard, both ways), with its multipliers as in analysis 36. Option (b), analysis 16's RN swap, was rejected because it brings EMOD's sex work, which contradicts Optima's FSW and Clients populations.

`OptimaDR.clone` no longer copies network states (arrivals were copies of residents and inherited their donors' relationship counts).

## Checks
- **Off:** analysis 36's own and N arms, rebuilt with this code, reproduce its stored runs bit for bit (`outputs/off_check.txt`).
- **Realised partnerships against EMOD′'s own** (sets 0, 25, 50 × 4 seeds). Ratios N3 / EMOD′, conditioned on sex × age band × Risk and standardised to EMOD′'s population:

  | Type | Per person | New per person-year | Acts per partnership-year | Condom share | Duration drawn |
  |---|---|---|---|---|---|
  | Transitory | 0.95 | 1.04–1.06 | 1.01 | 0.99–1.00 | 1.00 |
  | Informal | 1.00–1.01 | 1.14–1.16 | 1.04 | 0.99–1.00 | 1.00 |
  | Marital | 0.80 (1995–2005), 0.87 (2010–20) | 1.21–1.29 | 1.02 | 0.99–1.00 | 1.01 |
  | Commercial | 0.44 | 1.21–1.23 | 2.7 | 1.00 | 1.00 |

  - What happens inside a partnership matches.
  - Marital partnerships last about 20 years and the warm-up gives 5 years of history, so they start short and the shortfall shrinks over time. A 15-year warm-up matched marital stocks better but doubled new marital partnerships at older ages, so 5 years was kept, as `EmodNetworkAt` does (analysis 12).
  - Formation is 4–29% higher, because the rates come from Optima′'s population.
  - Commercial per-person and per-partnership-year numbers differ only because of the step (EMOD′ rounds a 7-day partnership up to a month; Optima′'s step is 7.3 days). Acts per commercial partnership (about one) and new partnerships per sex worker (0.9–1.2 of EMOD′'s) match.
  - Concurrency: 8.3–8.7% against 9.7%.
- **N3's mixing against step 2's table:** FSW acts per person-year within 3%; clients about +30% (Optima has fewer clients per FSW); the general population within about ±25% (older adults lower: the marital shortfall); condom share of FSW acts 67% against 75%. So the step 2 → 3 increment is mostly partnership structure, with some change in mixing from Optima′'s population.
- **Tests:** `tests/test_step3_network.py`, each checked to fail on deliberate breaks (Risk not read from Optima's sex work; copies keeping network states; ages not reaching the network; acts ignored in T; one direction dropped). Not caught: everyone put in one node.

## Results, 2020, compensated (uncalibrated in `outputs/report.txt`)
Share = paired Δ / gap (EMOD′ − Optima′ own); remains = EMOD′ − arm.

| Quantity | own | EMOD′ | N | N3 | C+H+N | C+H+N3 | Step 2→3 alone (N3 − N) | Step 2→3 with C+H | Remains after C+H+N3 |
|---|---|---|---|---|---|---|---|---|---|
| New infections | 25.1k | 38.1k | −0.81 | −0.52 | 0.20 | 1.53 | +3.8k | +17.2k | −6.9k (−8.8, −5.0) |
| Undiagnosed | 32.0 | 34.2 | gap within noise | | | | −10.5 | −8.4 | −0.6 (−1.9, +0.7) |
| Diagnosed never treated | 45.3 | 5.0 | 0.17 | 0.10 | 0.99 | 1.05 | +3.0 | −2.4 | +2.0 (+1.6, +2.5) |
| On ART | 14.9 | 46.8 | −0.07 | 0.10 | 0.70 | 1.03 | +5.6 | +10.5 | −1.0 (−2.1, +0.1) |
| Interrupted | 7.7 | 14.0 | 0.04 | 0.36 | 1.03 | 1.07 | +2.0 | +0.2 | −0.4 (−1.2, +0.3) |

Figures: `docs/interim/figures/decomp6_network_step3_{2020,2024}.png` (`docs/interim/make_network_swap_figure.py YEAR step3`).

## Caveats
- **High `beta`:** the compensated N3 arms run at 3.7–5.7× Optima's per-act probabilities, far from Optima's published T. The closures are those of a refitted hybrid, and with C+H the refit overshoots new infections by about 7k.
- **Short start-up history:** marital partnerships are at 0.80–0.87 of EMOD′'s through 2020, and partners' HIV status is uncorrelated at the 1990 start.
- **Formation rates** are 4–29% above EMOD′'s per person.
- **Optima's FSW** are aged uniformly 15–49 and often married before entering sex work (0.43–0.46 marital partnerships per FSW, against 0.24–0.26 in EMOD′). That comes from D, not from the network.
- **EMOD's own T factors** are absent (female susceptibility by age, STI co-infection, EMOD's circumcision and PrEP), because T is Optima's.
- **Refit bounds** were widened to 1/10–10 (up to 5 stages) in this analysis only; the fit finished in 3 stages with no knob on the edge.
- **Stored runs:** run IDs hash `models/` and `common/`, so a later change there means `run.py tables` won't find `raw_results/swaps_a39`.
- **Uncalibrated N3:** its epidemic dies out in some cells by 2024, so its shares there are undefined.

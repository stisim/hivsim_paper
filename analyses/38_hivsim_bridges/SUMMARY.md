# 38: HIVsim ↔ EMOD′ bridges, every subset of D, RN, V, C — summary

**Answer:** with five bridges and two fixes at source, all 16 subsets of D, RN, V (S+T+H together) and C between HIVsim and EMOD′ build and run: 768 of 768 runs (16 hybrids × 48 cells), no errors. Analysis 16's path is reproduced step by step. Over the full lattice (Shapley, 2020, HIVsim → EMOD′), **the network (RN) carries most of the difference in the Figure 3A shares**: undiagnosed −30 points, on ART +22, interrupted +8. The cascade (C) carries undiagnosed −16 and interrupted +12. The disease (V) mostly raises new infections (+11k) and moves the shares a little (undiagnosed +6, interrupted −5). Population (D) moves no share by more than 1.3 points. HIVsim's cascade also swaps with Optima′'s both ways (64 runs, 0 errors). Uncalibrated, HIVsim's provisional set; these are differences between these builds, not the published models.

## Bridges

| Hybrid part | Bridge | Where |
|---|---|---|
| HIVsim's V on EMOD′'s network or population | `HIVOn`: sti.HIV that also transmits on `emodnet` (via STIsim's `hetero_networks`), seeded in 1985 by `components.seeding_for()` (starting prevalence by StructuredSexual group, or by EMOD Risk × sex on EMOD′'s network, analysis 21's `RISK_PREV`); condoms on the network added as sti.Sim adds them when D's sim is ss.Sim | `models/hivsim/bridges.py` |
| HIVsim's V on EMOD′'s population | `PrenatalAtBirth`: EMOD′'s population has no unborn agents, so the pregnancy's exposure is given at birth, mother → newborn for one step, weighted by 280 days of gestation, at the mother's infectiousness then, × (1 − PMTCT efficacy) if she is on ART | same |
| Host of HIVsim's V on another D or RN | `StisimHostOn`: pregnancy from ss.Pregnancy or EMOD′'s demography; debut and risk from StructuredSexual or EMOD′'s network and Risk; `switch_arm` through sti.ART | same |
| HIVsim's C on EMOD′'s (or Optima′'s) V or D | `HostCare`: HIVsim's care as one intervention on any `CascadeHost` (general and low-CD4 testing, ANC testing, ART to Malawi's numbers on ART, suppression by adherence, VMMC to coverage by age; numbers at D's people per agent) | `models/hivsim/care_on_host.py` |
| EMOD′'s V on HIVsim's network on EMOD′'s population | `EmodRiskOnSti`; `EmodHostOnSti` also on EMOD′'s pregnancy; EMOD′'s `host_for()` gives it whenever D or RN is HIVsim's | `models/emod/v4/adapters.py`, `components.py` |

**Fixed at source:** `EmodNetwork`'s record `self.ends` shadowed `ss.Network.ends()`, so no Starsim disease could transmit on EMOD′'s network; renamed `ended` (analysis 02's reader updated). `common/outputs.py` now counts `emodnet` as a sexual route. The prenatal network moved from HIVsim's N to its V (MTCT is the disease's); for HIVsim itself the modules and order are unchanged.

**Checks:** identity tests 17/17 (`tests/test_components.py`); trivial swap (`tests/test_bridges.py`) equals HIVsim exactly and a bridged variant differs, so the test catches a leaking bridge; HIVsim's care on EMOD′ meets the numbers on ART in 2004 (±2%); prenatal infections occur on EMOD′'s population. `HostCare` against STIsim's own modules on HIVsim (`outputs/carecheck.csv`, 32 seeds each): all quantities in 2010, 2020, 2024 within |z| < 1.5.

## Results (2020; 48 cells: EMOD′ sets 0, 25, 50 × 16 seeds; uncalibrated)

Take-off (prevalence ≥ 0.5% in 2020): 48/48 everywhere except HHEE, HHEH (39) and HEEE, HEEH (41): EMOD′'s V on HIVsim's population, as in analysis 16.

Means (D, RN, V, C; H = HIVsim, E = EMOD′; shares of sexual transmissions, %):

| Hybrid | New inf. | PLHIV | On ART | Undiagnosed | Dx never treated | On ART | Interrupted |
|---|---|---|---|---|---|---|---|
| HHHH | 24.7k | 999k | 829k | 72.8 | 0.0 | 26.8 | 0.4 |
| HHHE | 32.2k | 1,030k | 814k | 45.4 | 5.7 | 34.7 | 14.2 |
| HHEH | 44.2k | 859k | 692k | 74.5 | 0.1 | 23.2 | 2.2 |
| HHEE | 51.9k | 909k | 678k | 64.6 | 4.9 | 25.2 | 5.3 |
| HEHH | 33.5k | 1,109k | 828k | 45.8 | 0.1 | 39.5 | 14.6 |
| HEHE | 35.7k | 1,152k | 932k | 24.3 | 4.9 | 47.7 | 23.1 |
| HEEH | 17.0k | 488k | 430k | 41.4 | 0.0 | 58.0 | 0.6 |
| HEEE | 23.9k | 530k | 421k | 34.9 | 5.1 | 47.5 | 12.5 |
| EHHH | 22.5k | 912k | 782k | 73.9 | 0.0 | 26.1 | 0.0 |
| EHHE | 28.4k | 950k | 763k | 50.8 | 5.4 | 31.7 | 12.1 |
| EHEH | 52.9k | 1,094k | 877k | 75.7 | 0.2 | 20.5 | 3.6 |
| EHEE | 61.9k | 1,166k | 772k | 73.4 | 5.4 | 18.5 | 2.7 |
| EEHH | 25.3k | 1,000k | 813k | 48.3 | 0.0 | 48.0 | 3.7 |
| EEHE | 32.8k | 1,061k | 865k | 24.5 | 6.6 | 47.3 | 21.6 |
| EEEH | 28.8k | 845k | 754k | 41.9 | 0.0 | 57.9 | 0.2 |
| EEEE | 38.1k | 915k | 731k | 34.2 | 5.0 | 46.8 | 14.0 |

Shapley values, HIVsim → EMOD′, 2020 (paired by cell, 95% t; sum to EEEE − HHHH; `outputs/shapley.csv`). New infections use all 48 cells; the shares use the 35 cells where every one of the 16 hybrids has a share (in the other 13, at least one hybrid's epidemic didn't take off):

| | D | RN | V | C |
|---|---|---|---|---|
| New infections | +4.3k (1.9, 6.7) | −9.4k (−11.5, −7.4) | +11.1k (8.2, 14.0) | +7.5k (6.5, 8.5) |
| Undiagnosed | +1.3 (−0.1, 2.7) | **−30.4** (−31.8, −28.9) | +6.3 (5.0, 7.6) | **−16.2** (−17.9, −14.6) |
| Diagnosed, never treated | +0.2 (ns) | −0.1 (ns) | −0.5 (−0.7, −0.2) | +5.3 (4.8, 5.8) |
| On ART | −0.2 (ns) | **+22.4** (21.0, 23.9) | −1.0 (ns) | −0.7 (ns) |
| Interrupted | −1.2 (−2.2, −0.3) | +8.0 (6.3, 9.7) | −4.9 (−5.6, −4.2) | **+11.6** (10.7, 12.4) |

2024 shows the same pattern (`outputs/report.txt`).

**Reading (descriptive):**
- Analysis 16's path is reproduced (steps here vs analysis 16: C undiagnosed −27 [−29], V +19 [+22], RN −30 [−28], D within 1.5 [2.3]). On that path V and RN largely cancel; over every order, the network carries the on-ART share almost alone.
- The network decides whom transmissions come from: with HIVsim's V and C, swapping only the network (HHHH → HEHH) moves undiagnosed 72.8 → 45.8 and on ART 26.8 → 39.5.
- HIVsim's "interrupted ≈ 0" is not structural: its own care on EMOD′'s network (HEHH) gives 14.6% interrupted, because more people are diagnosed than Malawi's number on ART can hold. In HIVsim itself the diagnosed pool is close to the target (analysis 13's observation).
- D is nearly neutral for the shares (|Shapley| ≤ 1.3) but adds +4.3k new infections.
- Interactions are large in places: EMOD′'s V on HIVsim's population and network (HHEE) has 51.9k new infections, more than either end.

## HIVsim ↔ Optima′ (cascade both ways)

4 arms × 16 seeds (both models' own sets), 64 runs, 0 errors, all took off (`outputs/report_optima.txt`, `cells_optima.csv`). 2020 means (new infections; undiagnosed / dx never treated / on ART / interrupted %):
- HHHH 25.5k; 73.9 / 0.0 / 25.8 / 0.2.
- HHHO (Optima′'s care in HIVsim) 66.8k; 40.1 / 42.3 / 15.3 / 2.3.
- OOOO 34.8k; 40.2 / 42.6 / 11.8 / 5.4.
- OOOH (HIVsim's care in Optima′) 11.3k; 81.9 / 0.1 / 17.0 / 1.0.

The cascade swap moves undiagnosed and diagnosed-never-treated by the whole gap both ways (HHHO − HHHH undiagnosed −33.8 of a −33.8 gap, diagnosed-never-treated +42.3 of +42.6; OOOH − OOOO +41.7 and −42.6). On ART moves −10.5 of −14.0 and +5.2 of +14.0. Optima′'s care in HIVsim also nearly triples new infections (+41k) and raises PLHIV to 1.44M. Not yet in the swap explorer.

## Upstream (STIsim), proposals only

No bridge needs an upstream change or downstream knob (`HIVOn` uses `hetero_networks`, sti.HIV's extension point). Candidates:
- sti.HIV gives a beta only to networks in `hetero_networks`; any other ss.SexualNet silently gets beta 0. Default to every sexual network, or raise.
- `init_prev_by_group` reads `sim.networks.structuredsexual` by name and seeds only at the start; take a network name and allow a seeding year.
- sti.ART applies PMTCT only with `sim.people.pregnancy` (ss.Pregnancy); with other demography it silently doesn't.
- "ART intervention added without an HIV testing intervention" fires whenever the host's cascade does the testing.

## Caveats

- Tier 1 (no refit); HIVsim's set is provisional (testing from 2004, fitted without on-ART mortality).
- HIVsim's V on EMOD′'s network uses analysis 21's `RISK_PREV` and starts in 1985, not at EMOD′'s 1960.5.
- `PrenatalAtBirth` gives the pregnancy's exposure at birth, at the mother's ART state then.
- `HostCare` reproduces HIVsim's care in distribution, not draw for draw; on EmodHost an arm can't change on ART, so the suppression share is set at each start.

Stores (not committed): `raw_results/swaps_a38` (768 runs, 5,342 s on 16 cores) and `raw_results/swaps_a38_optima` (64 runs, 430 s).

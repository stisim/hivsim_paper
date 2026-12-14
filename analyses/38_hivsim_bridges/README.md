# 38: HIVsim ↔ EMOD′ bridges, every subset of D, RN, V, C

Analysis 16 ran one path, HIVsim → EMOD′ in the order C, V, RN, D. A quick test of all 16 subsets of D, RN, V, C showed that every hybrid off that path failed for lack of a bridge:
- HIVsim's cascade on EMOD′'s disease: STIsim's testing, ART and VMMC act on `sti.HIV` directly.
- HIVsim's disease on EMOD′'s network: `sti.HIV` seeds by `init_prev_by_group`, which needs StructuredSexual's risk groups when the disease initializes; and it transmits only on networks it knows by name.
- HIVsim's disease on EMOD′'s population: no `ss.Pregnancy`, so no prenatal network for mother-to-child transmission, and EMOD′'s population starts in 1960.5, not 1985.
- EMOD′'s disease on HIVsim's network with EMOD′'s population (`make_H` raised).

**Question.** With the bridges built, do all 16 hybrids run, and what does each slot carry (Shapley over the lattice) for new infections and the Figure 3A shares, uncalibrated?

**Bridges** (fixing at source where the fault was a model's, otherwise in the slot factories):
- `models/hivsim/bridges.py`: `HIVOn` (sti.HIV on other networks, seeded in 1985 by `components.seeding_for()`'s rule), `PrenatalAtBirth` (transmission in pregnancy, given at birth on a population with no unborn agents), `StisimHostOn` (the host on other D or RN).
- `models/hivsim/care_on_host.py`: `HostCare`, HIVsim's own care (testing, ANC, ART to Malawi's numbers with STIsim's priority and time on ART, suppression share, VMMC) acting through any `CascadeHost`. Used whenever HIVsim's C is on another model's V or D. Checked against STIsim's modules on HIVsim (`run.py carecheck`).
- `models/emod/v4/adapters.py`: `EmodRiskOnSti` (EMOD's Risk and STI flag from StructuredSexual on EMOD′'s own population); `EmodHostOnSti` on EMOD′'s population too.
- Fixes at source: `EmodNetwork`'s record of ended relationships was called `ends`, shadowing `ss.Network.ends()`, which Starsim's transmission calls, so no Starsim disease could transmit on it (now `ended`); `common/outputs.py` counts transmissions on `emodnet` as sexual; EMOD′'s `host_for()` gives `EmodHostOnSti` on HIVsim's D or RN (the runner's outputs and other models' cascades use it); the prenatal network moved from HIVsim's N to its V (MTCT is the disease's, decision 4; same modules in the same order for HIVsim itself).

**Runs** (`run.py runs`): the 16 hybrids, EMOD′ sets 0, 25, 50 × 16 seeds (48 cells, as analysis 33), HIVsim's one provisional set, to 2025, uncalibrated, Starsim 4.0.1 / STIsim 2.0.0. Store `raw_results/swaps_a38` (main checkout). Pilot first (`run.py pilot`, 2 cells).

**Measured** (`run.py tables`): per-cell table in the swap explorer's format (`outputs/cells.csv`, 2010, 2020, 2024), take-off, means, and Shapley values of D, RN, V, C (HIVsim → EMOD′) in 2020 and 2024 for new infections and the four shares, paired by cell.

    python run.py carecheck [CORES] [SEEDS]
    python run.py pilot [CORES]
    python run.py runs [CORES]
    python run.py tables [pilot]
    python probe.py [STOP] [HYBRIDS]     # each subset built and run once (seed 1)

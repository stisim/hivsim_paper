# 39: Step 3 of the network swap: EMOD′'s actual network in Optima′

**Question:** analysis 36 swapped EMOD′'s *mixing* into Optima′ (step 2: EMOD′'s acts and condom use between each pair of Optima's populations, as one-off contacts). With C+H, compensated, that closed 0.70 of the on-ART gap in 2020; about 10 points of on ART and undiagnosed and about 10k new infections remained, for partnership structure (concurrency, lasting partnerships, regional clustering), seeding, transmission and population. Step 3 puts EMOD′'s actual partnership network into Optima′. **What does partnership structure add beyond mixing (step 2 → step 3), and how much of the gap does C+H+N close with it?**

## Design: which option

EMOD′'s network needs EMOD's attributes on each person: an age, a sex, a Risk (LOW, MEDIUM, HIGH), a node (region), and a debut age. Optima′'s people have an age (fixed within their population's 5-year band), a sex and a population (39: FSW, clients, MSM, and everyone else by sex and age band).

- **(a) EMOD′'s network factory on Optima′'s people, with an adapter for EMOD's risk attributes.** D stays Optima′'s, and with it R: on Optima's paths population and risk are one step (`docs/swap_design.md` §1.4), so who sells or buys sex is who is in Optima's FSW and Clients populations.
- **(b) The RN swap as the runner already does it** (analysis 16's RN step: `EmodRiskAt` + `EmodNetworkAt`). This brings EMOD's R too: EMOD's sex work (who becomes a sex worker at debut, when, for how long). On Optima's D, a person would then be a sex worker by EMOD's Risk while Optima's T (force, inhomo by population), Optima's C (testing by population) and the outputs read Optima's FSW and Clients populations, and the two would disagree. Undoing that means replacing Optima's populations, which is a D swap.

**Chosen: (a).** It changes only the network. Implemented as the runner's slot `N` from EMOD′ on Optima′'s D (`N=emod`): EMOD′'s `make_N`, on Optima′'s D, gives `on_optima.EmodNetworkOnOptima`, EMOD's `EmodNetwork` with:
- **Risk** from Optima's population each step: HIGH while in FSW or Clients; otherwise each person's own LOW or MEDIUM, drawn when first seen with EMOD's probability by node (`p_low`), and MEDIUM after leaving sex work (as EMOD's dropout sets it). EMOD's flags and maxima are redrawn when Risk changes, as in EMOD.
- **Node:** drawn when first seen from EMOD's initial population shares by node (Optima's births have no mothers; arrivals by population forcing are copies of residents of the same population, but not of their partnerships).
- **Debut:** EMOD's (drawn by the network, as in EMOD; a person is eligible once their age passes it).
- **Ages:** Optima′'s (fixed within the band; they move up a band at Optima's ageing rate).
- **Formation rates:** set by EMOD's rule (the burn-in's flow control) from Optima′'s population at the start, in a 5-year warm-up with time frozen (as `EmodNetworkAt` does on HIVsim's D, analysis 12), then frozen, as EMOD freezes them after its burn-in. The commercial rates come from Optima's 1990 FSW and clients (Optima's sex workers are the ones there are), not from EMOD's 1975.

**What moves with the network** (all of EMOD′'s network part): who is partnered and with whom (EMOD's pair formation by age table, Risk assortativity, within node), partnership types and durations, concurrency (extra-relational flags and maxima by Risk), debut, coital acts per partnership-step (EMOD's rate × dilution, first act forced), and condom use per act (EMOD's sigmoid by type and node, on the edge). Each act is one exposure.

**What stays Optima′'s:** D (people, ages, populations including sex work, births, deaths, forcing), S, H, C, and T: per-act probability by the sexes × (1 − condom use × Optima's condom efficacy) × the source's infectiousness, for each act (hazard per partnership-step = acts × the per-act hazard, i.e. 1 − (1 − q)^acts), with Optima's multipliers (`alleff`, `force`, `inhomo` from the exposed person's population prevalence, background survival) on the exposed person's hazard, exactly as in analysis 36 (step 2). Transmission runs both ways along each partnership (EMOD's edges are shared by the two partners, unlike level 2's one-way acts).

**Not moving, and stated as such:** EMOD's T factors (female susceptibility by age, STI co-infection, circumcision as EMOD's, PrEP) stay out: T is Optima's.

**Code** (fix at source; off by default; the results hash unchanged when off):
- `models/emod/v4/on_optima.py`: `EmodNetworkOnOptima`. `models/emod/v4/components.py` `make_N`: on Optima′'s D, that network.
- `models/optima/v4/acts.py` `OptimaNetT`: reads any network: two-way edges both ways, and `acts` per edge where the edges have them.
- `models/optima/v4/components.py`: another model's N implies level 2's T, over that network.
- `models/optima/v4/modules.py` `OptimaDR.clone`: arrivals don't copy the donors' network states (relationship counts, queue entries, flags), only what belongs to the person.

## Checks

1. Off: level 1 and level 2 (Optima's mixing and EMOD′'s measured mixing) results unchanged (results hash; stored analysis 36 runs reproduced bit for bit for own and N in a cell).
2. **Realised partnership statistics against EMOD′'s own** (`tests/test_step3_network.py`): EMOD′'s network on Optima′'s population and EMOD′'s own run, by type, in the same years: partnerships per person by sex, age band and Risk; new partnerships per person-year; durations at formation; coital acts per partnership-year; concurrency; condom share of acts. These depend on the population only through what they are conditioned on, so they should match within tolerance. The test is checked to fail on deliberately broken versions.
3. T over EMOD′'s network: the expected infections in a step equal Σ acts × per-act hazard over both directions (a test with a constructed network), and fail when acts are ignored or one direction is dropped.

## Arms

Optima′ on level 2, analysis 36's cells (EMOD′ sets 0, 25, 50 × 16 seeds), 100,000 agents, 1990–2025:
- `N3`: EMOD′'s network (`N=emod`).
- `CHN3`: EMOD′'s C, H and network.
- From analysis 36, paired by cell (same seeds; their runs reproduce with this code, check 1): `own`, `N` (step 2), `CH`, `CHN`, and EMOD′'s own runs.

Uncalibrated and compensated (each new arm refitted by pair on `beta` and `art_uptake`, as analysis 36; analysis 36's fits for its arms).

**Reported**, 2020 and 2024: new infections and the four Figure 3A shares; each arm's share of the gap; the **step 2 → step 3 increment** (N3 − N and CHN3 − CHN, paired by cell); what remains (EMOD′ − CHN3); the 2×2 Shapley split of CHN3 − own into N3 and C+H.

**Expectations, written before the runs.** Partnerships concentrate exposure: someone with an infected long-term partner is exposed again and again (saturation), so for the same acts fewer infections than one-off contacts, and transmission tilts to new and recent infections (acute and undiagnosed sources) through concurrency and turnover. EMOD′'s sex work in Optima's FSW and clients: Optima's FSW are fewer per client than EMOD's, so per FSW more commercial partnerships than EMOD's own. Regional clustering slows spread between nodes. If saturation dominates, uncalibrated N3 has fewer infections than N, and refitting needs a larger `beta`; the undiagnosed share should rise relative to N.

    python run.py smoke ARM STOP       # one arm in cell p0_s1
    python run.py check_off            # off: own and N in a cell reproduce analysis 36's stored runs
    python run.py stats CORES          # realised partnership statistics, EMOD′'s network on Optima′ against EMOD′'s own
    python run.py runs CORES [SEEDS]   # N3 and CHN3, uncalibrated (raw_results/swaps_a39)
    python run.py refit CORES          # refit by pair: outputs/fits.json
    python run.py comp CORES           # compensated
    python run.py tables               # outputs/cells.csv, closure.csv, increment.csv, shapley.csv, report.txt

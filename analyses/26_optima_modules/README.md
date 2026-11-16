# 26: Optima′ as agent modules

**Question:** can Optima′ be rebuilt as separate agent modules, so that its natural history (H), transmission (T), demography and populations (D with R) and seeding (S) can each be swapped for another model's, and does it then still behave as Optima′? This is step 2 of `docs/swap_design.md` §2.3a: the Optima end of the H step, and of the NT and DR steps after it.

**What's built** (`models/optima/v4/modules.py`; factories in `components.py`):
- **D (with R)**, `OptimaDR`: each agent's Optima population (`people.optima_pop`), with its sex and an age in its band; background death; births with mother-to-child transmission and PMTCT (Optima's births have no mothers, so they read the mothers' places in care by population); population forcing (`ForcePopsize` on agents: departures, and arrivals that are copies of residents of the population and class); ageing and risk transfers.
- **T**, `OptimaT`: Optima's force of infection by population pair (regular, casual and commercial acts, `force`, `inhomo`, condoms, circumcision, PrEP), from the infectiousness of the infected agents of each population, read only through H's `infectiousness()` and the host's place in care (for `effdx`). No network (D12). Sources drawn from the parts of the force, as `host.OptimaTracker` drew them.
- **H**, `OptimaH`: a CD4 band per infected agent, Optima's progression, HIV death by band (before other moves), ART's effects on `svl`/`usvl` at the band (recovery, progression; failure and regain are the table's rows, through `switch_arm`, as in Optima′ declared with the table), and `infectiousness()`.
- **S**, `OptimaS`: Optima's state in 1990, by population, exactly (as the declared engine places it).
- **C**: as now, `TableCascade` with Optima's table, on the modules' host (`ModulesHost`).
- They talk only through the H interface (§2.3a) and the host: T → H `infect`; H → T `infectiousness`; C → H `start_art`/`stop_art` (and `switch_arm`); H → D deaths. Where Optima's product structure (death first, then other moves among survivors) needs another module's death chance, it is read through `hiv_survival()` (H) and `bg_survival()` (D), defaulting to 1 for another model's.

**Ends compared** (env `hp_rc3`, Starsim `/tmp/ss-nov16`, STIsim `/tmp/sti-pr`; dt 0.02, 1990–2021; 100,000 agents in 1990, as analyses 20–24):
1. **Declared:** Optima′ declared as agents with Optima's table, `agents.make_sim(cascade=P)` with `TableCascade(P, OptimaHost)` and `OptimaTracker` (analysis 24's `optima` arm).
2. **Modules:** `components.make_sim()`, which is the runner's `build()` with every slot Optima′'s.
3. **ODE:** `optima_prime.make_sim(cascade=P)`, the 2022 project (analysis 23: equal to Optima′'s own cascade to rounding).

**Checks:**
1. **Arithmetic** (`tests/test_optima_modules.py`): on the same people, the modules' force of infection, births (with MTCT and PMTCT) and population forcing equal `optima_prime.Transmission`'s, `Births`' and `agents.ForcePopsize`'s to rounding.
2. **In distribution** (the point; `run.py sweep`, `run.py tables`): 64 seeds per arm. Each year 2000–2020 (and 1990–1999 shown): population, PLHIV, diagnosed, on ART, suppressed (stocks at the end of the year); new infections, sexual transmissions, HIV deaths (each year); PLHIV by place in care × CD4 band; and the Figure 3A shares (D8) of sexual transmissions by the source's status. Per year: the difference of means with its Welch SE, z and p, and the ratio of SDs with an F test. The seeds aren't paired (the draws differ), so this is an unpaired comparison. Bit-identity isn't expected. Pass: about 5% of years at p < 0.05 for each output, no output with a run of systematic z of one sign beyond what the year-to-year correlation explains, SDs alike. A difference beyond noise is a finding to explain or fix, not to tune away.
3. **ODE:** both agent arms against the ODE, to `acceptance.py`'s 2% standard, where the agent noise allows (analysis 20 found the declared agents within 0.65% on means at 100k, with gaps up to 4.6–6.5% in 2020 flows from Optima's target-driven ART rules).
4. **Runner:** `build(D, T, H, S, C = optima)` equals `components.make_sim()` exactly (`run.py runner`, and a test).
5. **Unchanged:** the repo suite (`tests/`, `common/swaps/tests`, `models/emod/v4/test_adapters.py`), with analysis 24's C-only hybrid unchanged in behaviour (`make_C` now also takes H's model's host).

**Expected differences** (by construction, small): the declared engine draws each agent's demographic, transmission and natural-history moves in one competing draw a step; the modules draw D's, then T's, then H's, each among those still there, which differs by order dt² per step (well under 0.5% of any rate at dt 0.02). Arrivals under the forcing copy a resident's whole state (including treatment history), where the declared engine's arrivals are new agents in a state; this can only move the Figure 3A split between "diagnosed, never treated" and "interrupted", by at most the arrivals into lost (a few hundred people over 1990–2020 in the ODE).

## Addendum (before the reruns): EMOD′'s interface, and two differences found

**EMOD′'s split landed on main** (3604f91, `models/emod/v4/hiv.py`). Optima's modules now take its interface, so they swap with `EmodS`, `EmodT` and `EmodH`:
- H is `hiv`, with `infect(uids, source, route, fast_forward)`, `infected`, `on_art()`, per-act `infectiousness()`, `go_on_art`/`go_off_art`, and `new_uids`, `sexual` and `n_new` published in `step()`.
- Optima's T finds H by name, reads its `infected`, and infects in `step()` after the cascade (as `EmodT`), with each source.
- The runner's slot order is now D, S, T, H, C.

**First sweep (64 seeds each): PLHIV +1.1% (mean z 3.1 over 2000–2020), on ART +0.3% (z 3.8, SD ratio 0.81).** Leaving pieces out (`scratch/`, not committed) found two causes:
1. **How the declared engine steps.** By default (`ss.solvers.abm`, not `step='wholestep'`), someone who enters a state during a step faces its rates for the rest of that step. The modules, as code, drew rates over whole steps for those in a band at the step's start, so every stay was about half a step longer. Acute exits per agent-step were 0.0559 against 0.0573, and this was the only piece that differed with the cascade off. **Fix:** `OptimaH` gives entrants the rest of the step (`OptimaH.MIDSTEP`, on by default):
   - those who move band draw again, over half a step;
   - those new in the step (infected at birth, or arrived) draw over half a step;
   - those infected after the draw (T's exposure) draw over one and a half steps at the next.
2. **What the cascade sees of those dying in the step.** The declared engine flags its deaths (HIV, background) and departures only after the interventions. So `TableCascade` on `OptimaHost` counts them, tests them and starts them on ART in their last step. On the modules (`ModulesHost.dying()`) it doesn't, as in Optima's own ODE, whose cascade rules act on the compartments after the step's deaths. **Kept** as the modules have it, being Optima's order, and shown by a diagnostic.

**Reruns** (64 seeds each): `modules` with fix 1, and three checks:
- **`modules` against `declared`** (the main comparison): expected equal, except on ART (cause 2).
- **`declared_wholestep`** (the declared engine with `step='wholestep'`) against **`modules_wholestep`** (`MIDSTEP = False`; seed 1 checked bit-identical to the first sweep's modules): expected equal, except on ART (cause 2).
- **`modules_seedying`** (the modules with the cascade seeing the dying, as the declared engine's interventions do) against `declared`: expected equal in everything.

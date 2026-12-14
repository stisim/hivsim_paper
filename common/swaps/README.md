# Swap runner

Builds hybrids from each model's slot factories, runs them in cells in a process pool, stores one table per run with a manifest, and skips runs already stored (`docs/swap_design.md` 2.4, 3 and 4).

## Slot factories (what a model provides)

One file per model, by default `models/emod/v4/components.py` and `models/hivsim/components.py` (`runner.MODELS`; a config's `models:` overrides them). Its folder goes on `sys.path`, so it can import its model's modules flat.

```python
HOST = EmodHost          # the CascadeHost (with cascade_stage()) for when this model's V is in the hybrid; None if none
SCALE = 100              # people per agent, for counts (optional; default sim.pop_scale)
SIM = sti.Sim            # the sim class when this model's D is in the hybrid (optional; default ss.Sim)

def pars(pid): ...       # parameter set `pid`: whatever this model's factories read

def make_D(pars, ctx):   # one per slot the model fills: D, RN, V, C (and later R, N, T, H, S, M)
    return dict(n_agents=..., start=1960.5, dt=1/12, demographics=[EmodDemography(pars)])
```

A factory returns `ss.Sim` keywords. The runner calls factories in the canonical slot order (D, R, N, RN, V, S, T, H, C, M; S before T and H, since diseases step in the order given and seeding comes first) and joins the module lists (`demographics`, `networks`, `diseases`, `interventions`, `connectors`, `analyzers`) in that order. Any other keyword (`n_agents`, `start`, `dt`, `total_pop`, ...) can be set by more than one slot only if they agree. It then sets `rand_seed` to the cell's seed and `stop` to the config's, and adds `common.outputs.Outputs(HOST of V's model)` as the last analyzer.

`ctx` has `choice` ({slot: model}), `models` ({model: its factory module}), `pars` ({model: its parameter set for the cell}), `seed`, `stop`, `cell` and `knobs` (tier 2, below). A factory that has to fit another model's slot reads `ctx.choice` and does so itself. For example, EMOD's C runs the condensed cascade on `ctx.models[ctx.choice['V']].HOST`. When every slot comes from one model, nothing foreign is inserted. So identity holds by construction if the model's own `make_sim` is `build({slot: model, ...})` or calls the same factories in the same order.

For STIsim's HIV, `Outputs` reads sources from Starsim's infection log, so HIVsim's V factory should add `ss.infection_log()` to `analyzers`. It doesn't change the run.

`tests/emod_standin.py` is EMOD′'s factories as `harness.make_sim(cascade=True, condensed=True)` builds it. The tests use it until `models/emod/v4/components.py` exists, and then use that file.

## Configuration

A dict (or YAML read into one):

```python
config = {
    'from': 'hivsim', 'to': 'emod',
    'slots': ['C', 'V', 'RN', 'D'],   # sequential path: swapped from `from` to `to` in this order (5 hybrids)
    'lattice': False,                 # True: every subset (2^n hybrids, for Shapley)
    # or 'hybrids': [{'D': 'emod', 'RN': 'emod', 'V': 'emod', 'C': 'emod'}, ...] given outright
    'pairs': {'hivsim': [...], 'emod': [0, 25, 50]},  # one parameter-set ID per model per pair, paired 1:1
    'seeds': 3,                       # seeds per pair; cell `p{i}_s{s}` has seed 100*i + s, shared by every hybrid
    'stop': 2025,
    'models': {},                     # optional {model: factory file}, relative to the repo
}
```

Hybrids are named as in 2.4: `D=hivsim,RN=hivsim,V=emod,C=emod` (slots in canonical order).

## Running

```python
from common import swaps
swaps.run(config, cores=150)          # into raw_results/swaps/; returns this call's manifest rows
df = swaps.load(config)               # stored yearly tables of the config's hybrids, with name, slots, cell, pair, seed
sim = swaps.build(choice, swaps.cells(config)[0], config).run()   # one hybrid by hand
swaps.differences(sim_a, sim_b)       # [] if every result (and analyzer df/strata) is identical
```

For long runs, detach: `setsid nohup python run.py > log 2>&1 < /dev/null & disown`. Each worker uses one Numba thread (`NUMBA_NUM_THREADS=1`, set when the runner is imported).

## Store

Under `raw_results/swaps/` (gitignored):
- `<hybrid id>/hybrid.json`: the choice, stop, model files, code version and pins, the knobs, and for a compensated hybrid its fit.
- `<hybrid id>/<cell>.csv.gz`: one row per year, from `common.outputs.yearly()`. Runs without `Outputs` store `sim.to_df()` instead. This file is written last, and its existence marks the run done.
- `<hybrid id>/<cell>.targets.json`: `{tid: value}` for `common/targets.csv` (`common.outputs.measure()`); NaN outside the run.
- `manifest.csv`: one row per finished run: hybrid id, name, cell, pids, seed, commit, dirty, Starsim and STIsim pins, the knobs (`beta`, `art_uptake`), seconds, and error (empty if it ran). A run that failed has a row but no table, so the next call runs it again.
- `refit/<hybrid id>.json`: the hybrid's knob fits (below), by the parameter sets of its models; the ID is the hybrid's at the fit's stop, without knobs.

The hybrid ID hashes the choice, the stop year, the model files, the git tree IDs of `models/` and `common/` (plus a hash of their uncommitted changes), the Starsim and STIsim versions and commits, and the knobs unless they are all 1 (so uncompensated IDs are as before tier 2). So a hybrid is rerun when the code it runs changes, but not for commits elsewhere (docs, analyses). The commit is recorded in the manifest.

## Knobs and the compensated refit (tier 2, `docs/swap_design.md` §3)

Two knobs (`common/knobs.py`), `beta` (transmission scale) and `art_uptake` (the rates into ART), reach every factory as `ctx.knobs` (`build(..., knobs=)`; all 1 by default, which changes nothing: the identity tests are unchanged). A run's knobs come from `config['knobs'][hybrid name][pair]` (`runner.knobs_of`), or from explicit runs `(choice, cell, knobs)` (`run(config, runs=)`, `load(config, runs=)`; `plan(config)` lists a config's). Each model applies them in the slot that owns them in the hybrid:

| Knob | EMOD′ (`models/emod/v4`) | Optima′ (`models/optima/v4`) | HIVsim (`models/hivsim`) |
|---|---|---|---|
| `beta` | T: `EmodT(beta=)` × per-act probability of sexual transmission (also `EmodTOnSti`) | T: `OptimaT(beta=)` × Optima's per-act probabilities. ODE and declared agents (`optima_prime.make_sim(knobs=)`, `agents.make_sim(knobs=)`): `with_knobs()`, `transmfi`/`transmfr`/`transmmi`/`transmmr` × beta | V (`make_H`): `sti.HIV`'s `beta_m2f` × beta |
| `art_uptake` | C: the condensed table's rates into ART (`common.cascade.params.UPTAKE`: HCT, symptomatic presentation, linkage to ART once staged, immediate ART); other cascades raise | C: Optima's table's testing rates (`hivtest`, `aidstest`; its number on ART is a target). ODE and declared agents with Optima's own cascade: `hivtest`, `aidstest` in the inputs; with a table, as the table's | C: own cascade (numbers on ART as targets), the hazard of general and low-CD4 testing (`malawi.make_testing(uptake=)`); condensed or table cascade, as the table's |

`Params(table, flows, uptake=k)` (or `params.with_uptake(k)`) scales the rows in `UPTAKE` on any host: a probability by its hazard (1 − (1 − p)^k), an interval divided by k, a rate times k.

**Refit** (`common/swaps/refit.py`; analysis 28): for each hybrid and parameter-set pair (pairs sharing the parameter sets of the models in the hybrid share a fit), a 3 × 3 design on the log knobs (0.5–2) with a few seeds (common to all points), run through the runner to 2022; a quadratic in the log knobs per target value; the knobs minimising the score of the emulated values plus a weak prior towards 1, on a grid; then again around the optimum, half as wide (further stages only if it is on the box's edge). The score: `targetfit.score()` on each part of the P3 stopping rule (UNAIDS ART coverage, MPHIA ART coverage and suppression, UNAIDS PLHIV from 2005, survey prevalence by age), averaged over the parts. `refit.refit(config, cores=, seeds=3)` returns the fits; `refit.compensated(config, fits)` gives the config to run them at.

```python
fits = refit.refit(config, cores=60)                  # ~54 runs per fit, to 2022
swaps.run(config); swaps.run(refit.compensated(config, fits))   # uncalibrated and compensated
```

## Tests

```bash
conda run -n hp_v4 python -m pytest common/swaps/tests -v       # EMOD′ ones take a few minutes
conda run -n hp_v4 python -m pytest common/swaps/tests -k toy   # seconds
```

- EMOD′ endpoint: `build(all EMOD′)` equals `harness.make_sim(cascade=True, condensed=True)`. That covers every result array, both reports' tables, and the outputs' counts and transmission log, to 2005.
- Trivial swap: C and RN from `emod_b` (EMOD′'s factories under another name) still equal EMOD′.
- Toy models (`tests/toy_a.py`, `toy_b.py`: SIS on a random network): hybrid lists, a swap for an alias changes nothing while a swap for the other model does, and pool, store, manifest and resume.
- Tier 2 (`tests/test_refit.py`): the table's uptake scaling, the score against `targetfit.score()`, the emulator and grid finding known knobs, knobs in the store (default knobs keep the ID), and each knob moving EMOD′ and Optima′'s modules.

## Hybrids of the first path (HIVsim → EMOD′: C, V, RN, D)

Each factory checks which model fills the other slots with its `own(ctx, slot)` (the slot's factory is defined in its own file; an alias of the file, or a file re-exporting the factory, counts as its own), and fits them with the bridges in `models/emod/v4/adapters.py` (analysis 12). With every slot from one model, none of this is used, so `build(all HIVsim)` and `build(all EMOD′)` still equal their `make_sim` (`tests/test_components.py`, `tests/test_runner.py`).

| Hybrid (D, RN, V, C) | What's foreign, and the bridges |
|---|---|
| H, H, H, H | none |
| H, H, H, E | EMOD's C on `StisimHost`: the condensed cascade with this set's table (`extract_cascade.extract`), flows summed over EMOD's nodes and scaled by the sim's people per agent (the table's `flows` scale dropped), after HIVsim's `for_cascade()` (sti.ART as ART's holder, circumcision held at its pre-2010 level). For set 0 this is `swap.make_sim('condensed')` exactly (test `hivsim_runner_emod_c`) |
| H, H, E, E | EMOD's V on HIVsim's RN and D: `EmodTOnSti` (StructuredSexual's edges) and `EmodPeople(risk_net='structuredsexual')` (people fields, Risk and STI flag from HIVsim's network, debuts). HIVsim's D gives its demography as modules (`sti.Sim.process_demographics()`) so `EmodPeople` can follow them; HIVsim's RN leaves out `ss.PrenatalNet` (sti.HIV's MTCT only). C: condensed on `EmodHostOnSti` (pregnancy from `ss.Pregnancy`, debut from StructuredSexual), flows by node, scaled by the sim |
| H, E, E, E | EMOD's RN on HIVsim's D: `EmodNetworkAt` (warmed up at the start), `EmodRiskAt` (the starting population's sex-work history) and `EmodPeople(warm='emodnet')`; V is plain EMOD′'s (`EmodS`, `EmodT`, `EmodH`); C as above, `EmodHostOnSti` reading `EmodNetworkAt`'s debut |
| E, E, E, E | none; resumed from the burn-in (below) |

The sim class is D's model's (`sti.Sim` for HIVsim's D). With EMOD's V it changes nothing: sti.Sim's `process_stis()` keeps a disease instance as it is, and adds connectors only for pairs of STIsim diseases.

**Seeding** (analysis 21). EmodS takes a `seeding` rule (`seeding(s)` → uids, at its seeding step); None, the default, is EMOD's (`seed_coverage` of Risk HIGH), so every hybrid above is unchanged. A parameter set can carry one as `inp.seeding` (`components_fixed_scaled.py`: `adapters.seed_per_capita`, EMOD′'s seeds per person at the hybrid's scale; `components_fixed_seed5.py` scales `seed_coverage` instead). With an explicit S slot from HIVsim (`S=hivsim` in the choice) on EMOD's V, EmodS seeds by HIVsim's `init_prev_data` (`components.seeding_for()`: by StructuredSexual's groups, or by EMOD's Risk class on EMOD′'s network). Another model's S on HIVsim's V, and EMOD's S on another V, raise.

**Every other subset of D, RN, V, C** (analysis 38) uses these bridges as well:

| Foreign part | Bridge |
|---|---|
| HIVsim's V on EMOD′'s RN or D | `bridges.HIVOn`: sti.HIV that also transmits on `emodnet` (its `hetero_networks`), seeded in 1985 (HIVsim's start) by `seeding_for()`'s rule instead of `init_prev_data` at the sim's start; condoms on the network added as sti.Sim adds them when D's sim isn't sti.Sim; host `bridges.StisimHostOn` (HIVsim's `host_for()`). Transmissions on `emodnet` count as sexual in `common/outputs.py` |
| HIVsim's V on EMOD′'s D | `bridges.PrenatalAtBirth`: transmission in pregnancy given at birth (EMOD′'s population has no unborn agents), weighted by the months of gestation, times 1 − ART's PMTCT efficacy for a mother on ART |
| HIVsim's C on EMOD′'s V or D | `care_on_host.HostCare`: HIVsim's testing, ANC, ART to Malawi's numbers (with STIsim's priority, initiation and time on ART), suppression share and VMMC, through the host of H's model, numbers at D's people per agent. On HIVsim's own V and D it matches STIsim's modules in distribution (analysis 38, `carecheck`) |
| EMOD′'s V on HIVsim's RN on EMOD′'s D | `adapters.EmodRiskOnSti` (EMOD's Risk and STI flag from StructuredSexual); `EmodHostOnSti` with EMOD′'s pregnancy; EMOD′'s `host_for()` gives `EmodHostOnSti` whenever D or RN is HIVsim's |

The prenatal network is made by HIVsim's V (`make_H`), not its N (same modules, same order for HIVsim itself).

**Burn-in.** If D's model has `BURNIN` (EMOD′: 1985), `run_one` runs each hybrid and cell to the step before it once, saves `<hybrid id>/<cell>.burnin.sim`, and resumes from it on later calls (`runner.start()`; `config["burnin"] = False` skips it, for disk). Resumed equals continuous exactly (`tests/test_resume.py`), so it changes no result, only saves EMOD′'s 1960.5–1985 (10 s) on reruns. It is per hybrid: sharing one burn-in between hybrids would need their slots to be swapped in at 1985 (§1.4), which the EMOD′ → HIVsim path will need.

## Optima′'s factories (analysis 26)

`models/optima/v4/components.py` (not in `MODELS`, so a config gives it under `models:`) builds Optima′ as agent modules: D is `OptimaDR` (with R), T `OptimaT`, H `OptimaH`, S `OptimaS` and C the table cascade. `make_R`, `make_N` and `make_RN` give nothing, since Optima's R is in its populations (D) and it has no network (its T is the force of infection by population pair, D12). So the hybrid `D=optima,T=optima,H=optima,S=optima,C=optima` is `components.make_sim()` exactly (`tests/test_optima_modules.py`).

The core path's NT and DR steps (§2.3a: X, C, H, S, NT, DR) swap two canonical slots at once. The runner's `slots` take canonical names only, so a config for them gives `hybrids` outright. A composite slot name in `slots` (`'NT'`, expanded to N and T; `'DR'`, to D and R) would make the sequential path and the lattice work as for one slot (EMOD′'s factories have `make_R` and `make_N` apart already).

## Seeding and transmission between EMOD′ and Optima′ (analysis 37)

Both models' S and T now swap, so with C and H the disease part swaps whole. Optima′'s side needs its network (level 2, `network=True`) for EMOD′'s T.

| Slot | Into EMOD′ (Optima's, on EMOD′'s D and RN) | Into Optima′ (EMOD′'s, on Optima′'s D, level 2) |
|---|---|---|
| T | `st_on_emod.OptimaTOnEmod`: level 2's per-act transmission (`acts.OptimaNetT`) over EMOD′'s network, both ways on each discordant edge, each act at Optima's probability × condoms × infectiousness × `alleff`, `force`, inhomo by Optima population (`poplabel.emod_label`); EMOD's mother-to-child transmission stays with its D | `st_on_optima.EmodTOnActs`: EmodT over `OptimaActs`, one way (the partner to the person whose act it is), each edge one act; EMOD's STI flag drawn once per person from EMOD′'s 1990 share in their population (`measured_state.py`); Optima's D keeps its births' mother-to-child transmission |
| S | `OptimaS(year=1990, labeller=emod_label)`: Optima's 1990 state placed on EMOD′'s people at 1990.0, each population's shares exactly; EMOD's seeding off, its traditional circumcision kept by D (`components.circumcision`) | `OptimaS(shares=...)`: EMOD′'s state at the end of 1989 by Optima population, CD4 band and place, measured on EMOD′'s own runs (analysis 33's cells, per set: `models/optima/v4/emod_state_1990.csv`) |

So S here is "the epidemic's state in 1990": EMOD′'s S into Optima′ carries EMOD′'s 1980s (its seeding, network, T and H to 1990), as N's measured mixing carries EMOD′'s network.

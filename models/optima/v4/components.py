"""
Optima′'s slot factories for the swap runner (common/swaps/README.md): Optima′ as agent modules (modules.py,
analysis 26), `make_<slot>(params, ctx)` giving each slot's part of the sim as `ss.Sim` keywords, and `make_sim()`
putting them together in the runner's canonical order, so `build(all Optima′)` is `make_sim()`.

- D: `OptimaDR`, Optima's demography and its 39 populations, with R (risk transitions between them): on Optima paths
  D and R are one step (docs/swap_design.md §1.4), so `make_R` gives nothing.
- N and T: by default (level 1) no network, and T is `OptimaT`, Optima's average force of infection by population
  pair (N and T are one step, D12). With `NETWORK` (or the runner's context `network=True`; level 2,
  docs/components.md), N is `acts.OptimaActs`, Optima's acts as one-off contacts, and T is `acts.OptimaNetT`,
  transmission over them. `make_RN` gives nothing. With `MIXING` (or the context's `mixing`; the network swap's middle
  step), N's acts and condom use are another model's measured mixing (measured_mixing.py) in place of Optima's: `'emod'`
  for EMOD′'s, for the cell's EMOD′ parameter set if the cell has one, else pooled over sets; or a table. It implies
  level 2. With another model's N (the runner's `N=emod`: EMOD′'s network on Optima′'s people, the swap's step 3), T is
  `acts.OptimaNetT` over that network.
- H: `OptimaH`; S: `OptimaS` (Optima's 1990 state); V: T, H and S (the runner's coarse slot).
- On EMOD′'s D and RN (analysis 37, st_on_emod.py): T is `OptimaTOnEmod`, level 2's transmission over EMOD′'s
  network; S is `OptimaS` placed in 1990 on EMOD′'s people by their Optima population (EMOD′'s D then keeps its
  traditional circumcision without its seeding).
- C: Optima's cascade as a table (common/cascade/tables/malawi_optima_params.csv, analysis 23), run as agents by
  `common.cascade.pathways.TableCascade` on the host of H's model (or V's), with the people per agent of D's model
  (its `SCALE`) for the table's numbers (number on ART, viral-load monitoring).

On another model's people (analysis 23's provisional decisions): Optima's groups by population come from the host's
`population()` (poplabel); care and lost live only in the cascade's record where the host keeps none (EMOD′, HIVsim),
and `switch_arm` changes nothing there; the PrEP and PEP coverages are not applied (no per-person form). Optima's PMTCT
number is drawn per person (`TableCascade(pmtct=True)`: diagnosed pregnant women not on ART, Optima's share), on by
default (`PMTCT`; False skips it, as the runs before 10 Nov 2026 did). It adds nothing on Optima′'s own agents, whose
births have no mothers (no one is pregnant; Optima′ applies its PMTCT inside births, here in D).

Optima′ declared (one disease) runs from `optima_prime.make_sim` (ODE) or `agents.make_sim` (agents); the modules
here are checked against the latter in analysis 26.

The runner puts this folder on sys.path: models/emod/v4 has a module of the same name as this folder's
`extract_cascade`, so code of another model in the same hybrid should not import it flat after this file is loaded.
"""
import sys
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
TABLE = REPO / 'common' / 'cascade' / 'tables' / 'malawi_optima_params.csv'
PMTCT = True # Optima's PMTCT number per person on the host's pregnant women
PREGNANCY = None # Optima's D's pregnancy record (OptimaDR's `pregnancy`): None, when C is another model's (decided 3 Dec, A-i); True, always (A-ii: Optima's own C then gives PMTCT per woman too)
N_AGENTS = 100_000 # Agents in 1990 (about 1% of Malawi), as analyses 20-24
DT = 0.02 # Years, as Optima′ as agents (agents.make_sim)
START = 1990
MIXING = None # The network swap's middle step: another model's measured mixing in N (None, Optima's own; 'emod', EMOD′'s)
NETWORK = False # Level 2: Optima's acts as a network (N) and transmission over it (T); False, Optima's average force of infection (T only)
SLOTS = ['D', 'N', 'S', 'T', 'H', 'C'] # The order make_sim() calls them in (the runner's canonical order)
LISTS = ['demographics', 'networks', 'diseases', 'interventions', 'connectors', 'analyzers']


def __getattr__(name):
    if name == 'HOST': # The CascadeHost, when Optima′'s H (or V) is in the hybrid (imported only when asked for)
        from modules import ModulesHost
        return ModulesHost
    raise AttributeError(name)


def pars(pid=None):
    """ Optima's Malawi project has one parameter set: its cascade table (the other slots read the project's inputs, models/optima/reference) """
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    from common.cascade.params import Params
    return Params(TABLE)


def knob(ctx, name):
    """ Tier 2's knob `name` from the runner's context (common/knobs.py; 1 without one): `beta` acts in T (OptimaT's
    per-act probabilities), `art_uptake` in C (the table's testing rates, hivtest and aidstest: Optima's number on ART is a target) """
    if not getattr(ctx, 'knobs', None):
        return 1.0
    from common.knobs import knob as value
    return value(ctx, name)


EMOD = REPO / 'models' / 'emod' / 'v4' # EMOD′'s factories' folder


def host_for(ctx):
    """ The CascadeHost when Optima′'s H (or V) is in the hybrid: ModulesHost on Optima′'s D (or without a choice); on
    EMOD′'s D, on_emod.OptimaHOnEmodHost (EMOD′'s people with OptimaH) """
    choice = getattr(ctx, 'choice', None) or {}
    if 'D' not in choice or Path(ctx.models[choice['D']].make_D.__code__.co_filename).resolve().parent == HERE:
        from modules import ModulesHost
        return ModulesHost
    if Path(ctx.models[choice['D']].make_D.__code__.co_filename).resolve().parent == EMOD:
        from on_emod import OptimaHOnEmodHost
        return OptimaHOnEmodHost
    raise NotImplementedError(f"Optima′'s H on {choice['D']}'s D isn't built")


def host_of(ctx, slot='H'):
    """ The CascadeHost of the model filling H (or V) in the hybrid (its `host_for(ctx)` if it has one, else its
    HOST); Optima′'s without a choice """
    choice = getattr(ctx, 'choice', None) or {}
    m = choice.get(slot, choice.get('V'))
    if m is None:
        return host_for(ctx)
    hm = ctx.models[m]
    return hm.host_for(ctx) if hasattr(hm, 'host_for') else hm.HOST


def make_D(params, ctx):
    """ Optima's demography and populations (D and R), with a pregnancy record when C is another model's """
    import modules as om
    total = om.ref().raw['people'][:, :, 0].sum()
    return dict(n_agents=getattr(ctx, 'n_agents', N_AGENTS), start=START, dt=DT, total_pop=total, demographics=[om.OptimaDR(host_of(ctx), pregnancy=foreign_c(ctx) if PREGNANCY is None else PREGNANCY, infant_dx=not foreign_c(ctx))])


def foreign_c(ctx):
    """ Whether the hybrid's C is another model's (then Optima's D keeps a pregnancy record for it: OptimaDR's `pregnancy`) """
    choice = getattr(ctx, 'choice', None) or {}
    return 'C' in choice and Path(ctx.models[choice['C']].make_C.__code__.co_filename).resolve().parent != HERE


def make_R(params, ctx):
    """ Nothing: Optima's risk transitions are part of its populations (D) """
    return {}


def foreign_n(ctx):
    """ Whether the hybrid's N is another model's (the network swap's step 3: e.g. EMOD′'s network on Optima′'s D) """
    choice = getattr(ctx, 'choice', None) or {}
    return 'N' in choice and Path(ctx.models[choice['N']].make_N.__code__.co_filename).resolve().parent != HERE


def network(ctx):
    """ Whether Optima′'s mixing is a network (level 2): the context's `network`, else `NETWORK`; always with a measured mixing or another model's N """
    if mixing(ctx) is not None or foreign_n(ctx):
        return True
    return getattr(ctx, 'network', None) if getattr(ctx, 'network', None) is not None else NETWORK


def mixing(ctx):
    """ The measured mixing for N (the context's `mixing`, else `MIXING`): None (Optima's own), or a table (measured_mixing.load()) """
    m = getattr(ctx, 'mixing', None)
    m = MIXING if m is None else m
    if m is None or not isinstance(m, str):
        return m
    assert m == 'emod', f'No measured mixing of {m!r}'
    import measured_mixing
    pid = (getattr(ctx, 'cell', None) or {}).get('pids', {}).get('emod')
    return measured_mixing.load('all' if pid is None else pid)


def make_N(params, ctx):
    """ Optima's acts as one-off contacts (level 2), or nothing (level 1: the mixing is in T) """
    if not network(ctx):
        return {}
    import acts as on
    return dict(networks=[on.OptimaActs(mixing=mixing(ctx))])


def make_RN(params, ctx):
    return {}


def on_emod(ctx):
    """ Whether the hybrid's D is EMOD′'s (its factory's code is in EMOD′'s folder) """
    choice = getattr(ctx, 'choice', None) or {}
    return 'D' in choice and Path(ctx.models[choice['D']].make_D.__code__.co_filename).resolve().parent == EMOD


def make_T(params, ctx):
    """ Optima's force of infection by population pair (level 1), or transmission over N's acts (level 2; over another
    model's network, the sim's one network, if N is that model's); on EMOD′'s D (and RN), transmission as level 2's
    over EMOD′'s network (st_on_emod.py) """
    if on_emod(ctx):
        from st_on_emod import OptimaTOnEmod
        d = ctx.choice['D']
        if Path(ctx.models[ctx.choice.get('RN', d)].make_RN.__code__.co_filename).resolve().parent != EMOD:
            raise NotImplementedError("Optima′'s T on EMOD′'s D needs EMOD′'s RN (its network)")
        return dict(diseases=[OptimaTOnEmod(ctx.pars[d], host=host_of(ctx), beta=knob(ctx, 'beta'))])
    if network(ctx):
        import acts as on
        net = dict(network=None) if foreign_n(ctx) else {}
        return dict(diseases=[on.OptimaNetT(host=host_of(ctx), beta=knob(ctx, 'beta'), **net)])
    import modules as om
    return dict(diseases=[om.OptimaT(host=host_of(ctx), beta=knob(ctx, 'beta'))])


def make_H(params, ctx):
    """ Optima's natural history and ART biology """
    import modules as om
    return dict(diseases=[om.OptimaH(host=host_of(ctx))])


def make_S(params, ctx):
    """ Optima's state in 1990; on EMOD′'s D, placed in 1990 on EMOD′'s people by their Optima population (st_on_emod.py) """
    import modules as om
    if on_emod(ctx):
        from poplabel import emod_label
        return dict(interventions=[om.OptimaS(host=host_of(ctx), year=START, labeller=emod_label)])
    return dict(interventions=[om.OptimaS(host=host_of(ctx))])


def make_V(params, ctx):
    """ T, H and S (the runner's coarse slot) """
    return join(make_T(params, ctx), make_H(params, ctx), make_S(params, ctx))


def make_C(params, ctx):
    """ Optima's cascade as a table, on the host of H's (or V's) model, after what that model's `for_cascade()` gives """
    from common.cascade.pathways import TableCascade
    choice = getattr(ctx, 'choice', None) or {}
    key = 'V' if 'V' in choice else 'H'
    vm = ctx.models[choice[key]] if key in choice else None
    pre = vm.for_cascade(ctx.pars[choice[key]], ctx) if hasattr(vm, 'for_cascade') else {}
    scale = getattr(ctx.models[choice['D']], 'SCALE', None) if 'D' in choice else None
    host = host_of(ctx, key)
    intvs = list(pre.get('interventions', [])) + [TableCascade(params.with_uptake(knob(ctx, 'art_uptake')), host, scale=scale, pmtct=PMTCT)]
    return dict(pre, interventions=intvs)


def join(*parts):
    """ Slots' parts as one: module lists joined in order, other keywords given once """
    kw = {}
    for part in parts:
        for k, v in part.items():
            if k in LISTS:
                kw[k] = kw.get(k, []) + list(v if isinstance(v, (list, tuple)) else [v])
            elif k in kw:
                raise ValueError(f'Two slots set {k}')
            else:
                kw[k] = v
    return kw


def make_sim(seed=1, stop=2021, n_agents=N_AGENTS, outputs=True, analyzers=(), network=None, mixing=None, **kwargs):
    """ Optima′ as modules, from its slot factories, as the runner builds it (with `common.outputs.Outputs` last if `outputs`, after `analyzers`); `network`: level 2 (default `NETWORK`); `mixing`: a measured mixing in N ('emod', pooled over sets, or a table; default `MIXING`) """
    import starsim as ss
    if str(REPO) not in sys.path:
        sys.path.insert(0, str(REPO))
    ctx = SimpleNamespace(seed=seed, stop=stop, n_agents=n_agents, network=network, mixing=mixing)
    params = pars()
    kw = join(*[globals()[f'make_{s}'](params, ctx) for s in SLOTS])
    kw['analyzers'] = kw.get('analyzers', []) + list(analyzers)
    if outputs:
        from common.outputs import Outputs
        from modules import ModulesHost
        kw['analyzers'].append(Outputs(ModulesHost))
    return ss.Sim(**kw, rand_seed=seed, stop=stop, verbose=0, **kwargs)

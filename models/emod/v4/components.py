"""
EMOD′'s slot factories (docs/swap_design.md §1.1, in the runner's interface, common/swaps/README.md): `make_<slot>(inp, ctx)`
gives that slot's part of the sim as `ss.Sim` keywords (lists of modules, and the sim's own parameters), for one
parameter set's inputs (`pars(pid)`, i.e. `inputs.load(pid)`). `make_sim()` puts them together in the canonical order;
`harness.make_sim()` is built on it, and the runner's `build()` calls the same factories.

    ctx: from the runner, `choice`, `models`, `pars`, `seed`, `stop`, `cell`, `knobs` (tier 2: knob()); from make_sim(), also: record (the
         network's and HIV's logs; default False), network (R and N), hiv (S, T, H), cascade (C: None, 'interpreted'
         (emod_cascade.py), 'compiled' (compile_campaign.py) or 'condensed' (common/cascade), the default), analyzers

Fine slots, and the runner's coarse ones made of them: RN = R + N, V = S + T + H (hiv.py: `EmodS`, `EmodT` and `EmodH`,
in the order they step; the runner's canonical order has S before T and H for the same reason).

In a hybrid (`ctx.choice`), the factories fit the slots that aren't EMOD′'s with the bridges in adapters.py
(common/swaps/README.md, "Hybrids of the first path"): on HIVsim's D, RN is `EmodNetworkAt` and `EmodRiskAt` and the
first of RN and V adds `EmodPeople`; on HIVsim's RN, T is `EmodTOnSti`; C runs the condensed cascade on the host of
V's model, with what that model's `for_cascade()` gives, flows summed over nodes if V isn't EMOD′'s and scaled by the
sim's people per agent if D isn't. On Optima′'s D (analysis 37, st_on_optima.py): T is EmodT over Optima′'s one-off
contacts (level 2), and S is EMOD′'s state in 1990 on Optima's populations (models/optima/v4/measured_state.py),
placed by Optima's S. With another model's S on EMOD′'s D, D keeps EmodS's traditional circumcision, without seeding.
"""
from pathlib import Path
from types import SimpleNamespace
import sciris as sc
import starsim as ss

import inputs
from demography import EmodDemography
from network import EmodNetwork
from risk import EmodRisk
from hiv import EmodS, EmodT, EmodH
from emod_cascade import EmodCascade
from cascade_host import EmodHost

HOST = EmodHost # The CascadeHost, when EMOD′'s V is in the hybrid
SCALE = 100 # People per agent (1% scale)
BURNIN = 1985 # With EMOD′'s D, the runner runs each hybrid and cell to here once, saves it and resumes from it (swap_design D1)
SLOTS = ['D', 'RN', 'V', 'C', 'M'] # The order make_sim() calls them in (the runner's canonical order)
LISTS = ['demographics', 'networks', 'diseases', 'interventions', 'connectors', 'analyzers'] # The keywords that hold lists of modules


FIXES = ('mortality', 'reenrol') # Daniel's two fixes (hivsim_paper PR #4): his version of the published model's inputs


def pars(pid, fixes=FIXES):
    """ Parameter set `pid`, with the named fixes of the input files as shipped (inputs.FIXES; by default Daniel's two,
    the files that reproduce the manuscript). components_published.py is the variant without them """
    return inputs.load(pid, fixes)


def own(ctx, slot):
    """ Whether the hybrid's `slot` is EMOD′'s: its factory's code is in this file (an alias of this file, or a file
    that re-exports the factory, counts). True without a choice (make_sim) or if the choice has no such slot """
    choice = getattr(ctx, 'choice', None)
    if not choice or slot not in choice:
        return True
    return Path(getattr(ctx.models[choice[slot]], f'make_{slot}').__code__.co_filename).resolve() == Path(__file__).resolve()


def knob(ctx, name):
    """ Tier 2's knob `name` from the runner's context (common/knobs.py; 1 without one): `beta` acts in T (EmodT's per-act
    probability), `art_uptake` in C (the condensed table's testing and linkage, common.cascade.params.UPTAKE) """
    if not getattr(ctx, 'knobs', None):
        return 1.0
    from common.knobs import knob as value
    return value(ctx, name)


OPTIMA = Path(__file__).resolve().parents[2] / 'optima' / 'v4' # Optima′'s factories' folder


def on_optima(ctx):
    """ Whether the hybrid's D is Optima′'s (its factory's code is in Optima′'s folder) """
    choice = getattr(ctx, 'choice', None)
    return bool(choice) and 'D' in choice and Path(ctx.models[choice['D']].make_D.__code__.co_filename).resolve().parent == OPTIMA


def host_for(ctx):
    """ The CascadeHost when EMOD′'s H (or V) is in the hybrid: EmodHost; on Optima′'s D, on_optima.EmodHOnOptimaHost
    (Optima's people with EmodH); on HIVsim's D or RN, adapters.EmodHostOnSti """
    if on_optima(ctx):
        from on_optima import EmodHOnOptimaHost
        return EmodHOnOptimaHost
    if not (own(ctx, 'D') and own(ctx, 'RN')): # On HIVsim's D or RN
        from adapters import EmodHostOnSti
        return EmodHostOnSti
    return HOST


def opt(ctx, key, default):
    """ A make_sim() option; the runner gives none, so the defaults are the full model with the condensed cascade """
    return getattr(ctx, key, default)


def cascade(ctx):
    return opt(ctx, 'cascade', 'condensed')


def with_hiv(ctx):
    return opt(ctx, 'hiv', True) or bool(cascade(ctx))


def with_network(ctx):
    return opt(ctx, 'network', True) or with_hiv(ctx)


def make_D(inp, ctx):
    """ Demography: EMOD's population at 1% scale, from 1960.5 in monthly steps, ageing as EMOD does (not Starsim's);
    with another model's S (and no V), also EMOD's traditional circumcision (`circumcision()`) """
    return dict(n_agents=int(inp.init_pop.sum()), start=inp.start, dt=1/12, aging=False, demographics=[EmodDemography(inp)], **circumcision(inp, ctx))


def nobody(s):
    """ A seeding rule that seeds no one """
    return ss.uids()


def circumcision(inp, ctx):
    """ EmodS without its seeding (traditional circumcision only), when the hybrid's S is another model's and its V
    isn't given (another model's S then seeds; circumcision at birth stays with EMOD′'s people) """
    choice = getattr(ctx, 'choice', None) or {}
    if 'V' in choice or own(ctx, 'S') or not with_hiv(ctx):
        return {}
    return dict(diseases=[EmodS(inp, net='emodnet' if own(ctx, 'RN') else 'structuredsexual', seeding=nobody)])


def make_R(inp, ctx):
    """ Risk and sex work, and the STI flag: EmodRisk (an intervention, first of them); on another model's D, EmodRiskAt
    (with the starting population's history) """
    if not with_network(ctx):
        return {}
    if own(ctx, 'D'):
        return dict(interventions=[EmodRisk(inp)])
    from adapters import EmodRiskAt
    return dict(interventions=[EmodRiskAt(inp)])


def make_N(inp, ctx):
    """ Sexual contact: EmodNetwork; on another model's D, EmodNetworkAt (warmed up at the start) and the D bridge EmodPeople;
    on Optima′'s D, on_optima.EmodNetworkOnOptima (EMOD's Risk and node from Optima's populations) """
    if not with_network(ctx):
        return {}
    if on_optima(ctx):
        from on_optima import EmodNetworkOnOptima
        return dict(networks=[EmodNetworkOnOptima(inp, record=opt(ctx, 'record', False))])
    if own(ctx, 'D'):
        return dict(networks=[EmodNetwork(inp, record=opt(ctx, 'record', False))])
    from adapters import EmodNetworkAt, EmodPeople
    return dict(networks=[EmodNetworkAt(inp, record=opt(ctx, 'record', False))], demographics=[EmodPeople(inp, warm='emodnet')])


def make_T(inp, ctx):
    """ Transmission: EmodT; on another model's RN (StructuredSexual), EmodTOnSti; on Optima′'s D, over its one-off
    contacts (level 2), EmodTOnActs (st_on_optima.py) """
    if not with_hiv(ctx):
        return {}
    beta = knob(ctx, 'beta') # Tier 2's transmission scale (common/knobs.py)
    if on_optima(ctx):
        return on_optima_t(inp, ctx, beta)
    if own(ctx, 'RN'):
        return dict(diseases=[EmodT(inp, beta=beta)])
    from adapters import EmodTOnSti
    return dict(diseases=[EmodTOnSti(inp, beta=beta)])


def make_H(inp, ctx):
    """ Natural history and ART biology: EmodH; on another model's RN (StructuredSexual), with EmodPeople reading EMOD's
    Risk and STI flag from that network """
    if not with_hiv(ctx):
        return {}
    if on_optima(ctx): # Optima′'s people (ages), with Optima's T, S and C reading EmodH through host_for()'s host
        from on_optima import EmodHOnOptima
        return dict(diseases=[EmodHOnOptima(inp, record=opt(ctx, 'record', False))])
    hiv = EmodH(inp, record=opt(ctx, 'record', False))
    if own(ctx, 'RN'):
        return dict(diseases=[hiv])
    if own(ctx, 'D'): # EMOD′'s demography has the other people fields
        from adapters import EmodRiskOnSti
        return dict(diseases=[hiv], demographics=[EmodRiskOnSti(inp)])
    from adapters import EmodPeople
    return dict(diseases=[hiv], demographics=[EmodPeople(inp, risk_net='structuredsexual')])


def seeding(inp, ctx):
    """ EmodS's seeding rule: another model's S, if the hybrid has one (that model's `seeding_for(pars, ctx)`); else
    the parameter set's `seeding` if it has one (adapters.py's options); else None, EMOD's rule """
    if not own(ctx, 'S'):
        s = ctx.choice['S']
        return ctx.models[s].seeding_for(ctx.pars[s], ctx)
    return inp.get('seeding')


def make_S(inp, ctx):
    """ Seeding, with traditional circumcision: EmodS, by `seeding()`'s rule; on Optima′'s D, EMOD′'s state in 1990
    placed by Optima's S (`on_optima_s()`) """
    if on_optima(ctx):
        return on_optima_s(inp, ctx)
    if not own(ctx, 'V'):
        raise NotImplementedError("EMOD′'s S on another model's V isn't built")
    if not with_hiv(ctx):
        return {}
    return dict(diseases=[EmodS(inp, net='emodnet' if own(ctx, 'RN') else 'structuredsexual', seeding=seeding(inp, ctx))])


def measured(ctx, slot):
    """ EMOD′'s 1990 state and STI shares on Optima's populations (models/optima/v4/measured_state.py), for the cell's
    parameter set of the model filling `slot` (pooled over sets without one) """
    import measured_state
    pid = (getattr(ctx, 'cell', None) or {}).get('pids', {}).get(ctx.choice[slot])
    return measured_state.load('all' if pid is None else pid)


def h_host(ctx):
    """ The CascadeHost of the model filling H (or V) in the hybrid """
    hm = ctx.models[ctx.choice.get('H', ctx.choice.get('V'))]
    return hm.host_for(ctx) if hasattr(hm, 'host_for') else hm.HOST


def on_optima_t(inp, ctx, beta):
    """ EmodT over Optima′'s one-off contacts (st_on_optima.EmodTOnActs), with the STI flag's shares measured on EMOD′ """
    if not ctx.models[ctx.choice['D']].network(ctx):
        raise NotImplementedError("EMOD′'s T on Optima′'s D needs its network (level 2: the runner's option network=True)")
    from st_on_optima import EmodTOnActs
    return dict(diseases=[EmodTOnActs(inp, measured(ctx, 'T')[1], beta=beta)])


def on_optima_s(inp, ctx):
    """ EMOD′'s S on Optima′'s people: its state in 1990 by Optima population, measured on EMOD′'s runs, placed as Optima's S places its own """
    from modules import OptimaS
    return dict(interventions=[OptimaS(host=h_host(ctx), shares=measured(ctx, 'S')[0])])


def make_C(inp, ctx):
    """ Care cascade and prevention: the campaign interpreted (EmodCascade), compiled into deliveries, or as the condensed
    cascade (on the host of V's model, in a hybrid); with EMOD's reports (Snapshots, EmodReport), as harness.make_sim has,
    when V is EMOD′'s """
    cx = cascade(ctx)
    if not cx:
        return {}
    if cx == 'condensed':
        return condensed(inp, ctx)
    if knob(ctx, 'art_uptake') != 1:
        raise NotImplementedError(f"Tier 2's ART uptake is defined for the condensed cascade only, not {cx!r}")
    from harness import Snapshots, EmodReport
    if cx == 'compiled':
        from compile_campaign import compile_campaign
        holder, deliveries = compile_campaign(inp)
        intvs = [holder] + deliveries
    elif cx == 'interpreted':
        intvs = [EmodCascade(inp)]
    else:
        raise ValueError(f'Unknown cascade {cx!r}')
    return dict(interventions=intvs, analyzers=[Snapshots(), EmodReport()])


def own_module(name):
    """ This folder's module `name`, by its path (Optima′'s folder has an `extract_cascade` too, and can be first on
    sys.path in a hybrid) """
    import sys
    import importlib.util
    key = f'emod_{name}'
    if key not in sys.modules:
        spec = importlib.util.spec_from_file_location(key, Path(__file__).with_name(f'{name}.py'))
        sys.modules[key] = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(sys.modules[key])
    return sys.modules[key]


def own_h(ctx):
    """ Whether the hybrid's H is EMOD′'s (given as H, or as part of V) """
    return own(ctx, 'V') and own(ctx, 'H')


def condensed(inp, ctx):
    """ The condensed cascade with this parameter set's table. On EMOD′'s H (or V), on EmodHost (or, on HIVsim's D,
    adapters.EmodHostOnSti), with EMOD's reports; on another model's H (or V), or Optima′'s D, on the host of H's model (its
    `host_for(ctx)` if it has one, else its HOST), after what its `for_cascade()` gives, with the flows summed over
    EMOD's nodes unless D is EMOD′'s. On another model's D, the flows' scale (EMOD's agents per person) is dropped, so
    the cascade scales by the sim's; and if D's model steps other than monthly (its DT), the host's events and the
    flows are taken at every step """
    extract = own_module('extract_cascade').extract
    from common.cascade.cascade import condensed_cascade
    from common.cascade.params import Params
    params, flows = extract(inp)
    if not own(ctx, 'D'):
        params = params[params.pathway != 'flows']
    pre, analyzers, kw = {}, [], {}
    if not own(ctx, 'D') and getattr(ctx.models[ctx.choice['D']], 'DT', 1/12) != 1/12:
        kw['every_step'] = True
    if own_h(ctx) and not on_optima(ctx):
        from harness import Snapshots, EmodReport
        analyzers = [Snapshots(), EmodReport()]
        host = host_for(ctx)
    else:
        hm = ctx.choice['V'] if 'V' in ctx.choice else ctx.choice['H']
        vm = ctx.models[hm]
        host = vm.host_for(ctx) if hasattr(vm, 'host_for') else vm.HOST
        if hasattr(vm, 'for_cascade'):
            pre = vm.for_cascade(ctx.pars[hm], ctx)
        if not own(ctx, 'D'):
            keys = [c for c in flows.columns if c not in ('node', 'n')]
            flows = flows.groupby(keys, as_index=False, dropna=False).n.sum().assign(node='all')
    return join(pre, dict(interventions=condensed_cascade(Params(params, flows, uptake=knob(ctx, 'art_uptake')), host, **kw), analyzers=analyzers))


def make_M(inp, ctx):
    """ Measurement: any analyzers given (after C's reports); without a cascade, the analyzers given or else Snapshots """
    from harness import Snapshots
    analyzers = opt(ctx, 'analyzers', None)
    if analyzers is None and not cascade(ctx):
        analyzers = Snapshots()
    return dict(analyzers=sc.tolist(analyzers))


def join(*parts):
    """ Slots' parts as one: module lists joined in order, other keywords given once """
    kw = {}
    for part in parts:
        for k, v in part.items():
            if k in LISTS:
                kw[k] = kw.get(k, []) + sc.tolist(v)
            elif k in kw:
                raise ValueError(f'Two slots set {k}')
            else:
                kw[k] = v
    return kw


def make_RN(inp, ctx):
    """ Risk and sexual contact (the runner's coarse slot) """
    return join(make_R(inp, ctx), make_N(inp, ctx))


def make_V(inp, ctx):
    """ The virus: seeding, transmission and natural history, in the order they step (the runner's coarse slot) """
    return join(make_S(inp, ctx), make_T(inp, ctx), make_H(inp, ctx))


def make_sim(inp, ctx=None, sim_kwargs=None, **kwargs):
    """ EMOD′ from its slot factories, for the inputs `inp` (pars(pid)); `ctx` keys as in the module docstring, or as keywords """
    ctx = SimpleNamespace(**(dict(seed=1, stop=2025) | dict(ctx or {}) | kwargs))
    kw = join(*[globals()[f'make_{s}'](inp, ctx) for s in SLOTS])
    return ss.Sim(**kw, stop=ctx.stop, rand_seed=ctx.seed, verbose=0, **(sim_kwargs or {}))

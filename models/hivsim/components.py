"""
HIVsim's slot factories (docs/swap_design.md §1.1, in the runner's interface, common/swaps/README.md): `make_<slot>(pars, ctx)`
gives that slot's part of the sim as `sti.Sim` keywords (lists of modules, and the sim's own parameters). `make_sim()`
puts them together in the canonical order; `malawi.make_sim()` and `swap.make_sim()` are built on it, and the runner's
`build()` calls the same factories (with `SIM`, sti.Sim, as the sim, since D gives a location for STIsim to build).

    pars: the run's parameters (`pars(pid)`), as in swap.BEST: `hiv_*` for sti.HIV, `nw_*` for sti.StructuredSexual,
          and test_scale, test_rel_m, test_start (testing), condom_scale (condoms)
    ctx:  from the runner, `choice`, `models`, `pars`, `seed`, `stop`, `cell`, `knobs` (tier 2: knob()); from make_sim(), also: n_agents (default
          10,000); `cascade`: 'own' (HIVsim's testing, ART and VMMC; the default) or 'condensed' (the condensed cascade,
          with `params`, by default EMOD's Malawi table), or 'table' (pathways by rate and level, common/cascade/pathways.py,
          with `params`, e.g. Optima's table), or 'host' (HIVsim's own cascade as one intervention through the host,
          care_on_host.py, as it runs on another model's V or D); `art_mortality`: deaths on ART by EMOD's table (default True; False for STIsim's default)

Fine slots, and the runner's coarse ones made of them: RN = R + N, V = T + H + S. Where one module covers several
slots, the first slot it belongs to builds it, and the others give nothing:
- R (risk groups, sex work) is inside N's `sti.StructuredSexual` (`risk_group`, `fsw`, `client`).
- T (transmission) and S (seeding) are inside H's `sti.HIV` (`beta_m2f`, `rel_trans`/`rel_sus`; `init_prev_data`).
- ART is in C (`make_art()`), as the cascade's treatment, though its biology is H's (swap_design §1.1). It is a declared
  module of its own (`sti.ART`, an `ss.Disease` given with the interventions), which holds the states of treatment and
  modifies sti.HIV's natural history; read them on it (`sim.interventions.art.on_treatment`), not through HIV's pass-throughs.
  Mortality on ART is on by default: `art_death_table=sti.ART.emod_death_table` (EMOD's ART mortality table, as in
  hivsim_malawi experiment 04), in both of C's arms (it is H's biology); `ctx.art_mortality=False` turns it off (STIsim's
  default, on-ART mortality relative to the off-ART rate at the current CD4). `dur_reengage` stays off.
- M (measurement) is sti.HIV's own results, and V's `ss.infection_log()` (for common/outputs.py).
"""
import sys
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import sciris as sc
import starsim as ss
import stisim as sti

here = Path(__file__).resolve().parent
for p in (here / 'malawi', here, here.parents[1]):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
import malawi # noqa: E402
from stisim_host import StisimHost, art_for_cascade # noqa: E402
import bridges # noqa: E402

HOST = StisimHost # The CascadeHost, when HIVsim's V is in the hybrid
SIM = sti.Sim # The sim the runner makes when HIVsim's D is in the hybrid
SLOTS = ['D', 'RN', 'V', 'C', 'M'] # The order make_sim() calls them in (the runner's canonical order)
LISTS = ['demographics', 'networks', 'diseases', 'interventions', 'connectors', 'analyzers'] # The keywords that hold lists of modules


def pars(pid):
    """ Parameter set `pid`: for now every pid is the one provisional reference set (models/hivsim/reference/pars.json, as swap.BEST) """
    import swap
    return dict(swap.BEST)


def own(ctx, slot):
    """ Whether the hybrid's `slot` is HIVsim's: its factory's code is in this file (an alias of this file, or a file
    that re-exports the factory, counts). True without a choice (make_sim) or if the choice has no such slot """
    choice = getattr(ctx, 'choice', None)
    if not choice or slot not in choice:
        return True
    return Path(getattr(ctx.models[choice[slot]], f'make_{slot}').__code__.co_filename).resolve() == Path(__file__).resolve()


def native(ctx):
    """ Whether HIVsim's V is on HIVsim's own D and RN (as in HIVsim), so needs none of bridges.py """
    return own(ctx, 'D') and own(ctx, 'RN')


def host_for(ctx):
    """ The CascadeHost when HIVsim's V is in the hybrid: StisimHost; on another model's D or RN, bridges.StisimHostOn """
    return HOST if native(ctx) else bridges.StisimHostOn


def knob(ctx, name):
    """ Tier 2's knob `name` from the runner's context (common/knobs.py; 1 without one): `beta` acts in V (sti.HIV's
    beta_m2f, make_H), `art_uptake` in C (testing: HIVsim's own ART meets its numbers on ART, so its general and low-CD4
    testing hazards; or the table's rates into ART, common.cascade.params.UPTAKE) """
    from common.knobs import knob as value
    return value(ctx, name)


def opt(ctx, key, default):
    """ A make_sim() option; the runner gives none, so the defaults are HIVsim Malawi with its own care """
    return getattr(ctx, key, default)


def sub(pars, prefix):
    return {k[len(prefix):]: v for k, v in pars.items() if k.startswith(prefix)}


def make_D(pars, ctx):
    """ Demography: STIsim's Malawi demographics (pregnancy, deaths, the 1985 age structure), from 1985. As the
    location, for sti.Sim to build; or, when another model's RN or V is in the hybrid, as the modules it builds, so that
    model's demographic bridge (e.g. EMOD′'s `EmodPeople`) can follow them """
    malawi.check_data()
    kw = dict(n_agents=opt(ctx, 'n_agents', 10e3), start=malawi.start, datafolder=malawi.datadir, location=malawi.location)
    if own(ctx, 'RN') and own(ctx, 'V'):
        return kw
    dem, people, total_pop = SIM(**kw).process_demographics() # STIsim's own construction of the location's modules
    return dict(n_agents=kw['n_agents'], start=kw['start'], demographics=list(dem), people=people, total_pop=total_pop)


def make_R(pars, ctx):
    """ Risk and sex work: inside sti.StructuredSexual (make_N) """
    return {}


def make_N(pars, ctx):
    """ Sexual contact: sti.StructuredSexual with Malawi's condom use (times condom_scale, at most 1). The prenatal
    network (mother to fetus) is V's, for sti.HIV's MTCT (make_H) """
    condoms = malawi.read('condom_use.csv')
    if condoms is not None:
        condoms = condoms.set_index('partnership').mul(pars.get('condom_scale', 1)).clip(upper=1).reset_index()
    return dict(networks=[sti.StructuredSexual(condom_data=condoms, **sub(pars, 'nw_'))])


def make_T(pars, ctx):
    """ Transmission: inside sti.HIV (make_H) """
    return {}


def make_H(pars, ctx):
    """ Natural history (and, as sti.HIV, transmission and seeding): beta_m2f, the 1985 prevalence by group, the surveys'
    age groups; and the prenatal network (mother to fetus, for its MTCT; fetuses are agents of ss.Pregnancy, HIVsim's D).
    On another model's D or RN, the bridges (bridges.py): `HIVOn`, seeded in 1985 by `seeding_for()`'s rule; on another
    D, transmission in pregnancy at birth (`PrenatalAtBirth`), and condoms on the sexual network as sti.Sim adds them """
    if not own(ctx, 'S'):
        raise NotImplementedError("Another model's S on HIVsim's V isn't built")
    kw = {
        'beta_m2f': 0.01, # To calibrate
        'init_prev_data': malawi.read('init_prev_hiv.csv'),
        'age_bins': [0, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 100], # The surveys' age groups
    } | sub(pars, 'hiv_')
    if knob(ctx, 'beta') != 1: # Tier 2's transmission scale: T is inside sti.HIV, so it acts here (on beta_m2f; f2m is relative to it)
        kw['beta_m2f'] = kw['beta_m2f']*knob(ctx, 'beta')
    if native(ctx):
        return dict(diseases=[sti.HIV(**kw)], networks=[ss.PrenatalNet()])
    out = dict(diseases=[bridges.HIVOn(seeding=seeding_for(pars, ctx), seed_year=malawi.start, **kw)])
    if own(ctx, 'D'):
        out['networks'] = [ss.PrenatalNet()]
    else:
        out['networks'] = [bridges.PrenatalAtBirth()]
        if getattr(ctx.models[ctx.choice['D']], 'SIM', ss.Sim) is not SIM: # sti.Sim adds the condoms (process_condoms()); ss.Sim doesn't
            net = 'structuredsexual' if own(ctx, 'RN') else 'emodnet'
            out['connectors'] = [ss.modify('hiv.infection', multiply=lambda sim: 1 - float(sim.diseases.hiv.pars.eff_condom), frac=lambda net: net.edges.condoms, network=[net], name='condoms_hiv')]
    return out


def make_S(pars, ctx):
    """ Seeding: inside sti.HIV (make_H, `init_prev_data`); for another model's V, given to it by `seeding_for()` """
    return {}


RISK_PREV = [[0.001, 0.001], [0.010508, 0.012286], [0.070648, 0.150862]] # init_prev_data's mean by EMOD's Risk (LOW, MEDIUM, HIGH; HIGH = FSW or client, LOW = risk group 0) and sex (male, female), among the active in HIVsim's 1985 population (20 seeds; analyses/21_seeding/outputs/rates.json)


def seeding_for(pars, ctx):
    """ HIVsim's seeding (S) for another model's V, as a rule `seeding(hiv)` returning whom to infect, drawn with that
    V's `u_seed` (by slot) at its seeding step: sti.HIV's starting prevalence (`init_prev_data` × `rel_init_prev`). On
    StructuredSexual, by its risk groups, sex and sex work, among the active (as `sti.init_prev_by_group`); on a network
    without them (EMOD′'s), by EMOD's Risk class and sex (`RISK_PREV`), among those past the network's debut """
    data = malawi.read('init_prev_hiv.csv').sort_values('sw') # sw rows last: they override the risk group's
    rel = sub(pars, 'hiv_').get('rel_init_prev', 1)
    def seeding(hiv):
        sim = hiv.sim
        ppl = sim.people
        uids = ppl.auids
        if 'structuredsexual' in sim.networks:
            nw = sim.networks.structuredsexual
            p = np.zeros(len(uids))
            active = nw.active(ppl)
            for r in data.itertuples():
                cond = ppl[r.sex] & (nw.risk_group == r.risk_group) & active
                if r.sw:
                    cond = cond & (nw.fsw if r.sex == 'female' else nw.client)
                p[cond[uids]] = r.init_prev
        else:
            net = sim.networks.emodnet
            p = np.asarray(RISK_PREV)[ppl.risk.raw[uids], ppl.female.raw[uids].astype(int)]
            p[ppl.emod_age.raw[uids]/365 < net.debut.raw[uids]] = 0
        return uids[hiv.u_seed.rvs(uids) < np.clip(p*rel, 0, 1)]
    return seeding


def make_art(kind, mortality=True):
    """ HIVsim's ART (sti.ART, its own declared module), the one place it is made: `own`, to the numbers on ART and the share suppressed; `cascade`, holding ART's states for the condensed cascade. With `mortality` (default), deaths on ART by EMOD's table (`sti.ART.emod_death_table`); STIsim's defaults otherwise (no `dur_reengage`) """
    kw = dict(art_death_table=sti.ART.emod_death_table) if mortality else {}
    if kind == 'own':
        return sti.ART(coverage=malawi.read('n_art.csv', index_col='year'), vls_coverage=malawi.read('vls.csv', index_col='year'), **kw)
    return art_for_cascade(**kw)


def make_C(pars, ctx):
    """ Care cascade and prevention: HIVsim's testing, ART and VMMC (`own`), or the condensed cascade (`condensed`). On
    another model's V or D, HIVsim's own cascade as one intervention on the host of the hybrid's H (care_on_host.py),
    after what HIVsim's V needs for it (sti.ART as the holder of ART's states) """
    cx = opt(ctx, 'cascade', 'own')
    if cx == 'host' or (cx == 'own' and not (own(ctx, 'V') and own(ctx, 'D'))): # 'host': the same on HIVsim's own V and D, to check it against `own`
        from care_on_host import HostCare
        if own(ctx, 'V'):
            host = host_for(ctx) if cx == 'own' else bridges.StisimHostOn
        else:
            vm = ctx.models[ctx.choice['V']]
            host = vm.host_for(ctx) if hasattr(vm, 'host_for') else vm.HOST
        pre = [make_art('cascade', opt(ctx, 'art_mortality', True))] if own(ctx, 'V') else []
        scale = getattr(ctx.models[ctx.choice['D']], 'SCALE', None) if getattr(ctx, 'choice', None) else None
        return dict(interventions=pre + [HostCare(host, pars, uptake=knob(ctx, 'art_uptake'), scale=scale)])
    if opt(ctx, 'cascade', 'own') == 'own':
        intvs = malawi.make_testing(pars.get('test_scale', 1), pars.get('test_rel_m', 1), pars.get('test_start', 2004), uptake=knob(ctx, 'art_uptake')) + [make_art('own', opt(ctx, 'art_mortality', True))]
        vmmc = malawi.read('vmmc.csv') # Share of men circumcised, by age
        if vmmc is not None:
            intvs.append(sti.VMMC(coverage=vmmc))
        return dict(interventions=intvs)
    import swap
    if opt(ctx, 'cascade', 'own') == 'table': # A cascade of pathways by rate and level (e.g. Optima's: common/cascade/pathways.py)
        from common.cascade.pathways import TableCascade
        return dict(interventions=for_cascade(pars, ctx)['interventions'] + [TableCascade(opt(ctx, 'params', None).with_uptake(knob(ctx, 'art_uptake')), StisimHost)])
    from common.cascade.cascade import condensed_cascade
    params = opt(ctx, 'params', None) or swap.emod_table()
    return dict(interventions=for_cascade(pars, ctx)['interventions'] + condensed_cascade(params.with_uptake(knob(ctx, 'art_uptake')), StisimHost))


def for_cascade(pars, ctx):
    """ What a cascade other than HIVsim's own needs from HIVsim's V, before it (another model's C calls this): sti.ART
    as the holder of ART's states (ART's biology is H's), and circumcision before the programmes, held at its pre-2010
    level (HIVsim's VMMC data include traditional circumcision; EMOD′'s V has its own) """
    import swap
    return dict(interventions=[make_art('cascade', opt(ctx, 'art_mortality', True)), swap.traditional_vmmc()])


def make_M(pars, ctx):
    """ Measurement: sti.HIV's results (the infection log is V's); any analyzers given """
    return dict(analyzers=sc.tolist(opt(ctx, 'analyzers', None)))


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


def make_RN(pars, ctx):
    """ Risk and sexual contact (the runner's coarse slot) """
    return join(make_R(pars, ctx), make_N(pars, ctx))


def make_V(pars, ctx):
    """ The virus: transmission, natural history and seeding (the runner's coarse slot), with Starsim's infection log (sources of transmission, for common/outputs.py; it doesn't change the run) """
    return join(make_T(pars, ctx), make_H(pars, ctx), make_S(pars, ctx), dict(analyzers=[ss.infection_log()]))


def make_sim(pars=None, ctx=None, sim_kwargs=None, **kwargs):
    """ HIVsim Malawi from its slot factories; `ctx` keys as in the module docstring, or as keywords; `sim_kwargs` go to sti.Sim (analyzers among them after the slots') """
    ctx = SimpleNamespace(**(dict(seed=1, stop=2021, verbose=1/12) | dict(ctx or {}) | kwargs))
    extra = dict(sim_kwargs or {})
    ctx.analyzers = extra.pop('analyzers', None)
    kw = join(*[globals()[f'make_{s}'](dict(pars or {}), ctx) for s in SLOTS])
    for k in LISTS: # Other modules given by the caller come after the slots'
        if k in extra:
            kw[k] = kw.get(k, []) + sc.tolist(extra.pop(k))
    return SIM(**kw, stop=ctx.stop, rand_seed=ctx.seed, verbose=ctx.verbose, **extra)

"""
Optima′ with its acts as a network (level 2: models/optima/v4/acts.py; analysis 34): the network gives each person
Optima's acts per year with each partner population; transmission over it gives level 1's expected infections on the
same people; with the switch off, Optima′ is level 1, unchanged; and with a measured mixing (the network swap's middle
step), the acts by population pair are the table's.

    pytest tests/test_optima_network.py    # env hp_v4; about a minute
"""
import sys
import hashlib
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
OPT = REPO / 'models' / 'optima' / 'v4'


def optima_components():
    """ Optima′'s components.py, by its path (as tests/test_optima_modules.py) """
    import importlib.util
    for p in (str(REPO), str(OPT)):
        if p in sys.path:
            sys.path.remove(p)
    sys.path[:0] = [str(OPT), str(REPO)] # Its flat imports (modules, acts, optima_prime) first
    if 'components_optima_test' not in sys.modules:
        spec = importlib.util.spec_from_file_location('components_optima_test', OPT / 'components.py')
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        sys.modules['components_optima_test'] = mod
    return sys.modules['components_optima_test']


def test_acts_by_population_pair():
    """ Edges counted over a run, by the person's population, the partner's population at the step's start and the
    act's type, equal Optima's acts per person per year × person-years (catches a wrong scaling to the step, the pair's
    direction swapped (Optima's acts don't balance between the two populations), or rows given the wrong type) """
    import starsim as ss
    oc = optima_components()
    import acts as oa, modules as om
    obs, exp = {}, {}

    class Count(ss.Analyzer):
        def start_step(self):
            super().start_step()
            self.pop0 = self.sim.people.optima_pop.raw.copy()

        def step(self):
            net = self.sim.networks.optima_acts
            e = net.edges
            key = (self.sim.people.optima_pop.raw[e.p2]*om.NP + self.pop0[e.p1])*3 + e.kind
            for k, c in zip(*np.unique(key, return_counts=True)):
                obs[k] = obs.get(k, 0) + c
            ppl = self.sim.people
            au = ppl.auids
            au = au[(au < net.n_start) & ~om.leaving(ppl, au, self.ti)]
            people = np.bincount(ppl.optima_pop.raw[au], minlength=om.NP)
            acts, _ = net.acts_now()
            for r in range(len(net.own)):
                k = (net.own[r]*om.NP + net.other[r])*3 + net.kind[r]
                exp[k] = exp.get(k, 0) + people[net.own[r]]*acts[r]/0.2*self.t.dt_year

    sim = oc.make_sim(seed=4, stop=1994, n_agents=20_000, network=True, analyzers=[Count()], outputs=False)
    sim.run()
    keys = [k for k in exp if exp[k] > 0]
    assert set(obs) <= set(keys)
    o, x = np.array([obs.get(k, 0) for k in keys]), np.array([exp[k] for k in keys])
    z = (o - x)/np.sqrt(x)
    assert abs(o.sum()/x.sum() - 1) < 0.005, (o.sum(), x.sum())
    assert np.abs(z).max() < 5, (keys[np.argmax(np.abs(z))], z.max(), z.min())
    big = x > 1000
    assert np.abs(o[big]/x[big] - 1).max() < 0.1


def test_expected_infections_match_level_1():
    """ On the same people each step, the expected infections over the network (Σ over the exposed of 1 − exp(−Σ
    hazards of their acts)) equal level 1's (Σ over susceptibles of 1 − exp(−rate·dt)), overall and for sex workers and
    clients (where `force` and `inhomo` are largest): catches a multiplier left out or applied twice, the per-act
    probability for the wrong direction, or partners' infectiousness from the wrong people """
    import starsim as ss
    oc = optima_components()
    import acts as oa, modules as om
    sums = dict(l1=np.zeros(om.NP), l2=np.zeros(om.NP))

    class Probe(oa.OptimaNetT):
        def start_step(self):
            om.OptimaT.start_step(self) # Level 1's rates, on the same people
            super().start_step()

        def step(self):
            if self.t.now('year') >= 1995:
                sim, ppl = self.sim, self.sim.people
                au = ppl.auids
                au = au[~om.leaving(ppl, au, self.ti)]
                sus = au[~self.hiv.infected.raw[au] & (au < self.n_start)]
                c = (self.circumcised.raw[sus] & ~ppl.female.raw[sus]).astype(int)
                pop = om.pop_of(sim, sus)
                sums['l1'] += np.bincount(pop, weights=-np.expm1(-self.rate[c, pop]*self.t.dt_year), minlength=om.NP)
                dst, src, hz = self.hazards()
                who, inv = np.unique(dst, return_inverse=True)
                tot = np.bincount(inv, weights=hz)
                sums['l2'] += np.bincount(om.pop_of(sim, who), weights=-np.expm1(-tot), minlength=om.NP)
            super().step()

    orig = oa.OptimaNetT
    oa.OptimaNetT = Probe
    try:
        sim = oc.make_sim(seed=5, stop=2001, n_agents=20_000, network=True, outputs=False)
    finally:
        oa.OptimaNetT = orig
    sim.run()
    l1, l2 = sums['l1'], sums['l2']
    assert l1.sum() > 500
    assert abs(l2.sum()/l1.sum() - 1) < 0.03, (l2.sum(), l1.sum())
    for p in (0, 1): # FSW, clients
        assert abs(l2[p]/l1[p] - 1) < 0.1, (p, l2[p], l1[p])


def digest(sim):
    h = hashlib.sha256()
    for k, r in sorted(sim.results.flatten().items()):
        h.update(k.encode())
        h.update(np.ascontiguousarray(np.asarray(r, float)).tobytes())
    h.update(np.asarray(sim.analyzers.outputs.df.values, float).tobytes() if len(sim.analyzers.outputs.df) else b'')
    return h.hexdigest()


def test_level_1_unchanged():
    """ With the switch off (the default), Optima′ has no network and OptimaT's force of infection, and gives the same
    run whether or not a level-2 sim was built and run first (catches the switch leaking through shared state) """
    oc = optima_components()
    import modules as om
    run = lambda **kw: oc.make_sim(seed=6, stop=1994, n_agents=5_000, **kw).run()
    a = run()
    assert not len(a.networks) and type(a.diseases.optima_t) is om.OptimaT
    b = run(network=True)
    assert len(b.networks) == 1 and len(b.analyzers.outputs.df) > 0
    assert digest(run()) == digest(a)


def test_measured_mixing():
    """ With a measured mixing (the network swap's middle step: models/optima/v4/measured_mixing.py), edges counted over
    a run by the person's population, the partner's population at the step's start and the act's kind, equal the
    table's acts per person-year (its types summed by kind, each calendar year's row) × person-years, and the edges'
    condom use equals the table's (acts-weighted): catches the table's rows misread (own and partner swapped, types
    mapped to the wrong kind), a wrong year, a wrong scaling to the step, or Optima's acts or condoms left in """
    import starsim as ss
    import pandas as pd
    oc = optima_components()
    import measured_mixing as mm, modules as om, poplabel as pl
    table = mm.load('all')
    table = table[table.year.between(1990, 1995)].assign(a=lambda d: d.own.map(pl.POPS.index), b=lambda d: d.other.map(pl.POPS.index),
                                                         k=lambda d: d.type.map(mm.KIND), c=lambda d: d.acts*d.condoms)
    rate = table.groupby(['year', 'a', 'b', 'k'])[['acts', 'c']].sum()
    obs, cobs, exp, cexp = {}, {}, {}, {}

    class Count(ss.Analyzer):
        def start_step(self):
            super().start_step()
            self.pop0 = self.sim.people.optima_pop.raw.copy()

        def step(self):
            net = self.sim.networks.optima_acts
            e = net.edges
            key = (self.sim.people.optima_pop.raw[e.p2]*om.NP + self.pop0[e.p1])*3 + e.kind
            for k, c, w in zip(*np.unique(key, return_counts=True), np.bincount(np.unique(key, return_inverse=True)[1], weights=e.condoms)):
                obs[k] = obs.get(k, 0) + c
                cobs[k] = cobs.get(k, 0) + w
            ppl = self.sim.people
            au = ppl.auids
            au = au[(au < net.n_start) & ~om.leaving(ppl, au, self.ti)]
            people = np.bincount(ppl.optima_pop.raw[au], minlength=om.NP)
            r = rate.loc[int(np.floor(self.t.now('year') + 1e-9))]
            for (a, b, k), (acts, c) in r.iterrows():
                key = (a*om.NP + b)*3 + k
                exp[key] = exp.get(key, 0) + people[a]*acts*self.t.dt_year
                cexp[key] = cexp.get(key, 0) + people[a]*c*self.t.dt_year

    sim = oc.make_sim(seed=4, stop=1995, n_agents=20_000, mixing=table.drop(columns=['a', 'b', 'k', 'c']), analyzers=[Count()], outputs=False)
    sim.run()
    keys = [k for k in exp if exp[k] > 0]
    assert set(obs) <= set(keys)
    o, x = np.array([obs.get(k, 0) for k in keys]), np.array([exp[k] for k in keys])
    z = (o - x)/np.sqrt(x)
    assert abs(o.sum()/x.sum() - 1) < 0.005, (o.sum(), x.sum())
    some = x > 25 # Many rows have few acts at this size; a normal z isn't right for them
    assert np.abs(z[some]).max() < 5, (np.array(keys)[some][np.argmax(np.abs(z[some]))], z[some].max(), z[some].min())
    assert abs(o[~some].sum()/x[~some].sum() - 1) < 0.05, (o[~some].sum(), x[~some].sum())
    big = x > 1000
    assert big.sum() > 20 and np.abs(o[big]/x[big] - 1).max() < 0.1
    co, cx = np.array([cobs.get(k, 0) for k in keys]), np.array([cexp[k] for k in keys])
    assert abs(co.sum()/cx.sum() - 1) < 0.01, (co.sum(), cx.sum())
    assert np.abs(co[big]/o[big] - cx[big]/x[big]).max() < 0.02

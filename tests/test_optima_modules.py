"""
Optima′ as agent modules (models/optima/v4/modules.py, components.py; analysis 26): the arithmetic each module took
from Optima′ declared gives the same numbers on the same people, and the runner's hybrid with every slot Optima′'s
is the modules' own sim.

    pytest tests/test_optima_modules.py    # env hp_v4; about a minute
"""
import sys
from pathlib import Path
import numpy as np
import pytest
REPO = Path(__file__).resolve().parents[1]
OPT = REPO / 'models' / 'optima' / 'v4'
sys.path[:0] = [str(REPO), str(OPT)]


def optima_components():
    """ Optima′'s components.py, by its path (EMOD′'s and HIVsim's files of the same name may be loaded in this process) """
    import importlib.util
    if 'components_optima_test' not in sys.modules:
        spec = importlib.util.spec_from_file_location('components_optima_test', OPT / 'components.py')
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        sys.modules['components_optima_test'] = mod
    if str(OPT) in sys.path:
        sys.path.remove(str(OPT))
    sys.path.insert(0, str(OPT)) # Its flat imports (modules, host, optima_prime) first
    return sys.modules['components_optima_test']


@pytest.fixture(scope='module')
def sim():
    oc = optima_components()
    sim = oc.make_sim(seed=2, stop=2008, n_agents=20_000)
    sim.run(until=2007.5) # With people diagnosed, in care, lost and on ART in each arm
    return sim


def declared_counts(sim):
    """ The modules' people as Optima′'s state counts (states × populations, people) """
    import optima_prime as opp, modules as om
    names = [s.replace('-', '_') for s in opp.load().settings['statelabels']]
    ppl, h = sim.people, sim.diseases.hiv
    au = ppl.auids
    pop, inf = ppl.optima_pop.raw[au], h.infected.raw[au]
    place, band = h.place.raw[au], h.band.raw[au]
    circ = ppl.circumcised.raw[au]
    y = np.zeros((len(names), om.NP))
    for i, n in enumerate(names):
        if n == 'susreg': m = ~inf & ~circ
        elif n == 'progcirc': m = ~inf & circ
        else:
            c, k = n.split('_')
            m = inf & (place == om.PLACES.index(c)) & (band == opp.CD4.index(k))
        y[i] = np.bincount(pop[m], minlength=om.NP)
    return names, y*sim.current_scale


def test_force_of_infection(sim):
    """ OptimaT's force of infection (by source: place × band, from H's infectiousness and effdx) equals optima_prime.Transmission's on the same people """
    import optima_prime as opp
    names, y = declared_counts(sim)
    sim.diseases.optima_t.start_step()
    tr = opp.Transmission(opp.load())
    tr.people = lambda s: y
    assert np.allclose(sim.diseases.optima_t.rate, tr.rates(sim), rtol=1e-10, atol=0)
    assert (tr.rates(sim) > 0).any()


def test_births_and_forcing(sim):
    """ OptimaDR's births (with MTCT and PMTCT) and population forcing equal optima_prime.Births' and agents.ForcePopsize's on the same people """
    import optima_prime as opp, agents as ag, modules as om
    names, y = declared_counts(sim)
    d = sim.demographics.optima_dr
    au = sim.people.auids
    cls, dx = d.places(au)
    pop, year, dt = d.optima_pop.raw[au], d.year(), d.t.dt_year
    orig = opp.state_counts, ag.counts
    try:
        opp.state_counts = ag.counts = lambda s, n, fresh=False: np.array([y[names.index(k)] for k in n])
        b = opp.Births(opp.load()).inflows(sim)
        fp = ag.ForcePopsize(opp.load())
        arrive_s, leave_s = fp.flows(sim)
    finally:
        opp.state_counts, ag.counts = orig
    mine = d.births(pop, cls, dx, year, sim.current_scale)
    for got, key in zip(mine, ['birth', 'birth_undx', 'birth_dx']):
        assert np.allclose(got, b[key], rtol=1e-10, atol=1e-9)
    y0 = np.bincount(cls*om.NP + pop, minlength=3*om.NP).reshape(3, om.NP)*sim.current_scale
    arrive, leave = d.forcing_flows(y0, year, dt)
    sus = np.array([n in ('susreg', 'progcirc') for n in names])
    hiv = ~sus & ~fp.art
    assert np.allclose(arrive[0], arrive_s[sus].sum(0)*dt) and np.allclose(arrive[1], arrive_s[hiv].sum(0)*dt)
    for cl, m in ((0, sus), (1, hiv)): # Departures: the same rate for each state of a class
        has = y[m] > 0
        assert np.allclose(np.broadcast_to(leave[cl], y[m].shape)[has], leave_s[m][has])


def test_births_per_mother(sim):
    """ The births per woman (`mtct()`, and each woman's population's rate and split) sum to Optima's births by kind and
    population (`births()`), so Poisson births per woman are Optima's Poisson births (catches births per mother that
    lose Optima's arithmetic, e.g. its PMTCT share or double count on ART) """
    import modules as om
    d = sim.demographics.optima_dr
    au = sim.people.auids
    cls, dx = d.places(au)
    pop, year, scale = d.optima_pop.raw[au], d.year(), sim.current_scale
    rates = om.at(d.rates, year, d.tvec)
    q = d.mtct(au, pop, cls, dx, year, scale)
    for pregnancy in (False, True):
        d.pregnancy = pregnancy
        if pregnancy:
            d.pmtct_share = lambda *a: 0.3
        q = d.mtct(au, pop, cls, dx, year, scale)
        per_mother = rates[pop]*scale # Births a year into each population, by mother
        kinds = [per_mother*(1 - q)[:, None], per_mother*(q*~dx)[:, None], per_mother*(q*dx)[:, None]]
        for mine, theirs in zip(kinds, d.births(pop, cls, dx, year, scale, au)):
            assert np.allclose(mine.sum(axis=0), theirs, rtol=1e-10, atol=1e-9)
    d.pregnancy = False
    del d.pmtct_share
    assert (q[cls == 2] > 0).all() and (q[cls == 0] == 0).all()


def test_h_interface():
    """ OptimaH has EmodH's interface: infect() starts only those without HIV, and a sexual route makes them the step's `sexual` (with their sources) once H steps """
    oc = optima_components()
    sim = oc.make_sim(seed=3, stop=1992, n_agents=5_000)
    sim.run(until=1991)
    h = sim.diseases.hiv
    au = sim.people.auids
    neg, pos = au[~h.infected.raw[au]][:5], au[h.infected.raw[au]][:3]
    h.start_step()
    got = h.infect(ss_uids(np.concatenate([neg, pos])), source=np.concatenate([pos[:1].repeat(5), pos]), route=np.zeros(8, int))
    assert set(got) == set(neg) and h.infected.raw[neg].all() and (h.band.raw[neg] == 0).all()
    h.step()
    assert set(h.sexual[0]) == set(neg) and (h.sexual[1] == pos[0]).all() and h.n_new == 5 and set(h.new_uids) == set(neg)
    assert (h.infectiousness(neg) > 0).all() and not h.on_art(neg).any()
    h.go_on_art(neg[:2])
    assert h.on_art(neg[:2]).all()
    h.go_off_art(neg[:2])
    assert not h.on_art(neg[:2]).any()


def ss_uids(x):
    import starsim as ss
    return ss.uids(x)


def test_runner_endpoint():
    """ The runner's hybrid with every slot Optima′'s is components.make_sim(), exactly """
    oc = optima_components()
    from common import swaps
    cfg = dict(stop=1993, pairs=dict(optima=[None]), models=dict(optima='models/optima/v4/components.py'))
    cell = swaps.cells(cfg)[0]
    a = swaps.build(dict(D='optima', T='optima', H='optima', S='optima', C='optima'), cell, cfg).run()
    b = oc.make_sim(seed=cell['seed'], stop=1993).run()
    assert swaps.differences(a, b) == []
    assert len(a.analyzers.outputs.df) > 0


def test_pregnancy_for_emod_cascade():
    """ EMOD's C on Optima′'s modules: Optima's D keeps a pregnancy record (off with Optima's own C), with pregnancies a
    year near Optima's births a year, and EMOD's ANC testing giving PMTCT per woman (catches a host that drops the
    pregnancy events, which left EMOD's ANC and PMTCT out of this hybrid) """
    import starsim as ss
    from common import swaps
    cfg = dict(stop=2003, pairs=dict(emod=[0], optima=[None]), models=dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py'))
    cell = swaps.cells(cfg)[0]
    opt = dict(D='optima', S='optima', T='optima', H='optima')
    assert not swaps.build(dict(opt, C='optima'), cell, cfg).init().demographics.optima_dr.pregnancy
    sim = swaps.build(dict(opt, C='emod'), cell, cfg)
    counts = dict(twelve=0, born=0, pmtct=0)

    class Count(ss.Analyzer):
        def step(self):
            d = self.sim.demographics.optima_dr
            if d.year() >= 1992: # After the first gestation
                counts['twelve'] += len(d.twelve_weeks)
                counts['born'] += len(d.born)
            counts['pmtct'] = max(counts['pmtct'], int((d.pmtct_until.raw[self.sim.people.auids] > d.year()).sum()))

    sim.pars.analyzers = list(sim.pars.analyzers) + [Count()]
    sim.run()
    assert abs(counts['twelve']/counts['born'] - 1) < 0.05, counts
    assert counts['pmtct'] > 0, counts


def test_pmtct_share_per_woman():
    """ A-ii (components.PREGNANCY = True): Optima's own C draws its PMTCT number per pregnant woman, and D's births read
    the mean efficacy among those past their 12-week visit, which once numpmtct covers every diagnosed pregnancy (2010
    on) is near Optima's own share × efficacy, 0.9 (catches averaging over pregnancies before the visit: about 0.6) """
    import starsim as ss
    oc = optima_components()
    oc.PREGNANCY = True
    try:
        sim = oc.make_sim(seed=1, stop=2012)
    finally:
        oc.PREGNANCY = None
    got = []

    class Share(ss.Analyzer):
        def step(self):
            d = self.sim.demographics.optima_dr
            if d.year() >= 2010:
                au = self.sim.people.auids
                cls, dx = d.places(au)
                got.append(d.pmtct_share(au, cls, dx, d.year()))

    sim.pars.analyzers = list(sim.pars.analyzers) + [Share()]
    sim.run()
    assert sim.demographics.optima_dr.pregnancy
    assert 0.8 < np.mean(got) <= 0.9, np.mean(got)


def test_births_keep_optima_mtct_on_art():
    """ With the pregnancy record, mothers on ART keep Optima's MTCT whatever the cascade's PMTCT, as Optima's own births
    give them once numpmtct covers every diagnosed pregnancy (2 × pmtcteff); the cascade's PMTCT only acts on diagnosed
    mothers not on ART (catches mothers on ART losing their protection when the cascade gives no PMTCT, e.g. Option B+) """
    optima_components()
    import modules as om, optima_prime as opp
    d = om.OptimaDR.__new__(om.OptimaDR)
    b = opp.Births(om.ref())
    d.rates, d.effmtct, d.pmtcteff, d.numpmtct, d.tvec = b.rates, b.effmtct, b.pmtcteff, b.numpmtct, om.ref().simpars['tvec']
    mother = int(np.flatnonzero(om.at(d.rates, 2015, d.tvec).sum(axis=1))[0])
    pop, cls, dx = np.full(10, mother), np.full(10, 2), np.ones(10, bool) # Ten diagnosed mothers, all on ART
    d.pregnancy = False
    _, _, optima = d.births(pop, cls, dx, 2015, 1.0)
    d.pregnancy, d.pmtct_share = True, lambda *a: 0.0 # The cascade gives no PMTCT
    _, _, record = d.births(pop, cls, dx, 2015, 1.0)
    assert np.allclose(record, optima) and optima.sum() > 0

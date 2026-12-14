"""
The disease swap's seeding (S) and transmission (T) between EMOD′ and Optima′ (analysis 37; common/swaps/README.md):
Optima's S with its own shares given explicitly is Optima′ unchanged; each model's S places the other's 1990 state
on its people exactly by population; Optima's T over EMOD′'s network reads every discordant act both ways; EMOD's T
over Optima′'s one-off contacts reads each act one way only, with EMOD's STI flag at EMOD′'s prevalence. (A trivial
S and T swap within EMOD′ is common/swaps/tests/test_runner.py::test_emod_trivial_swap_st.)

    pytest tests/test_st_swap.py    # env hp_v4; about a minute
"""
import sys
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / 'models' / 'emod' / 'v4'), str(REPO)]
sys.path.append(str(REPO / 'models' / 'optima' / 'v4')) # After EMOD′'s folder (both have an extract_cascade), for modules, poplabel, measured_state
import harness # noqa: E402,F401 (first, as common/swaps/tests/test_runner.py)
from common import swaps # noqa: E402

MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py')
E = dict(D='emod', RN='emod', S='emod', T='emod', H='emod', C='emod')
O = dict(D='optima', N='optima', S='optima', T='optima', H='optima', C='optima', network=True, n_agents=20_000)


def build(choice, stop):
    cfg = dict(models=MODELS, pairs=dict(emod=[0]), stop=stop, burnin=False)
    return swaps.build(choice, swaps.cells(cfg)[0], cfg)


def counts(pop, state, npop, nstate):
    out = np.zeros((nstate, npop))
    np.add.at(out, (state, pop), 1)
    return out


def test_optima_s_own_shares_identity():
    """ OptimaS given Optima's own 1990 shares (states × populations) is Optima′ exactly (catches the shares' orientation or order) """
    import modules as om
    a = build(O, 1993)
    b = build(O, 1993)
    p0 = om.ref().raw['people'][:, :, 0]
    s, = [i for i in b.pars.interventions if isinstance(i, om.OptimaS)]
    s.shares = p0/p0.sum(axis=0)
    a.run(); b.run()
    assert swaps.differences(a, b) == []


def test_emod_s_in_optima_places_measured_state():
    """ EMOD′'s S on Optima′'s people: each population's agents in each state (place × CD4 band) are EMOD′'s measured
    share of it, to within one agent from rounding """
    import measured_state as ms
    import poplabel as pl
    sim = build(dict(O, S='emod'), 1991)
    sim.init()
    shares, _ = ms.load(0)
    h, ppl = sim.diseases.hiv, sim.people
    au = ppl.auids
    pop = ppl.optima_pop.raw[au]
    inf = h.infected.raw[au]
    state = np.where(inf, 2 + (h.place.raw[au] - 1)*len(ms.CD4) + h.band.raw[au], 0) # Optima's place order (undx, dx, care, lost, svl, usvl) as modules.py
    order = [ms.STATES.index(f'{p}-{b}') for p in ['undx', 'dx', 'care', 'lost', 'svl', 'usvl'] for b in ms.CD4]
    state = np.where(inf, np.array([0, 1] + order)[state], 0)
    got = counts(pop, state, len(pl.POPS), len(ms.STATES))
    import pandas as pd # The measured table as stored, read here directly (not through measured_state.load)
    t = pd.read_csv(ms.TABLE, dtype={'set': str})
    t = t[(t.set == '0') & (t.state != 'sti')].pivot_table(index='state', columns='pop', values='share', aggfunc='first')
    t = t.reindex(index=ms.STATES, columns=pl.POPS).fillna(0).to_numpy().copy()
    t[0, t.sum(axis=0) == 0] = 1 # MSM: none in EMOD′
    assert np.allclose(t, shares)
    want = t*np.bincount(pop, minlength=len(pl.POPS))[None, :]
    assert np.abs(got - want).max() <= 1 + 1e-9, np.abs(got - want).max()
    assert got[2:].sum() > 100 and got[2:].sum() == inf.sum()


def test_optima_s_in_emod():
    """ Optima's S on EMOD′'s people: no HIV before 1990 (EMOD's seeding off), traditional circumcision kept, and at
    1990.0 each population's infected agents by state are Optima's 1990 shares of it, to within one agent """
    import modules as om
    import poplabel as pl
    sim = build(dict(E, S='optima'), 1991)
    sim.init()
    sim.run(until=1989.9)
    h, ppl = sim.diseases.hiv, sim.people
    assert h.infected.raw[ppl.auids].sum() == 0
    assert (ppl.circumcised.raw[ppl.auids] & ~ppl.female.raw[ppl.auids]).sum() > 100
    sim.run(until=1990.0)
    au = ppl.auids
    pop = pl.emod_label(sim, au)
    inf = h.infected.raw[au]
    p0 = om.ref().raw['people'][:, :, 0]
    n = np.bincount(pop, minlength=len(pl.POPS))
    want = (p0/p0.sum(axis=0))[2:].sum(axis=0)*n
    got = np.bincount(pop[inf], minlength=len(pl.POPS))
    assert np.abs(got - want).max() <= 2*len(om.opp.CD4)*6, np.abs(got - want).max() # Within one agent per state
    assert abs(got.sum() - want.sum()) <= 20 and got.sum() > 1000


def test_optima_t_on_emod_reads_both_ways():
    """ Optima's T over EMOD′'s network: a hazard for every discordant edge with acts, from whichever side is infected
    (catches reading only p1 → p2, which leaves women never infecting men) """
    sim = build(dict(E, T='optima'), 1996)
    sim.init()
    sim.run(until=1995)
    t, ppl = sim.diseases.optima_t, sim.people
    dst, src, hz = t.hazards()
    e = sim.networks.emodnet.edges
    p1, p2, acts = np.asarray(e.p1), np.asarray(e.p2), np.asarray(e.acts)
    inf = sim.diseases.hiv.infected.raw
    n = t.n_start
    ok = (p1 < n) & (p2 < n) & (acts > 0)
    fwd, back = ok & inf[p1] & ~inf[p2], ok & inf[p2] & ~inf[p1]
    from modules import leaving
    expect = set(zip(p1[fwd], p2[fwd])) | set(zip(p2[back], p1[back]))
    expect = {(s, d) for s, d in expect if t.rel[s] > 0 and not leaving(ppl, np.array([d]), t.ti)[0]}
    assert set(zip(src, dst)) == expect
    assert ppl.female.raw[dst].any() and (~ppl.female.raw[dst]).any()
    assert np.all(hz > 0)


def test_emod_t_on_acts_reads_one_way():
    """ EMOD's T over Optima′'s one-off contacts: only the partner (p1) infects the person whose act it is (p2), each
    act once; and EMOD's STI flag among adults is at EMOD′'s 1990 prevalence (catches acts read both ways, which
    doubles them, and a flag never drawn) """
    import measured_state as ms
    import poplabel as pl
    sim = build(dict(O, T='emod'), 1993)
    sim.init()
    sim.run(until=1992)
    t, ppl = sim.diseases.emodt, sim.people
    a = t.acts()
    e = sim.networks.optima_acts.edges
    p1, p2 = np.asarray(e.p1), np.asarray(e.p2)
    inf = sim.diseases.hiv.infected.raw
    assert set(zip(np.asarray(a['src']), np.asarray(a['dst']))) == set(zip(p1[inf[p1] & ~inf[p2]], p2[inf[p1] & ~inf[p2]]))
    assert len(a['idx']) == (inf[p1] & ~inf[p2]).sum() > 0
    au = ppl.auids
    adult = au[(ppl.age.raw[au] >= 20) & (ppl.age.raw[au] < 50)]
    _, sti = ms.load(0)
    want = np.mean(sti[ppl.optima_pop.raw[adult]])
    assert abs(ppl.sti.raw[adult].mean() - want) < 0.02, (ppl.sti.raw[adult].mean(), want)
    assert 0.15 < want < 0.3

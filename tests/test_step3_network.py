"""
The network swap's step 3 (analysis 39): EMOD′'s network on Optima′'s people (the runner's N=emod on Optima′'s D;
models/emod/v4/on_optima.py, `EmodNetworkOnOptima`) with Optima's T over it (models/optima/v4/acts.py, `OptimaNetT`).

- Its realised partnerships follow EMOD′'s own network's rules: by type, against EMOD′'s own run in the same years
  (models/emod/v4/network_stats.py), conditioned on sex, age band and Risk where the rate depends on who people are.
- EMOD's Risk is Optima's sex work, and the network's bookkeeping holds on Optima's D, whose arrivals are copies of
  residents.
- Optima's T over it: each partnership-step's hazard is acts × the per-act hazard, both ways.

    pytest tests/test_step3_network.py    # env hp_v4; about a minute

Each sim runs in its own process (`python tests/test_step3_network.py <case> <file>`), since EMOD′'s and Optima′'s
folders have modules of the same name.
"""
import sys
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py')
WINDOW = (1992, 1996) # Statistics over these years (the hybrid starts in 1990, after the network's warm-up)
N_AGENTS = 20_000


def hybrid(stop, n_agents=N_AGENTS, seed=1):
    """ Optima′ on level 2 with EMOD′'s network (analysis 39's N3), set 0, built by the runner (unrun) """
    sys.path.insert(0, str(REPO))
    from common import swaps
    h = dict(D='optima', N='emod', S='optima', T='optima', H='optima', C='optima', network=True, n_agents=n_agents)
    cfg = dict(hybrids=[h], pairs={'emod': [0]}, seeds=1, stop=stop, models=MODELS, burnin=False)
    return swaps.build(h, dict(swaps.cells(cfg)[0], seed=seed), cfg, outputs=False)


def case_stats(which, out):
    """ Partnership statistics over WINDOW: EMOD′'s own (its network, without HIV) or the hybrid; written to `out`. For
    the hybrid, also the checks at the end: Risk against Optima's populations, and the network's counts against its edges and queue """
    sys.path.insert(0, str(REPO))
    from common import swaps
    ec = swaps.runner.load_model('emod', MODELS['emod'])
    import network_stats as ns
    st = ns.PartnerStats(*WINDOW)
    if which == 'emod':
        sim = ec.make_sim(ec.pars(0), seed=1, stop=WINDOW[1], hiv=False, cascade=None, analyzers=[st])
    else:
        sim = hybrid(WINDOW[1])
        sim.pars.analyzers = [st]
    sim.run()
    df = sim.analyzers.partnerstats.table()
    if which == 'hybrid':
        import poplabel as pl
        ppl, net = sim.people, sim.networks.emodnet
        au = ppl.auids
        pop = ppl.optima_pop.raw[au]
        high = ppl.risk.raw[au] == 2
        alive = np.zeros(len(ppl.alive.raw), bool)
        alive[au] = True
        checks = dict(risk_is_sex_work=bool(np.array_equal(high, (pop == pl.FSW) | (pop == pl.CLIENTS))),
                      rel_counts=int(net.n.raw[au].sum()) - 2*len(net), queue_counts=int(net.q.raw[au].sum()) - len(net.queue.uid),
                      edges_alive=bool(alive[net.edges.p1].all() and alive[net.edges.p2].all()))
        pd.Series(checks).to_json(str(out) + '.checks.json')
    df.to_csv(out, index=False)


def case_hazards(out):
    """ On the hybrid after a few years, edges set by hand: (infected man, susceptible woman, 3 acts) and (susceptible man,
    infected woman, 2 acts), each with a condom share; OptimaNetT's hazards for them against the per-act formula """
    sim = hybrid(1994, n_agents=5_000)
    sim.run(until=1993.5)
    t, ppl, net = sim.diseases.optima_t, sim.people, sim.networks.emodnet
    au = ppl.auids
    au = au[au < t.n_start]
    inf = t.hiv.infected.raw[au] & (t.rel[au] > 0)
    f = ppl.female.raw[au]
    from modules import leaving
    ok = ~leaving(ppl, au, t.ti)
    im, iw = au[inf & ~f & ok][0], au[inf & f & ok][0]
    sw, sm = au[~inf & f & ok & ~t.hiv.infected.raw[au]][0], au[~inf & ~f & ok & ~t.hiv.infected.raw[au]][0]
    e = net.edges
    keep = dict(e)
    e.p1, e.p2 = np.array([im, sm]), np.array([sw, iw])
    e.acts, e.condoms = np.array([3.0, 2.0]), np.array([0.25, 0.5])
    dst, src, hz = t.hazards()
    from modules import pop_of
    male = ~ppl.female.raw
    rows = []
    for d, s, a, c in ((sw, im, 3, 0.25), (sm, iw, 2, 0.5)):
        q = t.pertrans[int(male[d]), int(male[s])]*(1 - c*t.effcondom)*t.rel[s]
        circ = int(t.circumcised.raw[d] and male[d])
        expected = a*-np.log1p(-q)*t.mult[pop_of(sim, np.array([d]))[0], circ]
        got = hz[(dst == d) & (src == s)]
        rows.append(dict(dst=d, src=s, expected=expected, got=got.sum() if len(got) else np.nan, n=len(got)))
    for k, v in keep.items():
        e[k] = v
    pd.DataFrame(rows).assign(total=len(hz)).to_csv(out, index=False)


def run_case(tmp, *args):
    out = tmp / ('_'.join(args) + '.csv')
    subprocess.run([sys.executable, __file__, *args, str(out)], check=True, cwd=REPO)
    return out


@pytest.fixture(scope='module')
def stats(tmp_path_factory):
    tmp = tmp_path_factory.mktemp('step3')
    e, h = run_case(tmp, 'stats', 'emod'), run_case(tmp, 'stats', 'hybrid')
    return pd.read_csv(e), pd.read_csv(h), pd.read_json(str(h) + '.checks.json', typ='series')


def standardised(e, h, rate, types, weight='py', risks=(0, 1, 2)):
    """ The hybrid's rate over EMOD′'s, each by sex × band × Risk, combined with EMOD′'s weights (its person-years or new partnerships), by type """
    sys.path.insert(0, str(REPO / 'models' / 'emod' / 'v4'))
    import network_stats as ns
    se, sh = ns.summary(e[e.risk.isin(risks)], ['sex', 'band', 'risk']), ns.summary(h[h.risk.isin(risks)], ['sex', 'band', 'risk'])
    out = {}
    for t in types:
        a, b = se.xs(t, level='type'), sh.xs(t, level='type')
        w = a[weight]
        ok = np.isfinite(a[rate]) & np.isfinite(b[rate]) & (w > 0)
        out[t] = np.average(b[rate][ok], weights=w[ok])/np.average(a[rate][ok], weights=w[ok])
    return out


SHORT = ['TRANSITORY', 'INFORMAL'] # Their history is short beside the warm-up (durations of about 1 and 2 years), so their numbers are settled by 1992
ALL = SHORT + ['MARITAL', 'COMMERCIAL']


def test_rules_per_partnership(stats):
    """ What happens inside a partnership, which doesn't depend on who forms it: durations drawn, acts per partnership-year
    (and per commercial partnership: a forced first act), condom share; catches a wrong step conversion (EMOD's days to
    Optima′'s step), coital rates or condom use by the wrong type or node """
    e, h, _ = stats
    dur = standardised(e, h, 'dur_years', ALL, weight='new')
    assert all(abs(v - 1) < 0.06 for v in dur.values()), dur
    acts = standardised(e, h, 'acts_per_rel_year', ['TRANSITORY', 'INFORMAL', 'MARITAL'], weight='new', risks=(0, 1))
    assert all(abs(v - 1) < 0.1 for v in acts.values()), acts
    per = {}
    for d in (e, h):
        c = d[d.type == 'COMMERCIAL']
        per[len(per)] = c.acts.sum()/c.new.sum()
    assert abs(per[1]/per[0] - 1) < 0.05, per
    cond = standardised(e, h, 'condom_share', ALL, weight='new')
    assert all(abs(v - 1) < 0.1 for v in cond.values()), cond # Condom use differs 2-9 fold between types; by node it differs less, and nodes' shares of partnerships drift a little in EMOD′'s own run


def test_formation_by_who(stats):
    """ Who forms partnerships, conditioned on sex, age band and Risk: new transitory and informal partnerships per
    person-year (LOW and MEDIUM; their numbers don't depend on the long history the warm-up lacks), and commercial ones
    per sex worker; catches ages, sexes or Risk not reaching the network (e.g. sex work not read from Optima's
    populations), or rates set from the wrong population """
    e, h, _ = stats
    new = standardised(e, h, 'new_per_py', SHORT, risks=(0, 1))
    assert all(abs(v - 1) < 0.3 for v in new.values()), new # 1.04-1.29 in analysis 39's runs: the formation rates are set by EMOD's rule from Optima′'s population
    per = standardised(e, h, 'per_person', SHORT, risks=(0, 1))
    assert all(abs(v - 1) < 0.2 for v in per.values()), per
    fsw = [d[(d.type == 'COMMERCIAL') & (d.sex == 'f') & (d.risk == 2)] for d in (e, h)]
    r = [x.new.sum()/x.py.sum() for x in fsw]
    assert abs(r[1]/r[0] - 1) < 0.25, r


def test_bookkeeping(stats):
    """ Risk HIGH is exactly Optima's FSW and Clients; relationship and queue counts equal the edges and the queue, and
    every edge is between people alive, after a run with Optima's arrivals (copies of residents): catches the copies
    taking their donors' relationships or queue entries """
    _, _, c = stats
    assert c['risk_is_sex_work']
    assert c['rel_counts'] == 0 and c['queue_counts'] == 0, c
    assert c['edges_alive']


def test_hazards_both_ways_with_acts(tmp_path):
    """ Optima's T over EMOD′'s partnerships: each direction's hazard is acts × the per-act hazard (per-act probability for
    the sexes × condoms × the source's infectiousness × the exposed person's multipliers); catches acts ignored or one
    direction dropped """
    d = pd.read_csv(run_case(tmp_path, 'hazards'))
    assert (d.n == 1).all(), d
    assert np.allclose(d.got, d.expected, rtol=1e-12), d
    assert (d.total == 2).all(), d


if __name__ == '__main__':
    if sys.argv[1] == 'stats':
        case_stats(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'hazards':
        case_hazards(sys.argv[2])

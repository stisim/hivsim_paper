"""
Common random numbers in EMOD′ and Optima′: an agent's draws don't depend on who else is there. Two copies of a sim
part way through, one with a person removed who has no partners and is in no queue (a woman over 60): over the next
steps, everyone else draws the same, so their states stay the same (deaths, pregnancies, Risk and debut, populations,
infections, CD4 bands, ART). Aggregate rules (Optima's force of infection and population forcing from the counts, the
table cascade's targets) see one person fewer, which may flip a draw near its threshold, so a few may differ; with
draws by position (before analyses/41_crn_safe), most of those after the removed person in UID order do.

    pytest tests/test_crn.py    # env hp_v4

Each model runs in its own process (`python tests/test_crn.py <model>`), since the two have modules of the same name.
"""
import sys
import subprocess
from pathlib import Path
import numpy as np
import pytest

repo = Path(__file__).resolve().parents[1]
STEPS = 4 # Steps after the removal
MAX_SHARE = 0.002 # The share of everyone else whose state may differ


def states(sim, model):
    """ Each agent's states that its own draws decide, by UID """
    p = sim.people
    out = dict(alive=p.alive.raw, hiv=sim.diseases.hiv.infected.raw)
    if model == 'emod':
        out.update(preg=np.nan_to_num(sim.demographics.emoddemog.preg_days.raw, nan=-1), risk=p.risk.raw, debut=sim.networks.emodnet.debut.raw,
                   queue=sim.networks.emodnet.q.raw.sum(axis=1), prog=np.nan_to_num(sim.diseases.hiv.prognosis.raw, nan=-1), art=sim.diseases.hiv.art.raw)
    else:
        out.update(pop=p.optima_pop.raw, band=sim.diseases.hiv.band.raw, place=sim.diseases.hiv.place.raw)
    return out


def make(model):
    sys.path.insert(0, str(repo))
    if model == 'emod':
        sys.path.insert(0, str(repo / 'models' / 'emod' / 'v4'))
        import harness
        sim, year = harness.make_sim(0, seed=3, stop=2010, hiv=True, cascade=True, condensed=True), 2006
    else:
        sys.path.insert(0, str(repo / 'models' / 'optima' / 'v4'))
        import components
        sim, year = components.make_sim(seed=3, stop=2010, n_agents=20_000), 2006
    sim.init()
    while sim.t.now('year') < year:
        sim.run_one_step()
    return sim


def check(model):
    """ The share of agents (other than the one removed) whose states differ after STEPS steps; prints it """
    import sciris as sc
    import starsim as ss
    a = make(model)
    b = sc.dcp(a)
    p = b.people
    au = p.auids
    old = au[p.female.raw[au] & (p.age.raw[au] > 60)]
    if model == 'emod':
        net = b.networks.emodnet
        old = old[(net.n.raw[old].sum(axis=1) == 0) & (net.q.raw[old].sum(axis=1) == 0)]
    x = old[len(old)//4] # Someone with no partners, early in UID order (so with draws by position, most draws after hers shift)
    with ss.options.context(warnings='ignore'):
        p.request_death(ss.uids([x])) # Between steps, so she dies at the next
    for _ in range(STEPS):
        a.run_one_step()
        b.run_one_step()
    n = min(len(a.people.alive.raw), len(b.people.alive.raw))
    keep = np.zeros(n, bool)
    keep[au] = True # Those there at the removal
    keep[x] = False
    differ = np.zeros(n, bool)
    sa, sb = states(a, model), states(b, model)
    for k in sa:
        differ |= sa[k][:n] != sb[k][:n]
    share = differ[keep].mean()
    print(f'{model}: removed {x}; {differ[keep].sum()} of {keep.sum()} others differ ({share:.4%})')
    return share


@pytest.mark.parametrize('model', ['emod', 'optima'])
def test_untouched_agents_draw_the_same(model):
    r = subprocess.run([sys.executable, __file__, model], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]
    print(r.stdout.strip().splitlines()[-1])


if __name__ == '__main__':
    share = check(sys.argv[1])
    sys.exit(int(share > MAX_SHARE))

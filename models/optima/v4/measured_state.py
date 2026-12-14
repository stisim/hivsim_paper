"""
EMOD′'s epidemic in 1990 on Optima's populations: the seeding swap (S) into Optima′. Optima's S is its state in 1990
(`modules.OptimaS`: each population's shares of its 38 states); EMOD′'s S seeds Risk HIGH in 1980.85, and its 1990
state follows from that and its 1980s. So EMOD′'s S on Optima′'s people is EMOD′'s state in 1990 in Optima's terms,
measured on EMOD′'s own runs (`State`), stored in `emod_state_1990.csv` (`table()`) and given to
`OptimaS(shares=load(pid))`. The same runs give each population's share with EMOD's STI co-infection flag, which
EMOD′'s T reads on Optima′'s people (models/emod/v4/st_on_optima.py).

How it is counted (`State`, an analyzer on an EMOD′ sim; it draws no random numbers, so the run is unchanged), at the
end of the step that ends at `YEAR` (EMOD′'s monthly step from 1989.92; Optima′ starts at 1990.0):
- each agent's Optima population (poplabel.emod_label: sex, 5-year age band, current sex work by Risk HIGH);
- each infected agent's CD4 band as Optima's (acute while in EMOD's acute stage, else by CD4 count: > 500, 350-500,
  200-350, 50-200, < 50) and place: on ART, svl (the cascade's suppressive arm) or usvl; diagnosed and ever on ART,
  lost; diagnosed, dx; else undx. EMOD′'s cascade keeps no place in care apart from these, so `care` is empty;
- everyone else is `susreg` (Optima's `progcirc` is empty in 1990, and circumcision stays with D's model);
- the STI flag (`people.sti`), as a share of each population.

The table: one row per EMOD′ parameter set (`set`; `all` pooled), population (`pop`) and state (`state`: Optima's 38
state labels, plus `sti`), with `share` (Σ agents in the state / Σ agents in the population, over the set's runs) and
`n` (agents in the population, summed over runs).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import starsim as ss
import poplabel as pl

HERE = Path(__file__).resolve().parent
TABLE = HERE / 'emod_state_1990.csv'
YEAR = 1990.0
NP = len(pl.POPS)
CD4 = ['acute', 'gt500', 'gt350', 'gt200', 'gt50', 'lt50'] # optima_prime.CD4
PLACES = ['undx', 'dx', 'care', 'lost', 'usvl', 'svl'] # The order of Optima's state labels
STATES = ['susreg', 'progcirc'] + [f'{p}-{b}' for p in PLACES for b in CD4]


def state_of(sim, uids):
    """ Each one's Optima state (index into STATES) on EMOD′'s people (see the module docstring) """
    h = sim.diseases.hiv
    inf = h.infected.raw[uids]
    cd4 = h.cd4(uids)
    band = np.where(h.stage.raw[uids] == 0, 0, np.select([cd4 > 500, cd4 > 350, cd4 > 200, cd4 > 50], [1, 2, 3, 4], 5)) # EMOD's stage 0 is acute (hiv.ACUTE)
    on = h.on_art(uids)
    dx = h.diagnosed.raw[uids]
    arm = sim.people.arm.raw[uids] if 'arm' in sim.people.states else np.ones(len(uids), int)
    place = np.select([on & (arm == 1), on, dx & h.ever_art.raw[uids], dx], [PLACES.index('svl'), PLACES.index('usvl'), PLACES.index('lost'), PLACES.index('dx')], PLACES.index('undx'))
    return np.where(inf, 2 + place*len(CD4) + band, 0)


class State(ss.Analyzer):
    """ EMOD′'s state at YEAR by Optima population: `counts` (populations × STATES), `sti` and `n` (populations) """
    def __init__(self, year=YEAR, name='state', **kwargs):
        super().__init__(name=name, **kwargs)
        self.year = year
        self.counts, self.sti, self.n = np.zeros((NP, len(STATES))), np.zeros(NP), np.zeros(NP)
        self.done = False
        return

    def step(self):
        end = self.t.now('year') + self.t.dt_year # The end of this step
        if self.done or end < self.year - 0.5*self.t.dt_year:
            return
        self.done = True
        sim = self.sim
        au = sim.people.auids
        pop = pl.emod_label(sim, au)
        np.add.at(self.counts, (pop, state_of(sim, au)), 1)
        self.sti = np.bincount(pop, weights=sim.people.sti.raw[au].astype(float), minlength=NP)
        self.n = np.bincount(pop, minlength=NP).astype(float)
        self.measured_at = end
        return


def table(runs):
    """ The table from {set: [State's (counts, sti, n), ...]} (see the module docstring), with `all` pooled """
    rows = []
    sets = dict(runs, all=[r for v in runs.values() for r in v])
    for s, v in sets.items():
        counts, sti, n = (sum(r[k] for r in v) for k in range(3))
        den = np.maximum(n, 1e-300)
        for p, name in enumerate(pl.POPS):
            for k, st in enumerate(STATES):
                if counts[p, k] > 0:
                    rows.append(dict(set=str(s), pop=name, state=st, share=counts[p, k]/den[p], n=int(n[p])))
            rows.append(dict(set=str(s), pop=name, state='sti', share=sti[p]/den[p], n=int(n[p])))
    return pd.DataFrame(rows)


def load(pid='all', path=TABLE):
    """ The shares for OptimaS (states × populations, in Optima's state order) for EMOD′ set `pid`, and the STI share by
    population for a flag drawn once at 15 and kept (below 20, the share at 20-49 of the same sex) """
    df = pd.read_csv(path, dtype={'set': str})
    df = df[df.set == str(pid)]
    assert len(df), f'No measured state for set {pid!r} in {path}'
    shares = np.zeros((len(STATES), NP))
    s = df[df.state != 'sti']
    shares[s.state.map(STATES.index).to_numpy(), s['pop'].map(pl.POPS.index).to_numpy()] = s.share.to_numpy()
    empty = shares.sum(axis=0) == 0 # Populations with no one in EMOD′ (MSM): no one infected
    shares[0, empty] = 1
    t = df[df.state == 'sti']
    sti = np.zeros(NP)
    sti[t['pop'].map(pl.POPS.index).to_numpy()] = t.share.to_numpy()
    n = df.groupby('pop').n.first().reindex(pl.POPS).fillna(0).to_numpy()
    for sex in 'FM': # The flag is drawn at debut and kept: below 20 (not all debuted), the share at 20-49 of the same sex
        older = [pl.POPS.index(f'{sex}{a}-{a+4}') for a in range(20, 50, 5)]
        sti[[pl.POPS.index(f'{sex}{a}-{a+4}') for a in range(0, 20, 5)]] = np.average(sti[older], weights=n[older])
    return shares, sti

"""
A minimal stand-in for Synthesis′'s disease (`hiv`, docs/synthesis/core_interfaces.md) for testing the network and
transmission parts: the contract's states (`infected`, `vl`, `primary`, `onart`, `naive`, and `registd`, which in
Synthesis′ is the cascade's) and methods (`vl_band`, `infectiousness`, `infect`), with no natural history. People
15–64 start infected with a given prevalence, a VL band drawn from `bands`, diagnosed and on ART with given shares;
those with 4 or more new partners then, if `prev_active` is given, with that prevalence and VL bands `bands_active`.
With `fixed=True`, `infect()` only counts, so the population (and its prevalence) stays as it started.
"""
import sys
from pathlib import Path
import numpy as np
import starsim as ss

SYN = Path(__file__).resolve().parents[1] / 'models' / 'synthesis' / 'v4'
if str(SYN) not in sys.path:
    sys.path.insert(0, str(SYN))

VL_MID = np.array([2.0, 3.2, 4.2, 5.2, 6.0]) # A log10 VL inside each band 1–5


class MockHIV(ss.Disease):
    def __init__(self, prev=0.15, prev_active=None, bands=(0.3, 0.1, 0.2, 0.2, 0.15, 0.05), bands_active=None, p_diag=0.5, p_art=0.6, fixed=True, name='hiv', seed_offset=3301, **kwargs):
        super().__init__(name=name, **kwargs)
        self.bands_active = np.array(bands_active if bands_active is not None else bands)
        self.prev, self.prev_active, self.bands, self.p_diag, self.p_art, self.fixed, self.seed_offset = prev, prev_active, np.array(bands), p_diag, p_art, fixed, seed_offset
        self.define_states(
            ss.BoolArr('infected', default=False), ss.FloatArr('vl'), ss.BoolArr('primary', default=False),
            ss.BoolArr('onart', default=False), ss.BoolArr('naive', default=True), ss.BoolArr('registd', default=False),
        )
        self.n_infected = []
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng(sim.pars.rand_seed + self.seed_offset)
        return

    def init_post(self):
        super().init_post()
        ppl, rng = self.sim.people, self.rng
        au = ppl.auids
        age = ppl.age.raw[au]
        p = np.full(len(au), self.prev)
        active = np.zeros(len(au), bool)
        if self.prev_active is not None:
            active = self.sim.networks.synth_partners.newp.raw[au] >= 4
            p[active] = self.prev_active
        inf = (age >= 15) & (age < 65) & (rng.random(len(au)) < p)
        u, act = au[inf], active[inf]
        self.infected[u] = True
        b = 1 + np.where(act, rng.choice(6, size=len(u), p=self.bands_active/self.bands_active.sum()), rng.choice(6, size=len(u), p=self.bands/self.bands.sum()))
        self.primary[u] = b == 6
        self.vl[u] = np.where(b == 6, 6.0, VL_MID[np.minimum(b, 5) - 1])
        reg = rng.random(len(u)) < self.p_diag
        art = reg & (rng.random(len(u)) < self.p_art)
        ever = art | (reg & (rng.random(len(u)) < 0.3)) # Some diagnosed off ART have been on it
        self.registd[u] = reg
        self.onart[u] = art
        self.naive[u] = ~ever
        return

    def vl_band(self, uids, lag=1): # No natural history: the same with either lag
        vl, prim = self.vl.raw[uids], self.primary.raw[uids]
        return np.where(prim, 6, 1 + np.searchsorted([2.7, 3.7, 4.7, 5.7], vl, side='right'))

    def infectiousness(self, uids):
        mu = np.array([0.0, 0.01, 0.03, 0.06, 0.10, 0.16])
        sd = np.array([0.000025, 0.0025, 0.0075, 0.015, 0.025, 0.075])
        b = self.vl_band(uids) - 1
        return np.maximum(0, mu[b] + sd[b]*self.rng.standard_normal(len(b)))

    def infect(self, uids, source=None, route=None):
        self.n_infected.append((self.ti, len(uids)))
        if self.fixed:
            return
        self.infected[uids] = True
        self.primary[uids] = True
        self.vl[uids] = 6.0
        return

    def step_state(self):
        """ Primary lasts one step """
        if not self.fixed:
            p = self.primary.uids
            self.primary[p] = False
            self.vl[p] = 4.5
        return


def make_sim(n=20_000, mode='proportional', seed=1, start=1990, steps=40, net_pars=None, t_pars=None, hiv=None, expected=False, analyzers=(), **kw):
    """ A sim of the network and transmission parts over a mock disease, people of fixed ages 0–75 """
    import synth_network as sn, synth_transmission as stm
    net = sn.SynthPartners(pars=net_pars, mode=mode, **kw)
    t = stm.SynthT(pars=t_pars, expected=expected)
    ppl = ss.People(n, age_data=ss.uniform(0, 75))
    return ss.Sim(people=ppl, networks=net, diseases=[hiv or MockHIV(), t], analyzers=list(analyzers), start=start,
                  stop=start + steps*0.25, dt=0.25, unit='year', rand_seed=seed, verbose=0)

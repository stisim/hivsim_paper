"""
Realised partnership statistics of EMOD′'s network (`network.EmodNetwork` or a subclass), on whatever people it runs
on, for comparing EMOD′'s network on another model's people with EMOD′'s own (analysis 39): an analyzer that draws
no random numbers, so a run is unchanged.

Each step, over adults 15-49 grouped by sex, 5-year age band (the people's `age`, as the network reads it) and EMOD
Risk (LOW, MEDIUM, HIGH): person-years; partnership-years by type (each partner counts for their own group);
person-years with two or more partnerships at once; new partnerships by type; coital acts and condom acts by type
(acts × the edge's condom share); and, for partnerships formed, the duration drawn (days) by type. Summed over the
steps of the years [start, stop).
"""
import numpy as np
import pandas as pd
import starsim as ss
from network import TYPES, NT

NB, NR = 7, 3 # Age bands 15-19 ... 45-49; Risk LOW, MEDIUM, HIGH
NG = 2*NB*NR


def groups(sim, uids):
    """ Each person's group (sex × band × Risk), or −1 outside 15-49 or without a Risk """
    ppl = sim.people
    age = ppl.age.raw[uids]
    band = np.floor(age/5).astype(int) - 3
    risk = ppl.risk.raw[uids]
    g = (ppl.female.raw[uids].astype(int)*NB + band)*NR + risk
    return np.where((band >= 0) & (band < NB) & (risk >= 0), g, -1)


class PartnerStats(ss.Analyzer):
    """ Partnership statistics by group and type over [start, stop) (see the module docstring); `table()` after the run """
    def __init__(self, start, stop, net='emodnet', name='partnerstats', **kwargs):
        super().__init__(name=name, **kwargs)
        self.start, self.stop, self.netname = start, stop, net
        z = lambda *s: np.zeros(s)
        self.py, self.conc = z(NG), z(NG)
        self.rel, self.new, self.acts, self.cacts, self.dur = z(NG, NT), z(NG, NT), z(NG, NT), z(NG, NT), z(NG, NT)
        return

    def step(self):
        year = self.t.now('year')
        if not self.start <= year < self.stop:
            return
        sim, dt = self.sim, self.t.dt_year
        net = sim.networks[self.netname]
        au = sim.people.auids
        g = np.full(len(sim.people.alive.raw), -1)
        g[au] = groups(sim, au)
        ok = g[au] >= 0
        self.py += np.bincount(g[au][ok], minlength=NG)*dt
        multi = ok & (net.n.raw[au].sum(axis=1) >= 2)
        self.conc += np.bincount(g[au][multi], minlength=NG)*dt
        e = net.edges
        if not len(e.p1):
            return
        typ = np.asarray(e.type, int)
        new = np.asarray(e.start) == self.ti
        acts, cacts = np.asarray(e.acts, float), np.asarray(e.acts, float)*np.asarray(e.condoms, float)
        for side in (e.p1, e.p2):
            gs = g[np.asarray(side)]
            m = gs >= 0
            k = gs[m]*NT + typ[m]
            n = NG*NT
            self.rel += np.bincount(k, minlength=n).reshape(NG, NT)*dt
            self.new += np.bincount(k, weights=new[m], minlength=n).reshape(NG, NT)
            self.acts += np.bincount(k, weights=acts[m], minlength=n).reshape(NG, NT)
            self.cacts += np.bincount(k, weights=cacts[m], minlength=n).reshape(NG, NT)
            self.dur += np.bincount(k, weights=np.where(new, np.asarray(e.dur_days, float), 0)[m], minlength=n).reshape(NG, NT)
        return

    def table(self):
        """ One row per group and type: person-years, partnership-years, person-years with 2+, new, acts, condom acts, days drawn for the new """
        g, t = np.divmod(np.arange(NG*NT), NT)
        sex, rest = np.divmod(g, NB*NR)
        band, risk = np.divmod(rest, NR)
        return pd.DataFrame(dict(sex=np.array(['m', 'f'])[sex], band=15 + 5*band, risk=risk, type=np.array(TYPES)[t], py=self.py[g], conc=self.conc[g],
                                 rel=self.rel.ravel(), new=self.new.ravel(), acts=self.acts.ravel(), cacts=self.cacts.ravel(), dur=self.dur.ravel()))


def summary(df, by):
    """ Rates from `table()`s (summed over runs) by the columns `by`: partnerships per person, new per person-year,
    acts per partnership-year, condom share of acts, mean duration drawn (years), share with 2+ at once """
    s = df.groupby(by + ['type'])[['rel', 'new', 'acts', 'cacts', 'dur']].sum()
    py = df[df.type == TYPES[0]].groupby(by)[['py', 'conc']].sum() # Person-years are on every type's row
    s = s.join(py, on=by)
    return pd.DataFrame(dict(per_person=s.rel/s.py, new_per_py=s.new/s.py, acts_per_rel_year=s.acts/s.rel, condom_share=s.cacts/s.acts,
                             dur_years=s.dur/s.new/365, concurrent=s.conc/s.py, py=s.py, new=s.new))

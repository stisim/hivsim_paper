"""
EMOD′'s transmission (T) and seeding (S) on Optima′'s people: the disease swap's S and T steps into Optima′ (analysis
37). components.make_T and make_S give these when the hybrid's D is Optima′'s.

- `EmodTOnActs`: EmodT over Optima′'s one-off contacts (level 2, `acts.OptimaActs`, Optima's or a measured mixing),
  so it needs N at level 2 (the runner's `network=True`). Each edge is one act of the person exposed (p2) with a
  partner (p1), so only p1 → p2 transmits (each side's acts are its own). Per act: EMOD's probability (H's
  infectiousness relative to its untreated chronic level at EMOD's Base_Infectivity, EMOD's STI co-infection
  multipliers, the woman's multiplier by age, EMOD's circumcision efficacy, PrEP, and a condom drawn per act with the
  edge's condom use and EMOD's blocking probability), times tier 2's `beta`. Optima's T's own factors (its per-act
  probabilities by sex, effdx, `force`, the heterogeneity factor) are not used: they are Optima's T.
  - Ages are Optima′'s (`people.age`, fixed within the population's band).
  - EMOD's STI flag is set by its R (at debut, by Risk), which Optima′'s people don't have. Here each person draws
    the flag once, when first aged 15 or over at a step's start, with the share of their Optima population that has
    it in EMOD′ in 1990 (measured_state.load(): the cell's set; below 20, the share at 20-49 of the same sex), and
    keeps it, as EMOD's is lifelong. So the flag's prevalence by population is EMOD′'s, but not its link to who
    later sells or buys sex.
  - Mother-to-child transmission stays in Optima's D (its births have no mothers), so `at_birth` does nothing.
  - Relationship types for the transmission log: Optima's regular → MARITAL, casual → INFORMAL, commercial → COMMERCIAL.
- EMOD′'s S on Optima′'s people is `modules.OptimaS` with EMOD′'s measured 1990 state (measured_state.py), built in
  components.make_S.
"""
from types import SimpleNamespace
import numpy as np
import starsim as ss
from hiv import EmodT
from common.crn import uniforms

KIND_TYPE = np.array([2, 1, 3]) # Optima's kinds (reg, cas, com) as EMOD's types (network.TYPES: TRANSITORY, INFORMAL, MARITAL, COMMERCIAL)


class EmodTOnActs(EmodT):
    """ EmodT over Optima′'s one-off contacts: see the module docstring

    Args:
        sti_share (array): each Optima population's share with EMOD's STI flag (measured_state.load()[1])
    """
    def __init__(self, inp, sti_share, net='optima_acts', **kwargs):
        super().__init__(inp, net=net, **kwargs)
        self.sti_share = np.asarray(sti_share, float)
        self.u_sti = uniforms() # By slot (common/crn.py)
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.sti_drawn = sim.people.add_state(ss.BoolArr('sti_drawn', default=False))
        return

    def age_years(self, uids):
        return self.sim.people.age.raw[uids]

    def at_birth(self):
        return

    def draw_sti(self):
        """ The STI flag, once per person, at the first step's start at which they are 15 or over """
        ppl = self.sim.people
        au = ppl.auids
        new = au[~self.sti_drawn.raw[au] & (ppl.age.raw[au] >= 15)]
        if len(new):
            p = self.sti_share[ppl.optima_pop.raw[new]]
            self.sti[new[self.u_sti.rvs(new) < p]] = True
            self.sti_drawn[new] = True
        return

    def step_state(self):
        self.draw_sti()
        super().step_state()
        return

    def acts(self):
        """ The step's acts from an infected partner (p1) to an uninfected person (p2), each edge one act """
        e, h = self.contacts(), self.inp.hiv
        if e is None or not len(e.p1):
            return None
        p1, p2 = np.asarray(e.p1), np.asarray(e.p2)
        inf = self.hiv.infected.raw
        idx = np.flatnonzero(inf[p1] & ~inf[p2])
        src, dst = p1[idx], p2[idx]
        sti = np.maximum(np.where(self.sti.raw[src], h.STI_Coinfection_Transmission_Multiplier, 1), np.where(self.sti.raw[dst], h.STI_Coinfection_Acquisition_Multiplier, 1))
        edges = SimpleNamespace(acts=np.ones(len(p1)), condoms=np.asarray(e.condoms, float))
        return dict(idx=idx, src=ss.uids(src), dst=ss.uids(dst), p=self.p_act.raw[src]*sti*self.beta, type=KIND_TYPE[np.asarray(e.kind)[idx]], edges=edges)

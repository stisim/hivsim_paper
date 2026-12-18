"""
Optima's transmission (T) and seeding (S) on EMOD′'s people (D and RN): the disease swap's S and T steps into EMOD′
(analysis 37). components.make_T and make_S give these when the hybrid's D is EMOD′'s.

- `OptimaTOnEmod`: Optima's transmission at level 2 (`acts.OptimaNetT`) over EMOD′'s network (`emodnet`): each edge's
  whole coital acts of the step (what EmodT reads), both ways between an infected and an uninfected partner. Per act
  as OptimaNetT: Optima's per-act probability for the sexes of the pair × (1 − the edge's condom use × Optima's condom
  efficacy) × the partner's infectiousness (H's, relative to its untreated chronic level at Optima's, × effdx once
  diagnosed and once more on ART, through H's host); for the person exposed, Optima's susceptibility by population
  and circumcision (alleff, which carries Optima's own PrEP coverage and STI factor), `force`, and the heterogeneity
  factor from the population's prevalence at the step's start; times tier 2's `beta`. EMOD's STI flag and per-person
  PrEP are not read: they are EMOD's T. Optima's populations come from EMOD′'s people (poplabel.emod_label: sex, age
  band, Risk HIGH as current sex work), kept in `people.optima_pop` from each step's start.
  Mother-to-child transmission stays with EMOD′'s D (its births have mothers): as EmodT's `at_birth`, on EMOD's
  parameters and its own stream.
- Optima's S on EMOD′'s people is `modules.OptimaS(year=1990, labeller=poplabel.emod_label)`: Optima's 1990 state,
  placed at EMOD′'s first step at or after 1990.0 on the people then, each population's shares exactly (Optima's MSM
  are empty in EMOD′). EMOD's own seeding is then off; its traditional circumcision stays with its D
  (models/emod/v4/components.py, `make_D`). Built in components.make_S.
"""
import numpy as np
import starsim as ss
from acts import OptimaNetT
from modules import leaving, pop_of
from poplabel import emod_label
from common.crn import uniforms


class OptimaTOnEmod(OptimaNetT):
    """ Optima's transmission over EMOD′'s network: see the module docstring

    Args:
        inp (objdict): EMOD′'s inputs (D's parameter set), for mother-to-child transmission
    """
    def __init__(self, inp, network='emodnet', **kwargs):
        super().__init__(network=network, **kwargs)
        self.inp = inp
        self.u_birth = uniforms() # The mother's, by slot (common/crn.py), as EMOD′'s own T
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        from hiv import people_cofactors # EMOD′'s (its folder is on the path with its D)
        sim.people.add_state(ss.IntArr('optima_pop', default=-1))
        self.pmtct, self.pmtct_until, self.prep_until, self.prep_eff = people_cofactors(sim)
        return

    def start_step(self):
        ppl = self.sim.people
        au = ppl.auids
        ppl.optima_pop[au] = emod_label(self.sim, au)
        super().start_step()
        return

    def step_state(self):
        super().step_state()
        self.at_birth()
        return

    def at_birth(self):
        """ EMOD's mother-to-child transmission (hiv.EmodT.at_birth) """
        dem, h, hiv = self.sim.demographics.emoddemog, self.inp.hiv, self.hiv
        if not len(dem.born):
            return
        m = dem.mothers
        p = np.where(hiv.on_art(m), h.Maternal_Infection_Transmission_Probability*h.Maternal_Transmission_ART_Multiplier,
                     h.Maternal_Infection_Transmission_Probability*(1 - np.where(self.pmtct_until.raw[m] >= self.t.now('year'), self.pmtct.raw[m], 0)))
        hit = hiv.infected.raw[m] & (self.u_birth.rvs(m) < p)
        hiv.infect(dem.born[hit], source=m[hit], route='birth')
        return

    def hazards(self):
        """ Each discordant edge's hazard (its acts × each act's), both ways: (exposed, partners, hazards) """
        sim, ppl = self.sim, self.sim.people
        e = sim.networks[self.netname].edges
        p1, p2 = np.asarray(e.p1), np.asarray(e.p2)
        acts, cond = np.asarray(e.acts, float), np.asarray(e.condoms, float)
        n = self.n_start
        ok = (p1 < n) & (p2 < n) & (acts > 0)
        p1, p2, acts, cond = p1[ok], p2[ok], acts[ok], cond[ok]
        inf = self.hiv.infected.raw
        a, b = inf[p1] & ~inf[p2], inf[p2] & ~inf[p1]
        src, dst = np.concatenate([p1[a], p2[b]]), np.concatenate([p2[a], p1[b]])
        acts, cond = np.concatenate([acts[a], acts[b]]), np.concatenate([cond[a], cond[b]])
        keep = (self.rel[src] > 0) & ~leaving(ppl, dst, self.ti)
        src, dst, acts, cond = src[keep], dst[keep], acts[keep], cond[keep]
        male = ~ppl.female.raw
        q = self.pertrans[male[dst].astype(int), male[src].astype(int)]*(1 - cond*self.effcondom)*self.rel[src]
        c = (self.circumcised.raw[dst] & male[dst]).astype(int)
        hz = acts*-np.log1p(-np.minimum(q, 1))*self.mult[pop_of(sim, dst), c]
        return dst, src, hz

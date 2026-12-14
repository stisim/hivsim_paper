"""
HIVsim's parts on other models' parts, and other models' parts on HIVsim's (analysis 38): the bridges the slot
factories (components.py) use when the hybrid's other slots aren't HIVsim's. With every slot from HIVsim none of this
is used, so HIVsim's own sim is unchanged.

- `HIVOn` (V on another model's RN or D): sti.HIV transmitting on other models' sexual networks too (`NETS`, by name,
  as sti.HIV finds its own: `hetero_networks`), and seeded in HIVsim's start year (1985) by a rule (`seeding`, from
  components.seeding_for(): its starting prevalence by StructuredSexual's groups, or by EMOD's Risk class on EMOD′'s
  network) rather than at the sim's start by `init_prev_data`, which needs StructuredSexual's risk groups when the
  disease initializes (EMOD′'s network sets its Risk only in its first step, and EMOD′'s D starts in 1960.5). The seeds
  are put part way through their infection as sti.HIV puts its own (`backdate_seeds()`).
- `PrenatalAtBirth` (V on a D without `ss.Pregnancy`, EMOD′'s): mother-to-child transmission in pregnancy, which sti.HIV
  has on `ss.PrenatalNet` (an edge from each pregnant woman to her unborn child, who is an agent in ss.Pregnancy). EMOD′'s
  demography has no unborn agents, only births (`born`, `mothers`), so the whole pregnancy's exposure is given in the
  step of the birth: an edge from mother to newborn for one step, weighted by the months of gestation (EMOD's 280 days),
  at the mother's infectiousness then; times 1 − sti.ART's `pmtct_efficacy` for a mother on ART (sti.ART applies it only
  with ss.Pregnancy). An approximation: ART started in pregnancy counts for the whole pregnancy.
- `StisimHostOn` (the host when HIVsim's V is on another model's D or RN): StisimHost reading pregnancy from
  ss.Pregnancy or EMOD′'s demography, and debut and risk from StructuredSexual or EMOD′'s network and Risk; it can
  change the arm of those on ART (`switch_arm`, sti.ART's `set_suppression`).
"""
import numpy as np
import starsim as ss
import stisim as sti

from stisim_host import StisimHost
from common.cascade.interface import CascadeHost

NETS = ['emodnet'] # Other models' sexual networks between men and women, by name (EMOD′'s EmodNetwork)
GESTATION = 280/(365/12) # EMOD's pregnancy (280 days), in months


class HIVOn(sti.HIV):
    """
    sti.HIV in a hybrid (see the module docstring)

    Args:
        seeding (func): `seeding(hiv)` gives the uids to infect, drawn with `hiv.rng`; None: sti.HIV's own seeding
        seed_year (float): the year of the first step it seeds in
    """
    hetero_networks = sti.HIV.hetero_networks + NETS

    def __init__(self, seeding=None, seed_year=None, **kwargs):
        if seeding is not None:
            kwargs.pop('init_prev_data', None)
            kwargs['init_prev'] = 0
        super().__init__(**kwargs)
        self.seeding, self.seed_year, self.seeded = seeding, seed_year, seeding is None
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng(sim.pars.rand_seed + 3801)
        return

    def step(self):
        if not self.seeded and self.t.now('year') >= self.seed_year - 1e-9:
            self.seeded = True
            uids = ss.uids(self.seeding(self))
            uids = uids[self.susceptible[uids] & self.sim.people.alive[uids]]
            self.backdate_seeds(uids)
            self.set_infection(uids)
        super().step()
        return


class PrenatalAtBirth(ss.PrenatalNet):
    """ Transmission in pregnancy on a demography with births but no unborn agents (EMOD′'s; see the module docstring) """
    def __init__(self, demog='emoddemog', gestation=GESTATION, name='prenatalnet', **kwargs):
        super().__init__(name=name, **kwargs)
        self.demog, self.gestation = demog, gestation
        return

    def init_pre(self, sim):
        ss.Network.init_pre(self, sim) # Not PrenatalNet's: there is no ss.Pregnancy to make the edges
        return

    def step(self):
        """ This step's births: an edge from each mother to her newborn, for this step only """
        if len(self):
            self.remove_edges(np.ones(len(self), bool))
        d =self.sim.demographics[self.demog]
        born, moms = ss.uids(d.born), ss.uids(d.mothers)
        if len(born):
            w = np.full(len(born), self.gestation)
            art = self.sim.interventions.get('art')
            if art is not None:
                w[art.on_treatment.raw[moms]] *= 1 - art.pars.pmtct_efficacy
            self.append(p1=moms, p2=born, weight=w)
        return


class StisimHostOn(StisimHost):
    """ StisimHost on another model's D or RN (see the module docstring) """
    def __init__(self, sim):
        CascadeHost.__init__(self, sim)
        self.hiv, self.art, self.ppl = sim.diseases.hiv, sim.interventions.art, sim.people
        self.preg = sim.demographics.get('pregnancy')
        self.demog = sim.demographics.get('emoddemog')
        self.net = sim.networks.get('structuredsexual')
        self.emodnet = sim.networks.get('emodnet') if self.net is None else None
        self.dt_years = float(sim.t.dt_year)
        return

    def pregnant(self, uids):
        return self.preg.P.raw[uids] if self.preg is not None else ~np.isnan(self.demog.preg_days.raw[uids])

    def post_debut(self, uids):
        if self.net is not None:
            return super().post_debut(uids)
        return self.ppl.emod_age.raw[uids]/365 >= self.emodnet.debut.raw[uids] # As EmodHost

    def risk(self, uids):
        return super().risk(uids) if self.net is not None else self.ppl.risk.raw[uids]

    def debuts(self):
        return super().debuts() if self.net is not None else self.sim.interventions.emodrisk.new_debuts

    def twelve_weeks_pregnant(self):
        return super().twelve_weeks_pregnant() if self.preg is not None else self.demog.twelve_weeks

    def switch_arm(self, uids, arm):
        uids = ss.uids(uids)
        self.art.set_suppression(uids[self.art.on_treatment.raw[uids]], effective=arm == 'suppressive')
        return

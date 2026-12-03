"""
Optima's H (`modules.OptimaH`) on EMOD′'s people (D and RN, and EMOD's S, T and C around it): the H step from Optima
into EMOD′ (analysis 27). components.host_for() gives `OptimaHOnEmodHost` when Optima's H is on EMOD′'s D.

`OptimaHOnEmodHost` is EMOD′'s host (models/emod/v4/cascade_host.py: people, events, risk, nodes and Optima's
populations by poplabel) with the HIV side of `modules.ModulesHost`: Optima's places in care and CD4 bands kept by
OptimaH. So:
- a test moves the undiagnosed to diagnosed; ART starts into svl or usvl at the same band, as the cascade's arm, and
  stops into lost; the places in care, linkage and loss (for Optima's C), and `switch_arm` act on OptimaH's places;
- CD4 is a value inside the band, fixed per person; WHO stage and first symptoms come from the CD4 band (as
  ModulesHost: stage 4 below 200, symptomatic on reaching it), since OptimaH has no WHO stages;
- PMTCT and PrEP set the people's arrays that EMOD's T reads (EmodH keeps them as its attributes, the same arrays);
- `rate_scale()` (for Optima's C) is H's survival of Optima's step, as ModulesHost's, with EMOD's D's background
  death not in it (1, as `modules.bg_survival` gives for another model's D).

EMOD's S seeds through `infect(fast_forward=True)`, which OptimaH starts in acute, as any infection (it has no
course to fast-forward); EMOD's T reads OptimaH's `infectiousness()` (per act, for a man's insertive act: Optima's
`transmfi` times its cd4trans and ART factors) and multiplies it by EMOD's own factors (the woman's by age,
circumcision, STI, condoms, PrEP).
"""
import numpy as np
import starsim as ss
from cascade_host import EmodHost
from common.cascade.interface import CascadeHost
from modules import ModulesHost


class OptimaHOnEmodHost(EmodHost):
    """ EmodHost with OptimaH as the HIV: see the module docstring """
    def __init__(self, sim):
        CascadeHost.__init__(self, sim) # Not EmodHost's: it reads EMOD's ART tables from EmodH's inputs
        self.hiv = sim.diseases.hiv
        self.ppl = sim.people
        self.prev_twelve = np.zeros(0, np.int64)
        self.ppl.add_state(ss.IntArr('arm', default=0)) # As EmodHost (idempotent)
        return

    # Events
    def six_weeks_old(self):
        au, dt = self.ppl.auids, self.sim.t.dt_year*365
        age = self.ppl.emod_age.raw[au]
        return au[(age - 2*dt < 42) & (age - dt >= 42)] # As EmodHost's (which reads the step from EmodH)

    # HIV
    def test(self, uids):
        return ModulesHost.test(self, uids)

    def place(self, uids):
        return self.hiv.place.raw[uids]

    @property
    def dis(self): # ModulesHost's name for the HIV module
        return self.hiv

    def cd4(self, uids):
        return self.hiv.cd4(uids)

    def record_cd4(self, uids):
        return ModulesHost.record_cd4(self, uids)

    def who_stage(self, uids):
        return ModulesHost.who_stage(self, uids)

    def start_art(self, uids, arm):
        self.hiv.start_art(uids, arm)
        self.ppl.arm[uids] = 1 if arm == 'suppressive' else 2

    def stop_art(self, uids):
        self.hiv.stop_art(uids)

    def start_pmtct(self, uids, efficacy, days):
        ppl, now = self.ppl, self.sim.t.now('year')
        ppl.pmtct[uids] = np.maximum(np.where(ppl.pmtct_until.raw[uids] >= now, ppl.pmtct.raw[uids], 0), efficacy)
        ppl.pmtct_until[uids] = now + days/365

    def start_prep(self, uids, efficacy, days):
        self.ppl.prep_eff[uids] = efficacy
        self.ppl.prep_until[uids] = self.sim.t.now('year') + days/365

    # Places in care
    def care_place(self, uids):
        return self.place(uids)

    def cd4_band(self, uids):
        return ModulesHost.cd4_band(self, uids)

    def rate_scale(self, uids):
        return self.hiv.hiv_survival(uids)

    def link_to_care(self, uids):
        ModulesHost.link_to_care(self, uids)

    def lose_from_care(self, uids):
        ModulesHost.lose_from_care(self, uids)

    def switch_arm(self, uids, arm):
        self.hiv.switch_arm(uids, arm)

    # Measurement
    def cascade_stage(self, uids):
        return ModulesHost.cascade_stage(self, uids)

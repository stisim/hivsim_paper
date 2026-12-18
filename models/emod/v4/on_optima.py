"""
EMOD′'s H (`hiv.EmodH`) on Optima′'s modules (D with R, T, S and C from models/optima/v4/modules.py): the H step from
EMOD into Optima′ (analysis 27). components.make_H gives `EmodHOnOptima` and components.host_for() gives
`EmodHOnOptimaHost` when EMOD′'s H is on Optima's D.

- `EmodHOnOptima`: EmodH with each one's age from the people's `age` (Optima's D gives each agent an age fixed
  within its population's band) instead of EMOD's `emod_age`; nothing else changes. Its random stream is its own
  (D15), its step EMOD's in days (`dt_days`, 7.3 days at Optima′'s step of 0.02 years).
- `EmodHOnOptimaHost`: Optima′'s host (`modules.ModulesHost`: Optima's populations, events, and the cascade's order,
  which doesn't see those dying in the step, D16) with the HIV side of EMOD′'s (`cascade_host.EmodHost`): tests
  record a diagnosis in EmodH; ART starts and stops are EmodH's `go_on_art()` (with EMOD's ART mortality tables by
  arm and sex) and `go_off_art()`; CD4 and WHO stage are EmodH's. EmodH keeps no place in care, so `care_place()` is
  None: Optima's table cascade keeps care and lost in its own record (as on EmodHost), and Optima's T reads the
  diagnosed, on ART and arm from `cascade_stage()`. Linkage and loss by Optima's S (its state in 1990) go into that
  record (`people.cx_place`) where the table cascade has one. CD4 bands come from EmodH's CD4 count (no acute
  band), as on EmodHost. `switch_arm` changes nothing, as on EmodHost (analysis 23's provisional decision 5, D14).
  `rate_scale()` is D's background survival only (EmodH has no `hiv_survival()`, so 1 for H's part).
- `EmodNetworkOnOptima`: EMOD′'s network (N) on Optima′'s people, the network swap's step 3 (docs/components.md;
  analysis 39). D, and with it who sells or buys sex, stay Optima's: a person's Risk is HIGH while in Optima's FSW or
  Clients population; otherwise their own LOW or MEDIUM, drawn when first seen with EMOD's probability by node
  (`p_low`), and MEDIUM once they have left sex work (as EMOD's dropout sets it). Their node is drawn when first seen
  from EMOD's initial population by node. Ages are Optima's (`people.age`); debut ages are the network's own, as in
  EMOD. As `adapters.EmodNetworkAt` on HIVsim's D, the network starts with no relationships and warms up before the
  first step: 5 years of its own steps with time frozen, setting the queue-entry rates by EMOD's rule from the
  population then (all types, the commercial ones from Optima's sex workers and clients at the start) and freezing
  them, as EMOD's are frozen after its burn-in.
"""
import numpy as np
import starsim as ss
from hiv import EmodH
from cascade_host import art_tables
from common.cascade.interface import CascadeHost
from common.cascade.pathways import CARE, LOST
from modules import ModulesHost, bg_survival
from adapters import EmodNetworkAt
from network import EmodNetwork
from common.crn import uniforms, warmup_draws
from risk import LOW, MEDIUM, HIGH


class EmodHOnOptima(EmodH):
    """ EmodH on Optima's people: ages from `people.age` """
    def age_years(self, uids):
        return self.sim.people.age.raw[uids]


class EmodHOnOptimaHost(ModulesHost):
    """ ModulesHost with EmodH as the HIV: see the module docstring """
    def __init__(self, sim):
        super().__init__(sim)
        self.hiv = self.dis
        self.tables = art_tables(self.dis.inp.events)
        self.ppl.add_state(ss.IntArr('arm', default=0)) # The arm of the last ART start, as EmodHost (idempotent)
        return

    # HIV
    def test(self, uids):
        h = self.dis
        pos = h.infected.raw[uids].copy()
        h.ever_tested[uids] = True
        h.last_test[uids] = self.sim.t.now('year')
        h.diagnosed[uids[pos]] = True
        return pos

    def cd4(self, uids):
        return np.where(self.dis.infected.raw[uids], self.dis.cd4(uids), np.inf)

    def who_stage(self, uids):
        return np.where(self.dis.infected.raw[uids], self.dis.who_stage(uids), 1.0)

    def start_art(self, uids, arm):
        uids = ss.uids(uids)
        for sex, mask in (('f', self.ppl.female.raw[uids]), ('m', ~self.ppl.female.raw[uids])):
            t = self.tables[(arm, sex)]
            self.dis.go_on_art(uids[mask], t, t['ART_Multiplier_On_Transmission_Prob_Per_Act'], t['Days_To_Achieve_Viral_Suppression'])
        self.ppl.arm[uids] = 1 if arm == 'suppressive' else 2

    def stop_art(self, uids):
        self.dis.go_off_art(ss.uids(uids))

    # Places in care: the table cascade's record
    def care_place(self, uids):
        return None

    def cd4_band(self, uids):
        return CascadeHost.cd4_band(self, uids)

    def rate_scale(self, uids):
        return bg_survival(self.sim, uids)

    def record(self, uids, place):
        if 'cx_place' in self.ppl.states:
            self.ppl.cx_place[ss.uids(uids)] = place

    def link_to_care(self, uids):
        self.record(uids, CARE)

    def lose_from_care(self, uids):
        self.record(uids, LOST)

    def switch_arm(self, uids, arm):
        return

    # Measurement
    def cascade_stage(self, uids):
        return dict(diagnosed=self.dis.diagnosed.raw[uids], on_art=self.dis.on_art(uids), suppressive=self.ppl.arm.raw[uids] == 1)


class EmodNetworkOnOptima(EmodNetworkAt):
    """ EmodNetwork on Optima′'s people, with EMOD's Risk and node from Optima's populations: see the module docstring """
    def __init__(self, inp, warmup=5*365, **kwargs):
        super().__init__(inp, risk=None, warmup=warmup, burnin_risk=False, **kwargs)
        self.define_states(ss.IntArr('base_risk', default=-1)) # LOW or MEDIUM outside sex work; -1 not yet seen
        self.node_dist = ss.choice(len(inp.init_pop), p=inp.init_pop/inp.init_pop.sum()) # EMOD's node shares; by slot (common/crn.py)
        self.node_dist.hash_dtype = np.float64
        self.u_low = uniforms()
        return

    def set_attributes(self):
        """ Node and Risk for everyone alive, from Optima's populations (see the module docstring) """
        import poplabel as pl
        ppl = self.sim.people
        au = ppl.auids
        new = au[self.base_risk.raw[au] < 0]
        if len(new):
            node = self.node_dist.rvs(new)
            self.node[new] = node
            self.base_risk[new] = np.where(self.u_low.rvs(new) < self.inp.p_low[node], LOW, MEDIUM)
        pop = ppl.optima_pop.raw[au]
        high = (pop == pl.FSW) | (pop == pl.CLIENTS)
        left = au[~high & (self.risk.raw[au] == HIGH)]
        self.base_risk[left] = MEDIUM
        self.risk[au] = np.where(high, HIGH, self.base_risk.raw[au])
        return

    def warm_up(self):
        """ The warm-up (see the module docstring), at the first step """
        self.warmed = True
        n = int(np.ceil(self.warmup/self.dt_days))
        record, self.record = self.record, False
        with warmup_draws(self): # The warm-up's many steps draw outside the run's numbers
            for _ in range(n):
                EmodNetwork.step(self)
        self.record = record
        self.burnin_left = 0 # Rates frozen from here
        for k in self.results.keys():
            if k.startswith('new_'):
                self.results[k][self.ti] = 0
        return

    def step(self):
        self.set_attributes()
        if not self.warmed:
            self.warm_up()
        super().step()
        return

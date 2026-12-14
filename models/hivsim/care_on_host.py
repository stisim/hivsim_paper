"""
HIVsim's care (C) on another model's disease (analysis 38): HIVsim Malawi's testing, ART and VMMC (components.make_C's
`own` cascade: `malawi.make_testing()`, `sti.ART` with Malawi's numbers on ART and share suppressed, `sti.VMMC`) as one
intervention acting through a `CascadeHost` (common/cascade/interface.py), so it can run on EMOD′'s H (EmodHost) or on
HIVsim's own (StisimHostOn) when HIVsim's D isn't in the hybrid. STIsim's modules act on sti.HIV directly, so they can't.

It follows STIsim's rules, step by step (STIsim 2.0's HIVTest, ANCTest, ART and VMMC):
- Testing, from 1990, of the infected who are undiagnosed and not on ART: general testing at an annual probability
  0.1 × test_scale × the scale-up (linear from test_start to 2020), times test_rel_m for men; testing with CD4 < 200 at
  0.8 × test_scale × the scale-up; the two independent, each converted to the step as 1 − (1 − p)^dt, after the
  tier-2 uptake knob (1 − (1 − p)^uptake on the annual probability, as make_testing). Those found are diagnosed
  (`host.test`) and referred to ART at once.
- ANC testing, from 2004: a woman newly pregnant attends with probability 0.9, once, 1–8 months later (if still
  pregnant), and is tested if infected and undiagnosed.
- ART to Malawi's numbers on ART (n_art.csv; people, divided by the people per agent): first those referred this step
  who initiate (0.9), up to the spaces left; then the number corrected, adding the diagnosed not on ART, or stopping
  those on it, by priority (lowest CD4 over care seeking first, care seeking normal(1, 0.5) floored at 0.01, doubled in
  pregnancy). Each start runs for a lognormal time (mean 3 years, sd 1.5), then stops (and can restart at once).
- Suppression: STIsim starts everyone suppressed and then keeps the top share of those on ART by adherence (uniform)
  suppressed, to the share suppressed (vls.csv). Here the arm is the same rule per person (suppressive if adherence ≥
  1 − the share), chosen at the start and switched as the share changes, through `host.switch_arm` (a host that can't
  change an arm on ART keeps the one given at the start: EmodHost).
- VMMC: men of each age band circumcised up to the share in vmmc.csv (which includes traditional circumcision), by
  willingness (uniform), counting those the host has circumcised already (e.g. by EMOD′'s traditional circumcision).

ART's effect on the body (infectiousness, mortality, CD4) is the host's H, as with any cascade on a host.
Every draw is the person's own (a Starsim distribution per call site, by slot: common/crn.py), not by position.
"""
import re
import numpy as np
import starsim as ss

import malawi
from common.crn import uniforms

TEST_START = 1990
ANC_START, ANC_P = 2004, 0.9
P_INITIATE = 0.9
DUR_ART = (3, 1.5) # Years: mean and sd of the lognormal time on ART
SUPPRESSIVE, NONSUPPRESSIVE = 'suppressive', 'nonsuppressive'


class HostCare(ss.Intervention):
    """
    Args:
        host (class): the `CascadeHost` of the hybrid's H
        pars (dict): HIVsim's parameter set (test_scale, test_rel_m, test_start)
        uptake (float): tier 2's ART uptake knob (testing hazards; 1 changes nothing)
        scale (float): people per agent, for the numbers on ART (default `sim.pop_scale`)
    """
    def __init__(self, host, pars=None, uptake=1, scale=None, name='hivsim_care'):
        super().__init__(name=name)
        pars = pars or {}
        self.host_class, self.uptake, self.scale = host, uptake, scale
        self.test_scale, self.test_rel_m, self.test_start = pars.get('test_scale', 1), pars.get('test_rel_m', 1), pars.get('test_start', 2004)
        n = malawi.read('n_art.csv')
        self.n_art = (n.year.to_numpy(float), n.n_art.to_numpy(float))
        v = malawi.read('vls.csv')
        self.vls = (v.year.to_numpy(float), v.p_vls.to_numpy(float))
        m = malawi.read('vmmc.csv')
        self.vmmc = []
        for b, d in m.groupby('AgeBin', sort=False):
            lo, hi = (float(x) for x in re.findall(r'[\d.]+', b))
            self.vmmc.append((lo, hi, d.Year.to_numpy(float), d.p_vmmc.to_numpy(float)))
        self.define_states(
            ss.FloatArr('care_seeking'), ss.FloatArr('adherence'), ss.FloatArr('willing'),
            ss.FloatArr('ti_stop'), ss.FloatArr('ti_anc'), ss.BoolArr('was_pregnant', default=False), ss.BoolArr('circ', default=False), # circ: those it circumcised, for a host whose state it can't read
        )
        # Each person's draws (by slot), one distribution per call site
        self.d_care = ss.normal(mean=1, std=0.5)
        self.u_adh, self.u_will, self.u_test, self.u_anc, self.u_month, self.u_init = (uniforms() for _ in range(6))
        self.d_dur = [ss.lognormal(mean=DUR_ART[0], std=DUR_ART[1]) for _ in range(2)] # ART starts: those referred, then the correction
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.host = self.host_class(sim)
        return

    def init_post(self):
        super().init_post()
        if self.scale is None:
            self.scale = float(self.sim.pop_scale or 1)
        return

    def new_agents(self, au):
        new = au[np.isnan(self.care_seeking.raw[au])]
        if len(new):
            self.care_seeking[new] = np.maximum(self.d_care.rvs(new), 0.01)
            self.adherence[new] = self.u_adh.rvs(new)
            self.willing[new] = self.u_will.rvs(new)
        return

    def per_step(self, p):
        return 1 - (1 - np.clip(p, 0, 1))**self.t.dt_year

    def annual(self, p):
        return 1 - (1 - np.clip(p, 0, 1))**self.uptake

    def step(self):
        h, ti, year = self.host, self.ti, self.t.now('year')
        au = self.sim.people.auids
        au = au[~np.asarray(h.dying(au), bool)]
        self.new_agents(au)
        inf = au[np.asarray(h.infected(au), bool)]
        st = h.cascade_stage(inf)
        dx, on = np.asarray(st['diagnosed'], bool), np.asarray(st['on_art'], bool)
        found = ss.uids.concatenate(self.step_testing(year, inf[~dx & ~on]), self.step_anc(year, ti, au))
        self.step_art(year, ti, inf, found)
        self.step_vmmc(year, au)
        return

    def step_testing(self, year, elig):
        if year < TEST_START - 1e-9 or not len(elig):
            return ss.uids()
        h = self.host
        up = np.clip((year - self.test_start)/(2020 - self.test_start), 0, 1)
        rel = np.where(np.asarray(h.female(elig), bool), 1.0, self.test_rel_m)
        p_gen = self.per_step(self.annual(np.minimum(0.1*self.test_scale*up*rel, 1)))
        p_low = np.where(np.asarray(h.cd4(elig)) < 200, self.per_step(self.annual(min(0.8*self.test_scale*up, 1))), 0)
        p = 1 - (1 - p_gen)*(1 - p_low)
        found = ss.uids(elig[self.u_test.rvs(elig) < p])
        if len(found):
            h.test(found)
        return found

    def step_anc(self, year, ti, au):
        """ ANC: a visit scheduled once per pregnancy, 1-8 months on; tested there if infected and undiagnosed """
        h = self.host
        f = au[np.asarray(h.female(au), bool)]
        preg = np.asarray(h.pregnant(f), bool)
        new = f[preg & ~self.was_pregnant.raw[f]]
        self.was_pregnant[f] = preg
        if year >= ANC_START - 1e-9 and len(new):
            go = new[self.u_anc.rvs(new) < ANC_P]
            months = 1 + np.floor(8*self.u_month.rvs(go)) # 1-8, equally likely
            self.ti_anc[go] = ti + np.round(months/12/self.t.dt_year) # In steps
        due = f[(self.ti_anc.raw[f] == ti)]
        if not len(due):
            return ss.uids()
        self.ti_anc[due] = np.nan
        due = due[np.asarray(h.pregnant(due), bool) & np.asarray(h.infected(due), bool)]
        due = due[~np.asarray(h.cascade_stage(due)['diagnosed'], bool)]
        if len(due):
            h.test(due)
        return ss.uids(due)

    def priority(self, uids):
        h = self.host
        cs = self.care_seeking.raw[uids]*np.where(np.asarray(h.female(uids), bool) & np.asarray(h.pregnant(uids), bool), 2, 1)
        return -(np.asarray(h.cd4(uids), float)/cs)

    def top(self, uids, n, by):
        if n >= len(uids):
            return uids
        return uids[np.argsort(-by, kind='stable')[:n]]

    def vls_now(self, year):
        return float(np.interp(year, *self.vls))

    def start(self, uids, year, ti, k):
        if not len(uids):
            return
        supp = self.adherence.raw[uids] >= 1 - self.vls_now(year)
        for arm, m in ((SUPPRESSIVE, supp), (NONSUPPRESSIVE, ~supp)):
            if m.any():
                self.host.start_art(ss.uids(uids[m]), arm)
        self.ti_stop[uids] = ti + np.floor(self.d_dur[k].rvs(uids)/self.t.dt_year)
        return

    def stop(self, uids):
        if len(uids):
            self.host.stop_art(ss.uids(uids))
            self.ti_stop[uids] = np.nan
        return

    def step_art(self, year, ti, inf, found):
        h = self.host
        on = inf[np.asarray(h.on_art(inf), bool)]
        self.stop(on[self.ti_stop.raw[on] <= ti])
        target = int(np.interp(year, *self.n_art)/self.scale)
        on = inf[np.asarray(h.on_art(inf), bool)]
        # Those referred this step who initiate, up to the spaces left
        new = found[np.isin(found, inf)]
        new = new[~np.asarray(h.on_art(new), bool)]
        new = new[self.u_init.rvs(new) < P_INITIATE]
        spaces = target - len(on)
        if spaces > 0 and len(new):
            self.start(self.top(new, spaces, self.priority(new)), year, ti, 0)
        # The number corrected to the target
        on_mask = np.asarray(h.on_art(inf), bool)
        on = inf[on_mask]
        if len(on) > target:
            self.stop(self.top(on, len(on) - target, -self.priority(on)))
        elif len(on) < target:
            wait = inf[~on_mask]
            wait = wait[np.asarray(h.cascade_stage(wait)['diagnosed'], bool)]
            self.start(self.top(wait, target - len(on), self.priority(wait)), year, ti, 1)
        # Suppression: the arm by adherence against the share suppressed now
        on = inf[np.asarray(h.on_art(inf), bool)]
        if len(on):
            want = self.adherence.raw[on] >= 1 - self.vls_now(year)
            have = np.asarray(h.cascade_stage(on)['suppressive'], bool)
            for arm, m in ((SUPPRESSIVE, want & ~have), (NONSUPPRESSIVE, ~want & have)):
                if m.any():
                    h.switch_arm(ss.uids(on[m]), arm)
        return

    def circumcised(self, uids):
        """ Who the host has circumcised: people's `circumcised` (EMOD′) or sti.HIV's; else this module's own record """
        sim = self.sim
        state = getattr(sim.people, 'circumcised', None)
        if state is None:
            state = getattr(sim.diseases.get('hiv'), 'circumcised', None)
        return state.raw[uids] if state is not None else self.circ.raw[uids]

    def step_vmmc(self, year, au):
        h = self.host
        men = au[~np.asarray(h.female(au), bool)]
        age = np.asarray(h.age_years(men), float)
        for lo, hi, years, p in self.vmmc:
            band = men[(age >= lo) & (age < hi)]
            circ = np.asarray(self.circumcised(band), bool)
            need = int(np.interp(year, years, p)*len(band)) - int(circ.sum())
            if need > 0:
                cand = band[~circ]
                cand = self.top(cand, need, self.willing.raw[cand])
                h.circumcise(ss.uids(cand))
                self.circ[cand] = True
        return

"""
Optima′ as separate agent modules (docs/swap_design.md §2.3a, step 2): its demography and populations (D, with R),
transmission (T), natural history and ART biology (H) and seeding (S), which talk only through the H interface and
the host; the cascade (C) is `common.cascade.pathways.TableCascade` with Optima's table on `ModulesHost`
(components.py builds them). Each piece does what Optima′ declared as agents does (optima_prime.make_disease,
agents.py), with the same rates: Optima's probability per step of 0.2 years divided by 0.2, with Optima's products.

- `OptimaDR` (D and R, one module, §1.4): each agent's Optima population (`people.optima_pop`), with sex and an age in
  its band (fixed per agent, as `host.OptimaHost`'s); background death; population forcing (agents.ForcePopsize: from
  the counts at the start of the step, departures, and arrivals that are copies of residents of the population, of
  the same kind: without HIV, with HIV not on ART); Optima's births with mother-to-child transmission and PMTCT
  (optima_prime.Births, from the mothers' places in care through the host), given mothers: Optima's births per woman
  by population, so each woman has Poisson births at her population's rate, each into a population by Optima's
  split and infected with the chance Optima gives a birth to a mother in her place (`mtct()`); summed over women,
  these are Optima's Poisson births by population and kind exactly; then ageing and risk transfers, in the declared
  order. Arrivals are copies of residents: each resident of the population and kind has Poisson copies, at an equal
  share of the arrivals (the same as Poisson arrivals copying residents drawn at random). With `pregnancy` (on when the cascade
  isn't Optima's, so another model's cascade has pregnancies to act on), also a pregnancy record per woman (below).
- `OptimaT`: Optima's force of infection by population pair (optima_prime.Transmission), from the counts at the start
  of the step: each source is the infected agents of a population in one place in care and CD4 band, with the sum of
  their `infectiousness()` (H's, per act, over Optima's per-act base) times Optima's `effdx` factor (T's, once for the
  diagnosed and once more on ART, as Optima's alltrans). Circumcision is `people.circumcised`. Exposure is in `step()`,
  after the cascade, as EmodT's: each infection's source is drawn from the parts of the force, as host.OptimaTracker
  drew them, and passed to H's `infect()`.
- `OptimaH`: each infected agent's CD4 band (acute, gt500, gt350, gt200, gt50, lt50) and place (undx, dx, care, lost,
  svl, usvl: pathways.PLACES; ART's arm is svl or usvl, and the others are the host's record, kept here as EmodHIV
  keeps `diagnosed`). Each step, HIV death by band and arm, progression off ART, and the CD4 moves on ART, as one
  competing draw, among those who survive Optima's step (`hiv_survival()`, times D's `bg_survival()`).
- `OptimaS`: Optima's state in 1990, each population's shares of the 38 states, exactly (as the declared engine).

H has EmodH's interface (models/emod/v4/hiv.py), so EMOD's and Optima's T, H and S swap: the name `hiv`,
`infect(uids, source, route, fast_forward)`, `infected`, `on_art()`, `infectiousness()` (per act), `go_on_art()` and
`go_off_art()`, HIV deaths by `request_death`, and `new_uids`, `sexual` and `n_new` published in `step()`. Beyond
it: T reads each source's place in care and CD4 band through the host (for effdx and its sources); C → H
`start_art`/`stop_art`/`switch_arm` and the places, through the host; H → D `hiv_survival()` (Optima's death
before other moves: D's background death is among those who survive HIV); D → H, T and C `bg_survival()`; D → H
`infect()` for infected births; S → H `seed(uids, band)`. Each module draws each person's own random numbers
(common/crn.py: by slot, so the same person draws the same in two runs of a cell). Within a step: D,
then H's moves (among those present at the start of the step and not dying or leaving), then C, then T's exposure;
the declared engine draws D's, T's and H's moves for each agent in one competing draw before the cascade, which
differs by order dt² per step, and by when in the step infections happen (before or after the cascade: one step's
delay to a first test). As the declared engine, H gives someone who enters a band during a step (by progression,
infection or arrival) that band's rates for the rest of the step (`OptimaH.MIDSTEP`; analysis 26: without it,
every stay is half a step longer, and PLHIV is 1% higher by 2020).
"""
import numpy as np
import starsim as ss
import optima_prime as opp
import poplabel as pl
from host import AGE_LO, AGE_W, FEMALE, CHILD, CD4_RANGE, fixed_fraction
from common.cascade.interface import CascadeHost
from common.cascade.pathways import PLACES
from common.crn import uniforms, AgentDraws

UNDX, DX, CARE, LOST, SVL, USVL = range(1, 7)
NB, NP = len(opp.CD4), len(pl.POPS)
NG = (len(PLACES) - 1)*NB # Sources: place × CD4 band
_REF = {}


def ref():
    """ Optima's inputs, loaded once """
    if 'ref' not in _REF:
        _REF['ref'] = opp.load()
    return _REF['ref']


def at(arr, year, tvec):
    """ Linear interpolation of a series over Optima's time points (last axis), as optima_prime.Transmission.at() """
    i = int(np.clip(np.searchsorted(tvec, year, side='right') - 1, 0, len(tvec) - 2))
    w = np.clip((year - tvec[i])/(tvec[i+1] - tvec[i]), 0, 1)
    return arr[..., i]*(1 - w) + arr[..., i+1]*w


def leaving(ppl, uids, ti):
    """ Who of these dies or leaves in this step (already requested) """
    return (ppl.ti_dead.raw[uids] == ti) | (ppl.ti_removed.raw[uids] == ti)


def modules(sim):
    """ The modules the others read: D (Optima's, or None), T, H """
    return (sim.demographics.get('optima_dr') if hasattr(sim.demographics, 'get') else None,
            sim.diseases.get('optima_t'), sim.diseases.get('hiv'))


def pop_of(sim, uids):
    return sim.people.optima_pop.raw[uids]


def bg_survival(sim, uids):
    """ D's chance of surviving background death in Optima's step, for each (1 if D isn't Optima's) """
    d = modules(sim)[0]
    return d.bg_survival(uids) if d is not None and hasattr(d, 'bg_survival') else np.ones(len(uids))


def round_preserving(y):
    return ss.solvers.Compartmental.round_preserving(y)


class OptimaDR(ss.Demographics):
    """
    Optima's demography and populations (D and R): see the module docstring

    Args:
        host (class): the CascadeHost of H's model (who has HIV, who is on ART, and the mothers' places in care)
        pregnancy (bool): a pregnancy record per woman, for another model's cascade (ANC testing, eligibility in
            pregnancy, PMTCT, infant testing). Optima has no pregnancies, only births per woman by population and year,
            so a woman not pregnant conceives at a hazard r/(1 − r·GESTATION) (r her population's births per woman per
            year; pregnancies a year then match Optima's births a year), from her own random stream, and is pregnant
            for GESTATION. Births stay Optima's (aggregate, no mothers), except for PMTCT: instead of Optima's numpmtct
            share × its PMTCT efficacy, the mean efficacy of the cascade's PMTCT (`start_pmtct`) among pregnant women
            past 12 weeks who are diagnosed and not on ART, for diagnosed mothers not on ART; mothers on ART keep
            Optima's MTCT at full PMTCT coverage (2 × pmtcteff, its double count), whatever the cascade. Infected births to diagnosed mothers
            aren't diagnosed here (Optima's birth_dx is its cascade's); `six_weeks_old` gives each step's births six
            weeks on. Off (the default), nothing of this runs, and Optima′ is as before
        infant_dx (bool): diagnose infected births to diagnosed mothers (Optima's birth_dx); default: without `pregnancy`
    """
    GESTATION = 280/365 # Years
    TWELVE_WEEKS = 12*7/365
    SIX_WEEKS = 6*7/365

    def __init__(self, host, pregnancy=False, infant_dx=None, name='optima_dr', **kwargs):
        super().__init__(name=name, **kwargs)
        self.host_class, self.pregnancy = host, pregnancy
        self.infant_dx = not pregnancy if infant_dx is None else infant_dx
        self.debuts = self.born = self.twelve_weeks = self.six_weeks = ss.uids()
        self.born_by_ti = {}
        self.u_split, self.u_go, self.u_conceive, self.u_move = uniforms(), uniforms(), uniforms(), uniforms() # By slot (common/crn.py); u_move once per transfer
        self.u_births, self.u_arrive = uniforms(), uniforms() # Each woman's births, each resident's copies (Poisson, by their inverse CDF)
        self.u_child, self.u_mtct = AgentDraws(), AgentDraws() # Each birth's population and infection, from the mother's stream for the step
        self.poisson = ss.poisson(mean=0.0) # Its inverse CDF only
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.optima_pop = sim.people.add_state(ss.IntArr('optima_pop', default=-1))
        if self.pregnancy:
            for name in ('conceived', 'preg_until', 'pmtct_eff', 'pmtct_until'): # Years (pmtct_eff: efficacy)
                setattr(self, name, sim.people.add_state(ss.FloatArr(name, default=np.nan)))
        r = ref()
        sp = r.simpars
        pl.check(r)
        self.tvec = sp['tvec']
        self.bg = np.asarray(sp['death'], float)*opp.REF_DT # Probability per 0.2-year step, pops × time
        assert np.all(np.asarray(sp['propemigrate']) == 0), 'Emigration (propemigrate) is not handled'
        self.popsize = np.asarray(sp['popsize'], float)
        inflows = np.asarray(sp['agetransit']).sum(axis=0) + np.asarray(sp['birthtransit']).sum(axis=0)
        self.noinflows = np.nonzero(inflows == 0)[0]
        self.forcing = bool(sp['forcepopsize'])
        b = opp.Births(r) # Optima's births and MTCT arithmetic (rates, effmtct, pmtcteff, numpmtct)
        self.rates, self.effmtct, self.pmtcteff, self.numpmtct = b.rates, b.effmtct, b.pmtcteff, b.numpmtct
        people0 = r.raw['people'][:, :, 0]
        self.fracs = people0.sum(axis=0)/people0.sum()
        self.transfers = self.make_transfers(sp)
        return

    def make_transfers(self, sp):
        """ Ageing (with Optima's old band skip) and risk transitions, as optima_prime.make_disease declares them, in its order: (src, dst, rate per year by time) """
        n = len(self.tvec)
        out = []
        series = lambda x: np.broadcast_to(np.asarray(x, float), (n,)).copy()
        at_, a = np.asarray(sp['agetransit']), sp['agerate']
        onward = {i: j for i, j in zip(*np.nonzero(at_))}
        for i, j in onward.items():
            rate = at_[i, j]*a[i]
            if opp.OPTIONS.age_skip and j in onward:
                k = onward[j]
                skip = rate*at_[j, k]*a[j]*opp.REF_DT
                out.append((i, k, series(opp.OPTIONS.skip_scale*skip)))
                rate = rate - opp.OPTIONS.skip_scale*skip
            out.append((i, j, series(opp.OPTIONS.age_scale*rate)))
        rt = np.asarray(sp['risktransit'], float)
        size = np.asarray(sp['popsize'], float)
        for i, j in zip(*np.nonzero(rt)) if opp.OPTIONS.risk else []:
            r = 1 - np.exp(-opp.REF_DT/rt[i, j])
            out.append((i, j, series(r/opp.REF_DT)))
            out.append((j, i, series(r/opp.REF_DT*size[i]/size[j])))
        return out

    def init_post(self):
        super().init_post()
        uids = self.sim.people.auids
        order = np.argsort(self.u_split.rvs(uids), kind='stable') # Exactly the split, in a random order, as the declared engine's groups
        counts = round_preserving(self.fracs*len(uids)).astype(int)
        self.optima_pop[uids[order]] = np.repeat(np.arange(NP), counts)
        self.set_people(uids)
        return

    def set_people(self, uids):
        """ Sex and age from the population (age fixed within its band for each agent, as host.OptimaHost's) """
        p = self.optima_pop.raw[uids]
        ppl = self.sim.people
        ppl.female[uids] = FEMALE[p]
        ppl.age[uids] = AGE_LO[p] + fixed_fraction(ppl, uids, 0)*AGE_W[p]
        return

    @property
    def host(self):
        if getattr(self, '_host', None) is None:
            self._host = self.host_class(self.sim)
        return self._host

    def year(self):
        return self.t.now('year')

    def bg_prob(self):
        """ Optima's probability of background death in its 0.2-year step, by population, now """
        return at(self.bg, self.year(), self.tvec)

    def bg_survival(self, uids):
        return 1 - self.bg_prob()[self.optima_pop.raw[uids]]

    def survival_by_pop(self):
        return 1 - self.bg_prob()

    def places(self, uids):
        """ Each one's class (0 without HIV, 1 with HIV not on ART, 2 on ART), and whether diagnosed """
        h = self.host
        inf = np.asarray(h.infected(uids), bool)
        p = h.care_place(uids)
        if p is not None:
            p = np.asarray(p)
            on, dx = np.isin(p, [SVL, USVL]), inf & (p != UNDX)
        else:
            st = h.cascade_stage(uids)
            on, dx = np.asarray(st['on_art'], bool), inf & np.asarray(st['diagnosed'], bool)
        return np.where(on, 2, np.where(inf, 1, 0)), dx

    def step(self):
        sim, ppl = self.sim, self.sim.people
        ti, dt, year, scale = self.ti, self.t.dt_year, self.year(), sim.current_scale
        au = ppl.auids
        pop = self.optima_pop.raw[au]
        cls, dx = self.places(au)
        y0 = np.bincount(cls*NP + pop, minlength=3*NP).reshape(3, NP)*scale # People, by class × population, at the start of the step

        arrive, leave = self.forcing_flows(y0, year, dt)

        # Background death (among those who survive HIV in Optima's step) and departures, as competing risks
        hb = self.bg_prob()[pop]/opp.REF_DT*self.hiv_survival(au)
        hl = leave[cls, pop]
        tot = hb + hl
        p = -np.expm1(-tot*dt)
        u = self.u_go.rvs(au)
        go = u < p
        die = go & (u < p*np.divide(hb, tot, out=np.zeros_like(tot), where=tot > 0))
        ppl.request_death(au[die], cause=self)
        ppl.request_removal(au[go & ~die])

        if self.pregnancy:
            self.step_pregnancy(au, pop, year, dt)

        # Births, with mother-to-child transmission (optima_prime.Births), from the start of the step: each woman's
        rates = at(self.rates, year, self.tvec) # Births per woman a year, mother's population × child's
        r = rates.sum(axis=1)[pop]
        self.poisson.set(mean=r*dt)
        n = self.poisson.ppf(self.u_births.rvs(au)).astype(int)
        moms, mp = np.repeat(au, n), np.repeat(pop, n)
        cum = np.cumsum(rates[mp], axis=1)
        child = np.minimum((cum <= (self.u_child.draw(moms)*cum[:, -1])[:, None]).sum(axis=1), NP - 1) # Optima's split of her population's births
        hit = self.u_mtct.draw(moms) < np.repeat(self.mtct(au, pop, cls, dx, year, scale), n)
        dxm = np.repeat(dx, n)

        # Arrivals (population forcing): copies of residents at the start of the step, of the population and class
        size = np.bincount(cls*NP + pop, minlength=3*NP).reshape(3, NP) # Residents, by class × population
        lam = np.divide(arrive, size*scale, out=np.zeros_like(arrive), where=size > 0)
        lam[2] = 0 # No arrivals on ART
        self.poisson.set(mean=lam[cls, pop])
        k = self.poisson.ppf(self.u_arrive.rvs(au)).astype(int)
        donors = np.repeat(au, k)

        # Births and arrivals made together, each from the agent it comes from (its mother, or the resident it copies),
        # so that, where Starsim gives children slots from their parent's (ss.options.crn_newborns), each has the same
        # slot in every run of the cell; an arrival's parent is then cleared (it is a copy, not a child)
        made = self.grow(np.concatenate([child, np.repeat(pop, k)]), parent=np.concatenate([moms, donors]))
        new, arrivals = made[:len(moms)], made[len(moms):]
        ppl.parent[arrivals] = -1
        kids = [new[~hit], new[hit & ~dxm], new[hit & dxm]] # Without HIV; with HIV, to undiagnosed and to diagnosed mothers
        dis = modules(sim)[2]
        infected = ss.uids(np.concatenate(kids[1:]))
        if len(infected):
            dis.infect(infected, source=-1, route='birth')
            if len(kids[2]) and self.infant_dx:
                self.host.test(kids[2]) # Infected at birth to a diagnosed mother: diagnosed (Optima's birth_dx)
        self.born = ss.uids(np.concatenate(kids))
        if self.pregnancy: # Births six weeks on (by step: newborns' ages are drawn within the 0-5 band)
            self.born_by_ti[ti] = self.born
            self.six_weeks = self.born_by_ti.pop(ti - int(round(self.SIX_WEEKS/dt)), ss.uids())

        if len(donors):
            self.clone(arrivals, donors)

        # Ageing and risk transfers, each in turn (as the declared engine takes them), for everyone now
        au = ppl.auids
        pop0 = self.optima_pop.raw[au].copy()
        p = pop0.copy()
        for src, dst, rate in self.transfers: # One call of u_move for each, whoever is in it
            idx = np.flatnonzero(p == src)
            r = at(rate, year, self.tvec)
            moving = idx[self.u_move.rvs(au[idx]) < -np.expm1(-max(r, 0)*dt)]
            p[moving] = dst
        self.optima_pop[au] = p
        self.debuts = au[CHILD[pop0] & ~CHILD[p] & (AGE_LO[p] >= 15)]
        self.set_people(au)
        return

    def forcing_flows(self, y0, year, dt):
        """ Population forcing (agents.ForcePopsize) by class (people: without HIV, with HIV not on ART, on ART × population, at the start of the step): populations with no inflows gain or lose people without HIV to match their size, then everyone not on ART is scaled to match it. Returns arrivals (people this step) and departures (rate per year) by class × population """
        arrive, leave = np.zeros((3, NP)), np.zeros((3, NP))
        if not self.forcing:
            return arrive, leave
        y = y0.copy()
        target = np.array([np.interp(year, self.tvec, row) for row in self.popsize])
        j = self.noinflows
        new = target[j] - y[:, j].sum(axis=0)
        y[0, j] *= 1 + new/np.maximum(y[0, j], 1e-9)
        wanted = target - y[2]
        y[:2] *= wanted/np.maximum(y[:2].sum(axis=0), 1e-9)
        delta = y - y0
        arrive = np.maximum(delta, 0)
        leave = -np.log1p(np.maximum(np.minimum(delta, 0)/np.maximum(y0, 1e-9), -1 + 1e-9))/dt
        return arrive, leave

    def step_pregnancy(self, au, pop, year, dt):
        """ Deliveries, then conceptions among women not pregnant (from the start of the step), and who reaches 12 weeks this step """
        preg_until = self.preg_until.raw[au]
        done = au[preg_until <= year]
        self.preg_until[done] = np.nan
        self.conceived[done] = np.nan
        r = at(self.rates, year, self.tvec).sum(axis=1)[pop]
        open_ = np.isnan(preg_until) | (preg_until <= year)
        h = r/np.maximum(1 - r*self.GESTATION, 1e-9)
        new = au[open_ & (r > 0) & (self.u_conceive.rvs(au) < -np.expm1(-h*dt))]
        self.conceived[new] = year
        self.preg_until[new] = year + self.GESTATION
        c = self.conceived.raw[au]
        self.twelve_weeks = au[(c + self.TWELVE_WEEKS > year - 1e-9) & (c + self.TWELVE_WEEKS <= year + dt - 1e-9)]
        return

    def pmtct_share(self, au, cls, dx, year):
        """ Mean PMTCT efficacy among pregnant women past their first ANC visit (12 weeks) who are diagnosed and not on
        ART (0 if none are): the status pregnancies have at delivery (those before the visit can't have PMTCT yet) """
        preg = (self.preg_until.raw[au] > year) & (self.conceived.raw[au] + self.TWELVE_WEEKS <= year)
        who = au[preg & dx & (cls == 1)]
        if not len(who):
            return 0.0
        e = np.where(self.pmtct_until.raw[who] > year, self.pmtct_eff.raw[who], 0.0)
        return float(np.nan_to_num(e).mean())

    def births(self, pop, cls, dx, year, scale, au=None):
        """ Births per year into each population (optima_prime.Births, projects before 2.12.0): without HIV, with HIV to undiagnosed mothers, and with HIV to diagnosed mothers; from each agent's population, class and diagnosis at the start of the step """
        total = np.bincount(pop, minlength=NP)*scale
        undx = np.bincount(pop[(cls == 1) & ~dx], minlength=NP)*scale
        alldx = np.bincount(pop[dx], minlength=NP)*scale
        alltx = np.bincount(pop[cls == 2], minlength=NP)*scale
        rates = at(self.rates, year, self.tvec)
        eps = 1e-3
        pregdx = (alldx*rates.sum(axis=1)).sum()*opp.REF_DT
        proppmtct = min(at(self.numpmtct, year, self.tvec)*opp.REF_DT/(eps*opp.REF_DT + pregdx), 1)
        effmtct, pmtcteff = at(self.effmtct, year, self.tvec), at(self.pmtcteff, year, self.tvec)
        births = rates.T @ total
        mtctundx = rates.T @ undx*effmtct
        if self.pregnancy: # The cascade's PMTCT per mother for the diagnosed not on ART (see the class docstring); mothers on ART keep Optima's MTCT at full PMTCT coverage (its double count: 2 × pmtcteff)
            mtctdx = rates.T @ (alldx - alltx)*effmtct*(1 - self.pmtct_share(au, cls, dx, year)) + rates.T @ alltx*2*pmtcteff
        else:
            mtctdx = rates.T @ alldx*(proppmtct*pmtcteff + (1 - proppmtct)*effmtct) + rates.T @ alltx*pmtcteff # Mothers on ART count as both on treatment and eligible for PMTCT, as in Optima
        return births - mtctundx - mtctdx, mtctundx, mtctdx

    def mtct(self, au, pop, cls, dx, year, scale):
        """ Each woman's chance that a birth of hers has HIV: `births()`' arithmetic per mother (0 without HIV, effmtct
        undiagnosed, and for the diagnosed the PMTCT mix Optima gives them; so the births of each kind summed over
        women are `births()`'), at most 1 """
        effmtct, pmtcteff = at(self.effmtct, year, self.tvec), at(self.pmtcteff, year, self.tvec)
        q = np.where((cls == 1) & ~dx, effmtct, 0.0)
        if self.pregnancy:
            q = np.where(dx & (cls == 1), effmtct*(1 - self.pmtct_share(au, cls, dx, year)), q)
            q = np.where(cls == 2, 2*pmtcteff, q)
        else:
            rates = at(self.rates, year, self.tvec)
            alldx = np.bincount(pop[dx], minlength=NP)*scale
            pregdx = (alldx*rates.sum(axis=1)).sum()*opp.REF_DT
            proppmtct = min(at(self.numpmtct, year, self.tvec)*opp.REF_DT/(1e-3*opp.REF_DT + pregdx), 1)
            q = np.where(dx, proppmtct*pmtcteff + (1 - proppmtct)*effmtct, q) + np.where(cls == 2, pmtcteff, 0.0)
        return np.clip(q, 0, 1)

    def hiv_survival(self, uids):
        h = modules(self.sim)[2]
        return h.hiv_survival(uids) if h is not None and hasattr(h, 'hiv_survival') else np.ones(len(uids))

    def grow(self, pops, parent=None):
        """ New agents in these populations (with their mothers, for births) """
        if not len(pops):
            return ss.uids()
        new = self.sim.people.grow(len(pops), parent=parent)
        self.optima_pop[new] = pops
        self.set_people(new)
        return new

    SKIP = {'uid', 'slot', 'parent', 'alive', 'ti_dead', 'ti_removed', 'scale', 'cause_of_death', 'age', 'female', 'optima_pop',
            'conceived', 'preg_until', 'pmtct_eff', 'pmtct_until'} # Arrivals aren't pregnant

    def clone(self, new, donors):
        """ New agents as copies of others: every array of the people and modules but Starsim's own, the population's
        and the networks' (a copy has none of its donor's partnerships, queue entries or partnership flags) """
        nets = set(self.sim.networks.keys())
        for key, arr in self.sim.people.states.items():
            if key in self.SKIP or getattr(arr, 'shared', None) is not None or key.split('.')[0] in nets:
                continue
            arr[new] = arr.raw[donors]
        return


class OptimaT(ss.Disease):
    """
    Optima's force of infection by population pair (optima_prime.Transmission) on agents: see the module docstring

    Args:
        host (class): the CascadeHost of H's model (each source's place in care and CD4 band)
        hiv (str): the name of H's module
        beta (float): transmission scale, multiplying Optima's per-act probabilities (tier 2's knob; 1 changes nothing)
    """
    ROUTE = 4 # The route of its infections in H's log (EMOD's relationship types are 0-3)
    RELATIVE = True # Another model's H (analysis 27): its infectiousness relative to its own untreated chronic level (`chronic_infectiousness()`), times Optima's, so the level is T's and H gives its shape by stage and ART. False: per act as H gives it, over transmfi (the level is H's)

    def __init__(self, host=None, hiv='hiv', name='optima_t', beta=1.0, **kwargs):
        super().__init__(name=name, **kwargs)
        self.host_class, self.hivname, self.beta = host, hiv, beta
        self.u_hit, self.u_cell, self.u_pick = uniforms(), uniforms(), uniforms() # By slot (common/crn.py): infection, then the source's group and an agent in it
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.circumcised = sim.people.add_state(ss.BoolArr('circumcised', default=False))
        r = ref()
        sp = r.simpars
        self.foi = opp.Transmission(r) # Its arrays: partnerships, acts, per-act probabilities, condoms, susceptibility (alleff), force, inhomo
        if self.beta != 1:
            self.foi.trans = self.foi.trans*self.beta
        assert np.all(np.asarray(sp['propemigrate']) == 0), 'Emigration (propemigrate) is not handled'
        self.dxfactor = 1 - sp['effdx']
        self.base = sp['transmfi'] # H's infectiousness() is per act for a man's insertive act (EMOD's Base_Infectivity's sense); Optima's per-act probability by direction is relative to it
        self.chronic = sp['cd4transgt500']*sp['transnorm'] # An untreated chronic infection's infectiousness over transmfi
        self.n_start = 0
        return

    @property
    def hiv(self):
        return self.sim.diseases[self.hivname]

    @property
    def host(self):
        if getattr(self, '_host', None) is None:
            self._host = (self.host_class or ModulesHost)(self.sim)
        return self._host

    def sources(self, uids):
        """ Each infected agent's source group (place × CD4 band) and infectiousness (H's, relative to Optima's base, times effdx: once diagnosed, and once more on ART) """
        h = self.host
        place = h.care_place(uids)
        if place is None:
            st = h.cascade_stage(uids)
            place = np.where(st['on_art'], np.where(st['suppressive'], SVL, USVL), np.where(st['diagnosed'], DX, UNDX))
        place = np.asarray(place)
        band = np.asarray(h.cd4_band(uids))
        rel = np.asarray(self.hiv.infectiousness(uids), float)
        if self.RELATIVE and not isinstance(self.hiv, OptimaH): # Another model's H: relative to its untreated chronic level, at Optima's (cd4transgt500 × transnorm over transmfi)
            rel = rel/self.hiv.chronic_infectiousness()*self.chronic
        else:
            rel = rel/self.base
        rel = rel*self.dxfactor**((place != UNDX).astype(int) + np.isin(place, [SVL, USVL]))
        return (place - 1)*NB + band, rel

    def start_step(self):
        """ The force of infection, from the agents at the start of the step (as Optima′'s counts) """
        super().start_step()
        sim, f = self.sim, self.foi
        ppl = sim.people
        self.n_start = ppl.uid.len_used
        year = self.t.now('year')
        au = ppl.auids
        pop = pop_of(sim, au)
        allpeople = np.maximum(np.bincount(pop, minlength=NP), 1e-300)
        inf = au[self.hiv.infected.raw[au]]
        g, rel = self.sources(inf)
        ip = pop_of(sim, inf)
        effprev = np.bincount(g*NP + ip, weights=rel, minlength=NG*NP).reshape(NG, NP)/allpeople # Sources × populations
        prev = np.bincount(ip, minlength=NP)/allpeople
        h = f.inhomopar
        inhomo = (h + f.eps)/(np.exp(h + f.eps) - 1)*np.exp(h*(1 - prev))
        acts = f.at(f.acts, year)*opp.REF_DT
        whole, frac = np.floor(acts), acts - np.floor(acts)
        alleff = f.at(f.alleff, year)[f.p1]
        q = (f.at(f.trans, year)*f.at(f.cond, year))[:, None, None]*alleff[:, :, None]*effprev[:, f.p2].T[:, None, :] # Partnerships × circ × sources
        noinf = (1 - np.minimum(frac[:, None, None]*q, 1))*(1 - np.minimum(q*(whole[:, None, None] != 0), 1))**whole[:, None, None]
        lognoinf = np.zeros((NP, NP) + q.shape[1:])
        np.add.at(lognoinf, (f.p1, f.p2), np.log(noinf))
        self.parts = 1 - np.exp(lognoinf) # Acquiring pop × partner pop × circ × source
        part = self.parts.sum(axis=1)
        bg = 1 - self.survival_by_pop()
        prob = part.sum(axis=2).T*f.force*inhomo*(1 - bg)
        prob = np.minimum(prob, 1 - f.eps - bg.max())
        self.rate = prob/opp.REF_DT # Circ × acquiring pop, per year
        return

    def survival_by_pop(self):
        d = modules(self.sim)[0]
        return d.survival_by_pop() if d is not None and hasattr(d, 'survival_by_pop') else np.ones(NP)

    def step(self):
        """
        Exposure, after the cascade (as EmodT's): infections at the force of the step's start among those without HIV
        who were here at its start and aren't dying or leaving; each one's source drawn from the parts of the force on
        the recipient's population and circumcision (a source group), then an agent in it now (as host.OptimaTracker
        drew them); then H's `infect()`
        """
        super().step()
        sim, ppl = self.sim, self.sim.people
        au = ppl.auids
        au = au[~leaving(ppl, au, self.ti)]
        hiv = self.hiv
        inf = hiv.infected.raw[au]
        sus = au[~inf & (au < self.n_start)]
        c = (self.circumcised.raw[sus] & ~ppl.female.raw[sus]).astype(int)
        p = -np.expm1(-self.rate[c, pop_of(sim, sus)]*self.t.dt_year)
        hit = self.u_hit.rvs(sus) < p
        new, circ = sus[hit], c[hit]
        ucell, upick = self.u_cell.rvs(new), self.u_pick.rvs(new)
        if not len(new):
            return
        cand = au[inf]
        g, _ = self.sources(cand)
        key = pop_of(sim, cand)*NG + g
        order = np.argsort(key, kind='stable')
        cand, key = cand[order], key[order]
        cells = np.arange(NP*NG)
        start = np.searchsorted(key, cells)
        count = np.searchsorted(key, cells, side='right') - start
        has = (count > 0).reshape(NP, NG)
        rpop = pop_of(sim, new)
        dst, src = [], []
        for cc in (0, 1):
            for i in np.unique(rpop[circ == cc]):
                m = (rpop == i) & (circ == cc)
                who = new[m]
                w = self.parts[i, :, cc, :]*has
                if w.sum() <= 0:
                    w = has.astype(float)
                cum = np.cumsum((w/w.sum()).ravel())
                cell = np.minimum(np.searchsorted(cum, ucell[m], side='right'), w.size - 1) # As rng.choice(), by the recipient's own uniform
                pick = start[cell] + (upick[m]*count[cell]).astype(int) # An agent of the group, by position (analyses/41_crn_safe)
                dst.append(who); src.append(cand[pick])
        dst, src = ss.uids(np.concatenate(dst)), np.concatenate(src)
        hiv.infect(dst, source=src, route=np.full(len(dst), self.ROUTE))
        return


class OptimaH(ss.Disease):
    """ Optima's natural history and ART biology on agents: see the module docstring """
    MIDSTEP = True # Entering a band during a step, its rates for the rest of it, as the declared engine (False: rates over whole steps only, for those in a band at the step's start, as code usually is)

    def __init__(self, host=None, name='hiv', **kwargs):
        super().__init__(name=name, **kwargs)
        self.host_class = host or ModulesHost
        self.u_draw = [uniforms(), uniforms()] # By slot (common/crn.py): the step's draw, and the second over half a step for those who moved band
        self.define_states(
            ss.BoolArr('infected', default=False, label='Infected'),
            ss.IntArr('place', default=0), # pathways.PLACES: 0 without HIV, then undx, dx, care, lost, svl, usvl
            ss.IntArr('band', default=-1), # CD4 band (optima_prime.CD4)
            ss.FloatArr('ti_infected'),
            ss.BoolArr('ever_treated', default=False),
            ss.BoolArr('symptomatic', default=False),
            ss.FloatArr('lowest_cd4', default=np.inf),
            ss.FloatArr('span', default=1.0), # Steps of the band's rates at the next draw (1.5 if infected after this step's draw)
        )
        self.new_uids = self.dead_uids = self.newly_symptomatic = ss.uids()
        self.sexual, self.n_new, self._new, self._sexual = (ss.uids(), np.zeros(0, int)), 0, [], []
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        sp = ref().simpars
        assert np.all(np.asarray(sp['hivdeath']) == 1), 'Relative HIV death rates other than 1 are not handled'
        R = opp.REF_DT
        d = np.array([sp[f'death{k}'] for k in opp.CD4])*R # Probability of HIV death in a step of 0.2 years, by band
        self.death = np.array([d, d*sp['deathsvl'], d*sp['deathusvl']]) # Off ART, on svl, on usvl × band
        tau = np.array([sp['progacute'], sp['proggt500'], sp['proggt350'], sp['proggt200'], sp['proggt50']])
        prog = 1 - np.exp(-R/tau)
        svlrecov = 1 - np.exp(-R/np.array([np.inf, np.inf, sp['svlrecovgt350'], sp['svlrecovgt200'], sp['svlrecovgt50'], sp['svlrecovlt50']]))
        u = lambda key: sp[key]*R
        up, down = np.zeros((3, NB)), np.zeros((3, NB)) # Probabilities per 0.2 years of moving one band down in CD4 (up the list) or up in CD4, as optima_prime's cd4moves
        up[0, :5] = prog # Off ART: progression (none from lt50)
        up[1, 0] = prog[0] # On svl: acute to gt500, recovery from gt350 down
        down[1, 2:] = svlrecov[2:]
        up[2, 0] = prog[0] # On usvl
        up[2, 1] = u('usvlproggt500')
        for i in range(2, 5):
            down[2, i], up[2, i] = u(f'usvlrecov{opp.CD4[i]}'), u(f'usvlprog{opp.CD4[i]}')
        down[2, 5] = u('usvlrecovlt50')
        self.up, self.down = up, down
        self.cd4trans = np.array([sp[f'cd4trans{k}'] for k in opp.CD4])*sp['transnorm']
        self.txfactor = np.array([1, 1 - sp['efftxsupp'], 1 - sp['efftxunsupp']])
        self.base = sp['transmfi']
        self._new = []
        self.n_start = 0
        return

    def arm(self, uids):
        """ 0 off ART, 1 suppressed (svl), 2 unsuppressed (usvl) """
        p = self.place.raw[uids]
        return np.where(p == SVL, 1, np.where(p == USVL, 2, 0))

    # The H interface
    def infect(self, uids, source=-1, route='seed', fast_forward=False):
        """
        New infections (EmodH's interface): into acute, undiagnosed; returns those infected (not infected already)

        Args:
            uids (uids): who
            source (int/array): each one's source, -1 for none
            route (str/array): 'seed', 'birth', or (sexual transmissions) each one's route, which makes them the step's `sexual`
            fast_forward (bool): EmodS's seeds partway through their course; Optima's own seeds have bands (`seed()`), so here into acute as any
        """
        uids = ss.uids(uids)
        new = ~self.infected.raw[uids]
        uids, source = uids[new], np.broadcast_to(source, new.shape)[new]
        if len(uids):
            self.infected[uids] = True
            self.place[uids] = UNDX
            self.band[uids] = 0
            self.ti_infected[uids] = self.ti
            self.span[uids] = 1.5 if getattr(self, '_drawn', None) == self.ti else 1.0 # Infected after this step's draw: the rest of this step at the next
            self._new.append(uids)
            if not isinstance(route, str):
                self._sexual.append((uids, np.asarray(source)))
        return uids

    def seed(self, uids, band):
        """ For S: people with HIV at the start, in a CD4 band, undiagnosed (the host then places them in care) """
        self.infected[uids] = True
        self.place[uids] = UNDX
        self.band[uids] = band
        self.ti_infected[uids] = -1
        return

    def infectiousness(self, uids):
        """ Per-act transmission probability for a man's insertive act (Optima's transmfi, as EMOD's Base_Infectivity is before the woman's multiplier), times Optima's cd4trans by band (times transnorm) and its ART factors (effdx is T's) """
        b = self.band.raw[uids]
        out = self.base*np.where(b >= 0, self.cd4trans[np.maximum(b, 0)], 0.0)*self.txfactor[self.arm(uids)]
        return np.where(self.infected.raw[uids], out, 0.0)

    def chronic_infectiousness(self):
        """ The per-act probability of an untreated chronic infection (CD4 > 500): transmfi × cd4transgt500 × transnorm """
        return self.base*self.cd4trans[1]

    def hiv_survival(self, uids):
        """ The chance of surviving HIV in Optima's step of 0.2 years (1 without HIV): Optima applies death first, and other moves to those who survive """
        b = self.band.raw[uids]
        d = self.death[self.arm(uids), np.maximum(b, 0)]
        return np.where(self.infected.raw[uids], 1 - d, 1.0)

    def cd4(self, uids):
        out = np.full(len(uids), np.inf)
        f = fixed_fraction(self.sim.people, uids, 1)
        b = self.band.raw[uids]
        for i, (lo, hi) in enumerate(CD4_RANGE.values()):
            m = self.infected.raw[uids] & (b == i)
            out[m] = lo + f[m]*(hi - lo)
        return out

    def on_art(self, uids):
        return np.isin(self.place.raw[uids], [SVL, USVL])

    def start_art(self, uids, arm):
        """ From any place off ART with HIV into svl ('suppressive') or usvl, in the same band """
        uids = ss.uids(uids)
        u = uids[self.infected.raw[uids] & ~self.on_art(uids)]
        self.place[u] = SVL if arm == 'suppressive' else USVL
        self.ever_treated[u] = True
        return u

    def stop_art(self, uids):
        uids = ss.uids(uids)
        u = uids[self.on_art(uids)]
        self.place[u] = LOST
        return u

    def go_on_art(self, uids, *args, arm='suppressive', **kwargs):
        """ EmodH's name (its table, multiplier and days to suppression are EMOD's, so not used): start_art() """
        return self.start_art(uids, arm)

    def go_off_art(self, uids):
        """ EmodH's name: stop_art() """
        return self.stop_art(uids)

    def switch_arm(self, uids, arm):
        uids = ss.uids(uids)
        src, dst = (USVL, SVL) if arm == 'suppressive' else (SVL, USVL)
        u = uids[self.place.raw[uids] == src]
        self.place[u] = dst
        return u

    def start_step(self):
        super().start_step()
        self.n_start = self.sim.people.uid.len_used
        self._new, self._sexual = [], []
        return

    def draw(self, uids, span, k=0):
        """ HIV death, and the band moves off ART (progression) and on ART (recovery and progression), as one competing draw over `span` steps for each (from `u_draw[k]`); returns those who moved band """
        sim, ppl = self.sim, self.sim.people
        arm, b = self.arm(uids), self.band.raw[uids]
        d = self.death[arm, b]
        surv = (1 - d)*bg_survival(sim, uids)
        R = opp.REF_DT
        hd, hu, hn = d/R, self.up[arm, b]*surv/R, self.down[arm, b]*surv/R
        tot = hd + hu + hn
        p = -np.expm1(-tot*self.t.dt_year*span)
        x = self.u_draw[k].rvs(uids)*np.divide(tot, p, out=np.zeros_like(tot), where=p > 0) # Where in the hazards each falls, if they leave
        go = x < tot
        dead = uids[go & (x < hd)]
        upm = go & (x >= hd) & (x < hd + hu)
        dnm = go & (x >= hd + hu)
        self.band[uids[upm]] = b[upm] + 1
        self.band[uids[dnm]] = b[dnm] - 1
        if len(dead):
            ppl.request_death(dead, cause=self)
            self._dead.append(dead)
        return uids[upm | dnm]

    def step_state(self):
        """
        HIV death, progression off ART and CD4 moves on ART (one competing draw), for those with HIV and not dying or
        leaving. As the declared engine runs Optima′ as agents, someone who enters a band during a step faces its rates
        for the rest of that step (on average half): those who move band in this draw draw again over half a step;
        those new this step (infected at birth, or arrived) over half a step; and those infected after the last draw
        (by T's exposure) over one and a half steps
        """
        super().step_state()
        sim, ppl, ti = self.sim, self.sim.people, self.ti
        au = ppl.auids
        au = au[self.infected.raw[au]]
        au = au[~leaving(ppl, au, ti)]
        self._dead = []
        if self.MIDSTEP:
            span = np.where(au >= self.n_start, 0.5, self.span.raw[au])
            moved = self.draw(au, span)
            self.span[au] = 1.0
            moved = moved[~leaving(ppl, moved, ti)]
            if len(moved):
                self.draw(moved, 0.5, k=1)
        else:
            au = au[(au < self.n_start) & (self.ti_infected.raw[au] < ti)]
            self.draw(au, 1.0)
        self._drawn = ti
        self.dead_uids = ss.uids(np.concatenate(self._dead)) if self._dead else ss.uids()
        au = ppl.auids
        aids = au[self.infected.raw[au] & (self.band.raw[au] >= opp.AIDS) & ~self.symptomatic.raw[au]]
        self.symptomatic[aids] = True
        self.newly_symptomatic = aids
        return

    def step(self):
        """ The step's infections, once T's exposure is done (EmodH's names): `new_uids` (every route), `sexual` (recipients, sources) and `n_new` """
        super().step()
        self.new_uids = ss.uids(np.concatenate(self._new)) if self._new else ss.uids()
        self.sexual = (ss.uids(np.concatenate([u for u, _ in self._sexual])), np.concatenate([x for _, x in self._sexual]).astype(int)) if self._sexual else (ss.uids(), np.zeros(0, int))
        self.n_new = len(self.sexual[0])
        return


class OptimaS(ss.Intervention):
    """
    Optima's state in 1990: each population's shares of the 38 states, exactly in each population (with at least one
    agent in each state with people, as the declared engine)

    Args:
        host (class): the CascadeHost of H's model
        shares (array): states × populations, in place of Optima's own 1990 shares (e.g. another model's state, measured_state.py)
        year (float): place the state at the first step at or after this year, on the people then; None (default), at the start
        labeller (func): `labeller(sim, uids)`, each one's Optima population when D isn't Optima's (poplabel.emod_label); None, D's `optima_pop`
    """
    def __init__(self, host=None, name='optima_s', shares=None, year=None, labeller=None, **kwargs):
        super().__init__(name=name, **kwargs)
        self.host_class = host
        self.shares, self.year, self.labeller = shares, year, labeller
        self.placed = False
        self.u_split = uniforms() # By slot (common/crn.py)
        return

    def init_post(self):
        super().init_post()
        if self.year is None:
            self.place()
        return

    def place(self):
        """ Place the state on the people now present """
        self.placed = True
        sim = self.sim
        r = ref()
        names = [s.replace('-', '_') for s in r.settings['statelabels']]
        people0 = r.raw['people'][:, :, 0]
        shares = people0/people0.sum(axis=0) if self.shares is None else np.asarray(self.shares) # States × pops
        uids = sim.people.auids
        pop = pop_of(sim, uids) if self.labeller is None else self.labeller(sim, uids)
        assert (pop >= 0).all(), 'S needs each agent\'s Optima population (D)'
        plan, wanted, placed = {}, np.zeros(len(names)), np.zeros(len(names))
        for g in range(NP):
            inds = uids[pop == g]
            inds = inds[np.argsort(self.u_split.rvs(inds), kind='stable')] # One call per population (a fixed number)
            want = shares[:, g]*len(inds)
            n = round_preserving(want)
            plan[g] = (inds, want, n)
            wanted += want; placed += n
        for i in np.flatnonzero((wanted > 0) & (placed == 0)): # One agent instead of none, in the population that wanted the most, from its largest state
            g = max(plan, key=lambda g: plan[g][1][i])
            n = plan[g][2]
            if n.max() > 1:
                n[np.argmax(n)] -= 1
                n[i] += 1
        h = self.host_class(sim)
        dis = sim.diseases.hiv
        for g, (inds, _, n) in plan.items():
            edges = np.cumsum(np.append(0, n)).astype(int)
            for i, name in enumerate(names):
                who = ss.uids(inds[edges[i]:edges[i+1]])
                if not len(who) or name == 'susreg':
                    continue
                if name == 'progcirc':
                    h.circumcise(who)
                    continue
                c, k = name.split('_')
                if hasattr(dis, 'seed'):
                    dis.seed(who, opp.CD4.index(k))
                else:
                    dis.infect(who, fast_forward=True)
                if c != 'undx':
                    h.test(who)
                if c in ('care', 'lost'):
                    h.link_to_care(who)
                if c == 'lost':
                    h.lose_from_care(who)
                if c in opp.TREATED:
                    h.start_art(who, 'suppressive' if c == 'svl' else 'nonsuppressive')
        return

    def step(self):
        if self.year is not None and not self.placed and self.t.now('year') >= self.year - 1e-9:
            self.place()
        return


class ModulesHost(CascadeHost):
    """ `CascadeHost` on Optima′'s modules: as host.OptimaHost (its docstring), reading H's places and bands, D's populations, T's sources """
    def __init__(self, sim):
        super().__init__(sim)
        self.ppl = sim.people
        self.dis = sim.diseases.hiv
        return

    def pop(self, uids):
        return self.ppl.optima_pop.raw[uids]

    def place(self, uids):
        return self.dis.place.raw[uids]

    # People
    def age_years(self, uids):
        return self.ppl.age.raw[uids]

    def female(self, uids):
        return self.ppl.female.raw[uids]

    @property
    def d(self):
        d = modules(self.sim)[0]
        return d if d is not None and getattr(d, 'pregnancy', False) else None

    def pregnant(self, uids):
        if self.d is None:
            return np.zeros(len(uids), bool)
        return self.d.preg_until.raw[uids] > self.d.year()

    def post_debut(self, uids):
        return self.ppl.age.raw[uids] >= 15

    def dying(self, uids):
        return leaving(self.ppl, uids, self.sim.ti)

    def risk(self, uids):
        return np.where(self.pop(uids) <= pl.CLIENTS, 2, 1)

    # Events
    def debuts(self):
        d = modules(self.sim)[0]
        return d.debuts if d is not None else ss.uids()

    def newly_symptomatic(self):
        return self.dis.newly_symptomatic

    def twelve_weeks_pregnant(self):
        return self.d.twelve_weeks if self.d is not None else ss.uids()

    def six_weeks_old(self):
        return self.d.six_weeks if self.d is not None else ss.uids()

    # HIV
    def infected(self, uids):
        return self.dis.infected.raw[uids]

    def test(self, uids):
        uids = ss.uids(uids)
        pos = self.infected(uids)
        u = uids[self.place(uids) == UNDX]
        self.dis.place[u] = DX
        return pos

    def cd4(self, uids):
        return self.dis.cd4(uids)

    def record_cd4(self, uids):
        lc = self.dis.lowest_cd4
        lc[uids] = np.minimum(lc.raw[uids], self.cd4(uids))
        return lc.raw[uids]

    def who_stage(self, uids):
        c = self.cd4(uids)
        return np.select([c >= 500, c >= 350, c >= 200], [1, 2, 3], 4).astype(float)

    def on_art(self, uids):
        return self.dis.on_art(uids)

    def start_art(self, uids, arm):
        self.dis.start_art(uids, arm)

    def stop_art(self, uids):
        self.dis.stop_art(uids)

    def start_pmtct(self, uids, efficacy, days):
        """ PMTCT per woman, read by D's births (OptimaDR with `pregnancy`) """
        if not len(uids):
            return
        if self.d is None:
            raise NotImplementedError('Optima′ has no PMTCT per mother without its pregnancy record (OptimaDR(pregnancy=True))')
        self.d.pmtct_eff[uids] = efficacy
        self.d.pmtct_until[uids] = self.d.year() + days/365

    def circumcise(self, uids):
        uids = ss.uids(uids)
        men = uids[~self.female(uids) & ~self.infected(uids) & ~self.ppl.circumcised.raw[uids]]
        self.ppl.circumcised[men] = True
        return men

    def start_prep(self, uids, efficacy, days):
        """ Nothing: Optima's PrEP is a coverage by population in its T's force of infection, which reads no PrEP per
        person, so another model's cascade (EMOD's PrEP flows, analysis 27) gives PrEP that acts on nothing here """
        return

    # Places in care (common/cascade/pathways.py)
    def care_place(self, uids):
        return self.place(uids)

    def cd4_band(self, uids):
        return np.maximum(self.dis.band.raw[uids], 0)

    def population(self, uids):
        return np.array(pl.POPS)[self.pop(uids)]

    def rate_scale(self, uids):
        """ Optima′ moves people in its cascade among those who survive its step of 0.2 years: H's survival, times D's """
        return self.dis.hiv_survival(uids)*bg_survival(self.sim, uids)

    def link_to_care(self, uids):
        uids = ss.uids(uids)
        u = uids[np.isin(self.place(uids), [DX, LOST])]
        self.dis.place[u] = CARE

    def lose_from_care(self, uids):
        uids = ss.uids(uids)
        u = uids[self.place(uids) == CARE]
        self.dis.place[u] = LOST

    def switch_arm(self, uids, arm):
        self.dis.switch_arm(uids, arm)

    # Measurement
    def cascade_stage(self, uids):
        p = self.place(uids)
        inf = self.infected(uids)
        on = np.isin(p, [SVL, USVL])
        diagnosed = inf & (p != UNDX)
        ever = self.dis.ever_treated.raw[uids] | on
        category = np.select([~diagnosed, on, ever], ['undiagnosed', 'on_art', 'interrupted'], 'diagnosed_never_treated')
        category = np.where(inf, category, '')
        return dict(diagnosed=diagnosed, on_art=on, suppressive=p == SVL, ever_treated=ever, category=category)

    # For common/outputs.py
    def sexual_pairs(self):
        return self.dis.sexual

    def new_infections(self):
        return self.dis.new_uids

    def hiv_deaths(self):
        return self.dis.dead_uids

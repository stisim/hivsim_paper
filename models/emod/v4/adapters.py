"""
EMOD′ components on HIVsim's slots (docs/swap_design.md, section 5, steps 6 and 7): STIsim's demography (`ss.Pregnancy`,
`ss.Deaths` and the 1985 age structure, from HIVsim Malawi's data) and, for EmodHIV alone, its network and risk
(`sti.StructuredSexual`).

- `EmodPeople` (D bridge, named `emoddemog` so EMOD′ modules find it where they find `EmodDemography`): the people
  fields EMOD′ modules read, made from STIsim's demography. `people.node`: drawn at the start from EMOD's node shares
  (its InitialPopulation by node), and a newborn's is its mother's. `people.emod_age`: EMOD's age in days after the
  step's ageing, `(age + dt)*365` (Starsim ages people at the end of the step), 0 in the step of birth. `born` and
  `mothers`: the step's live births and their mothers, from the pregnancy's deliveries (EmodT's transmission at birth
  and EmodS's traditional circumcision of newborns read them). `twelve_weeks`: women reaching 12 weeks of gestation this step.
  With `risk_net`, it also reads EMOD's R from HIVsim's (step 6): `people.risk` HIGH for current FSW and clients, LOW
  for `risk_group` 0 and MEDIUM otherwise, each step; `people.sti` drawn once at the network's debut (on day 1 for those
  past it), with EMOD's probabilities by that Risk.
- `EmodTOnSti` (step 6): EmodT reading `StructuredSexual`'s edges (`EmodHIVOnSti()`: EmodHIV with it). STIsim's `acts` are already whole acts per step
  (drawn once per partnership), taken as they are; `condoms` is the chance an act has a condom, as EMOD′'s; types are
  mapped stable → MARITAL, casual → INFORMAL, one-time → TRANSITORY, sex work → COMMERCIAL (only the infection log
  reads them).
- `EmodHostOnSti`: EmodHost (the condensed cascade's host) on STIsim's demography: pregnancy from `ss.Pregnancy`, and
  debut from the network (StructuredSexual's, with `EmodPeople`'s debuts, if EMOD's RN isn't there).
- `EmodNetworkAt` and `EmodRiskAt` (step 7): EmodNetwork and EmodRisk starting in a population that has no
  sexual history. At its first step the network draws debut ages, then EmodRisk gives those already past debut the
  sex work and STI flag they would have had (`EmodRiskAt.start_history()`), then the network runs a burn-in as a
  warm-up: 5 years of its own steps (end, form, match, acts) with time, ages and the rest of the sim frozen, so the
  queue-entry rates are set from the starting population and frozen before the hybrid's first step, as EMOD's are
  after its burn-in, except that the commercial rates are set from the Risk this history gives each person at the end of
  EMOD's burn-in (1975.5): with one age bin, they depend only on the available clients per FSW, which were still rising
  then (sex work began with 1961's debuts), and FSW are the limiting side, so rates from 1985's clients per FSW gave
  1.25× EMOD′'s commercial relationships per FSW (analysis 12, addendum). The warm-up's relationships carry on into the run. EMOD's own burn-in length (15 years) is too
  long with ages frozen: long relationships pile up in the frozen age groups and the rates set from that population
  stay wrong after it (analysis 12: relationships by type, sex and age within 8% of EMOD′'s at 5 years, 17% at 15).
  The warm-up's steps all fall in the sim's first step, so each draws the next calls of the network's distributions.

`make_sim(pid, seed, hiv=True, network='sti'|'emod')` builds the hybrids; see `models/emod/v4/README.md`.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss
import stisim as sti
from stisim.data import loaders as stidata

import inputs
from hiv import EmodHIV, EmodT
from network import EmodNetwork, TYPES
from risk import EmodRisk, LOW, MEDIUM, HIGH
from cascade_host import EmodHost
from common.crn import uniforms, warmup_draws

REPO = Path(__file__).resolve().parents[3]
DATADIR = REPO / 'models' / 'hivsim' / 'malawi' / 'data'
TYPE_MAP = np.array([2, 1, 0, 3]) # STIsim's stable, casual, onetime, sw → EMOD's MARITAL, INFORMAL, TRANSITORY, COMMERCIAL


def sti_demography(n_agents, start=1985, location='malawi', datafolder=DATADIR):
    """ STIsim's demography for a location, as `sti.Sim(demographics=location, datafolder=...)` builds it, as modules
    (so other demographic modules can follow them): returns `demographics`, `people` and `total_pop` for the sim """
    columns = dict(year='Time', age='AgeStart', value='Value')
    preg = ss.Pregnancy(fertility_rate=stidata.get_rates(location, 'asfr', datafolder), rate_per=1000, columns=columns)
    deaths = ss.Deaths(death_rate=stidata.get_rates(location, 'death', datafolder), rate_per=1, columns=dict(year='Time', sex='Sex', age='AgeStart', value='Value'))
    age = stidata.get_age_distribution(location, year=start, datafolder=datafolder)
    total_pop = int(age.value.sum())
    age['value'] /= age.value.sum()
    return dict(demographics=[preg, deaths], people=ss.People(n_agents, age_data=age), total_pop=total_pop)


class EmodPeople(ss.Demographics):
    """
    EMOD′'s people fields on STIsim's demography (see the module docstring); after the pregnancy and deaths modules

    Args:
        inp (objdict): EMOD's inputs, from `inputs.load()` (node shares, STI probabilities)
        preg (str): the name of the pregnancy module
        risk_net (str): the name of a `StructuredSexual` network to read EMOD's Risk and STI flag from (None if `EmodRisk` sets them)
        warm (str): the name of an `EmodNetworkAt` to warm up in the first step
    """
    def __init__(self, inp, preg='pregnancy', risk_net=None, warm=None, name='emoddemog', **kwargs):
        super().__init__(name=name, **kwargs)
        self.inp, self.pregname, self.risk_net, self.warm = inp, preg, risk_net, warm
        self.define_states(ss.BoolArr('sti_drawn', default=False))
        self.born = self.mothers = self.twelve_weeks = self.new_debuts = ss.uids()
        self.node_dist = ss.choice(3, p=inp.init_pop/inp.init_pop.sum()) # EMOD's node shares (its InitialPopulation by node); by slot (common.crn)
        self.node_dist.hash_dtype = np.float64
        self.u_sti = uniforms()
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.node = sim.people.add_state(ss.IntArr('node', default=0))
        self.emod_age = sim.people.add_state(ss.FloatArr('emod_age', default=0.0))
        if self.risk_net:
            self.risk = sim.people.add_state(ss.IntArr('risk', default=-1))
            self.sti = sim.people.add_state(ss.BoolArr('sti', default=False))
        self.dt_years = float(self.t.dt_year)
        return

    def init_post(self):
        super().init_post()
        uids = self.sim.people.auids
        self.node[uids] = self.node_dist.rvs(uids)
        return

    def step(self):
        ppl, preg = self.sim.people, self.sim.demographics[self.pregname]
        uids = ppl.auids
        age = ppl.age.raw[uids]
        born = uids[(age == 0) & (ppl.parent.raw[uids] >= 0)]
        moms = ss.uids(ppl.parent.raw[born])
        new = preg.ti_delivered.raw[moms] == self.ti # Born in this step's deliveries
        self.born, self.mothers = born[new], moms[new]
        self.node[self.born] = self.node.raw[self.mothers]
        self.emod_age[uids] = np.where(age == 0, 0, (age + self.dt_years)*365)
        p = preg.P.uids
        weeks = (self.ti - preg.ti_P.raw[p])*self.dt_years*52.18 # Since conception, at the end of the step
        self.twelve_weeks = p[(weeks >= 12) & (weeks - self.dt_years*52.18 < 12)]
        if self.risk_net:
            self.read_risk(uids)
        if self.warm is not None and self.ti == 0:
            self.sim.networks[self.warm].warm_up()
        return

    def read_risk(self, uids):
        read_risk(self, uids)
        return


def read_risk(mod, uids):
    """ EMOD's Risk and STI flag from StructuredSexual's risk group and sex work (for `EmodPeople` or `EmodRiskOnSti`) """
    net = mod.sim.networks[mod.risk_net]
    sw = net.fsw.raw[uids] | net.client.raw[uids]
    mod.risk[uids] = np.where(sw, HIGH, np.where(net.risk_group.raw[uids] == 0, LOW, MEDIUM))
    new = uids[~mod.sti_drawn.raw[uids] & (mod.sim.people.age.raw[uids] >= net.debut.raw[uids])]
    mod.new_debuts = new if mod.ti else ss.uids() # Those past debut at the start aren't debuting (as EmodRiskAt's start history)
    mod.sti_drawn[new] = True
    mod.sti[new[mod.u_sti.rvs(new) < mod.inp.campaign.p_sti[mod.risk.raw[new]]]] = True
    return


class EmodRiskOnSti(ss.Demographics):
    """ EMOD's Risk and STI flag read from `StructuredSexual` (as `EmodPeople(risk_net=)`), on EMOD′'s own demography,
    which has the other people fields; after it in the demographics (analysis 38) """
    def __init__(self, inp, risk_net='structuredsexual', name='emodriskonsti', **kwargs):
        super().__init__(name=name, **kwargs)
        self.inp, self.risk_net = inp, risk_net
        self.define_states(ss.BoolArr('sti_drawn', default=False))
        self.new_debuts = ss.uids()
        self.u_sti = uniforms()
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.risk = sim.people.add_state(ss.IntArr('risk', default=-1))
        self.sti = sim.people.add_state(ss.BoolArr('sti', default=False))
        return

    def step(self):
        read_risk(self, self.sim.people.auids)
        return


class EmodTOnSti(EmodT):
    """ EmodT on `StructuredSexual` (see the module docstring) """
    def __init__(self, inp, net='structuredsexual', **kwargs):
        super().__init__(inp, net=net, **kwargs)
        return

    def contacts(self):
        e = self.sim.networks[self.netname].edges
        if not len(e.p1):
            return None
        return sc.objdict(p1=e.p1, p2=e.p2, acts=np.asarray(e.acts).astype(int), condoms=e.condoms, type=TYPE_MAP[np.asarray(e.edge_type).astype(int)])


def EmodHIVOnSti(inp, net='structuredsexual', **kwargs):
    """ EmodHIV's modules on `StructuredSexual`, with EmodTOnSti """
    return EmodHIV(inp, net=net, T=EmodTOnSti, **kwargs)


class EmodHostOnSti(EmodHost):
    """ EmodHost (the condensed cascade's host on EmodH) on STIsim's demography with `EmodPeople`, or on StructuredSexual:
    pregnancy from `ss.Pregnancy` (or EMOD′'s demography's, without it); debut from EmodNetworkAt's, or else
    StructuredSexual's (with debuts from `EmodPeople`, or on EMOD′'s demography `EmodRiskOnSti`) """
    def __init__(self, sim):
        super().__init__(sim)
        self.preg = sim.demographics.get('pregnancy')
        self.emodnet = 'emodnet' in sim.networks
        self.net = sim.networks['emodnet' if self.emodnet else 'structuredsexual']
        return

    def pregnant(self, uids):
        return self.preg.P.raw[uids] if self.preg is not None else super().pregnant(uids)

    def post_debut(self, uids):
        age = self.ppl.emod_age.raw[uids]/365 if self.emodnet else self.ppl.age.raw[uids] # As each network reads debut
        return age >= self.net.debut.raw[uids]

    def debuts(self):
        if self.emodnet:
            return super().debuts()
        d = self.sim.demographics
        return d.emoddemog.new_debuts if hasattr(d.emoddemog, 'new_debuts') else d.emodriskonsti.new_debuts


class EmodRiskAt(EmodRisk):
    """ EmodRisk starting in a population that has no history: see `start_history()` """
    def __init__(self, inp, **kwargs):
        super().__init__(inp, **kwargs)
        self.h_sti, self.h_ever, self.h_uptake, self.h_dropout = (uniforms() for _ in range(4)) # The start history's draws, by slot
        return

    def start_history(self, then=None):
        """ For those past debut at the start (as the network has drawn it): the STI flag (EMOD's day 1), and the sex
        work of those whose debut was in or after the year the campaign's listeners start, as if from their debut.
        With `then` (a year), also returns their uids and the Risk this history gives them in that year """
        ppl, sw, net = self.sim.people, self.inp.sexwork, self.sim.networks[self.netname]
        year = self.t.now('year')
        au = ppl.auids
        since = ppl.emod_age.raw[au]/365 - net.debut.raw[au]
        past = au[since >= 0]
        since = since[since >= 0]
        self.debuted[past] = True
        self.sti[past[self.h_sti.rvs(past) < self.inp.campaign.p_sti[self.risk.raw[past]]]] = True
        debut_year = year - since
        female = ppl.female.raw[past]
        p = sw.p_ever[self.node.raw[past], female.astype(int)]
        ever = (debut_year >= sw.start_year) & (self.h_ever.rvs(past) < p)
        u, f, dy = past[ever], female[ever], debut_year[ever]
        uptake = dy + self.h_uptake.rvs(u)*sw.delay_max[f.astype(int)]/365
        x = self.h_dropout.rvs(u) # One draw each: a woman's Weibull time or a man's uniform one
        days = np.where(f, sw.dropout[1]['Lambda']*(-np.log(x))**(1/sw.dropout[1]['Kappa']),
                        sw.dropout[0]['Min'] + x*(sw.dropout[0]['Max'] - sw.dropout[0]['Min']))
        dropout = uptake + days/365
        if then is not None:
            risk_then = self.risk.raw[past].copy()
            risk_then[np.flatnonzero(ever)[(uptake <= then) & (dropout > then)]] = HIGH
            risk_then[np.flatnonzero(ever)[dropout <= then]] = MEDIUM
        later, now, done = uptake > year, (uptake <= year) & (dropout > year), dropout <= year
        self.t_uptake[u[later]] = uptake[later]
        self.risk[u[now]] = HIGH
        self.t_dropout[u[now]] = dropout[now]
        self.risk[u[done]] = MEDIUM
        if then is not None:
            return past, risk_then
        return


class EmodNetworkAt(EmodNetwork):
    """
    EmodNetwork starting in a population with no relationships: its burn-in as a warm-up before the first step (see
    the module docstring)

    Args:
        risk (str): the name of the `EmodRiskAt` module that gives the starting population its sex work
        warmup (float): days of warm-up (default 5 years; EMOD's own burn-in is `inp.burnin`)
        burnin_risk (bool): set the commercial rates from the sex work the starting population had at the end of EMOD's
            burn-in (`inp.start` + `inp.burnin`), as EMOD's come from it; else from the sex work at the start, as the other types
    """
    def __init__(self, inp, risk='emodrisk', warmup=5*365, burnin_risk=True, **kwargs):
        super().__init__(inp, **kwargs)
        self.riskname, self.warmup, self.burnin_risk = risk, warmup, burnin_risk
        self.warmed = False
        return

    def warm_up(self):
        """ The starting population's history and the warm-up; `EmodPeople` calls it in the first step, before the diseases' step (EmodS seeds by Risk then) """
        if self.warmed:
            return
        self.warmed = True
        self.set_people() # Debut ages, so the risk module can give the starting population its history
        hist = self.sim.interventions[self.riskname].start_history(then=self.inp.start + self.inp.burnin/365)
        n = int(np.ceil((self.inp.burnin if self.warmup is None else self.warmup)/self.dt_days))
        record, self.record = self.record, False
        with warmup_draws(self): # The warm-up's many steps draw outside the run's numbers
            for _ in range(n):
                super().step()
        self.record = record
        if self.burnin_risk: # Commercial rates from the sex work at the end of EMOD's burn-in (flags and maxima drawn for it, then redrawn for the start's)
            past, risk_then = hist
            risk_now = self.risk.raw[past].copy()
            self.risk[past] = risk_then
            self.set_people()
            self.set_rates(self.eligible(), types=[TYPES.index('COMMERCIAL')])
            self.risk[past] = risk_now
            self.set_people()
        self.burnin_left = 0 # Rates frozen from here, as after EMOD's burn-in
        for k in self.results.keys(): # The warm-up's counts aren't the first step's
            if k.startswith('new_'):
                self.results[k][self.ti] = 0
        return

def seed_per_capita(rate):
    """ A seeding rule for EmodS (its `seeding`): `rate` expected seeds per person alive, drawn among Risk HIGH, each
    with probability rate × alive/HIGH (at most 1). From the same draws as EMOD's rule (EmodS's `u_seed`, a uniform per
    HIGH agent), so its seeds are a subset or superset of EMOD's in the same run """
    def seeding(s):
        ppl = s.sim.people
        high = ppl.auids[ppl.risk.raw[ppl.auids] == HIGH]
        p = min(1.0, rate*len(ppl.auids)/max(len(high), 1))
        return high[s.u_seed.rvs(high) < p]
    return seeding


def make_sim(pid=0, seed=1, n_agents=10_000, start=1985, stop=2025, hiv=True, network='sti', record=True, condoms=True, **kwargs):
    """
    A hybrid of EMOD′ components on HIVsim's demography (STIsim's, with HIVsim Malawi's data), monthly from `start`

    Args:
        pid (int): EMOD′ parameter set
        network (str): 'sti' for HIVsim's network and risk (`StructuredSexual`, with Malawi's condom data if `condoms`; step 6), 'emod' for EMOD′'s (step 7)
        hiv (bool): with EmodHIV (no care cascade)
    """
    inp = inputs.load(pid)
    dem = sti_demography(n_agents, start=start)
    mods = {}
    if network == 'sti':
        cd = pd.read_csv(DATADIR/'condom_use.csv') if condoms else None
        mods['networks'] = [sti.StructuredSexual(condom_data=cd)]
        people = EmodPeople(inp, risk_net='structuredsexual')
        if hiv:
            mods['diseases'] = EmodHIVOnSti(inp, record=record)
    elif network == 'emod':
        mods['networks'] = [EmodNetworkAt(inp, record=record)]
        mods['interventions'] = [EmodRiskAt(inp)]
        people = EmodPeople(inp, warm='emodnet')
        if hiv:
            mods['diseases'] = EmodHIV(inp, record=record)
    else:
        raise ValueError(f'network must be "sti" or "emod", not {network!r}')
    return sti.Sim(n_agents=n_agents, start=start, stop=stop, dt=1/12, rand_seed=seed, verbose=0,
                   demographics=dem['demographics'] + [people], people=dem['people'], total_pop=dem['total_pop'], **mods, **kwargs)

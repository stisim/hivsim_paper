"""
Optima′ with a network of one-off contacts (docs/components.md, level 2): Optima's mixing as a network part, and
transmission over it, in place of `modules.OptimaT`'s average force of infection.

- `OptimaActs` (network): each person's own acts in the step. For each of its population's partnership rows (Optima's
  regular, casual and commercial acts per year with a partner population), a person present at the step's start has
  Binomial(whole, dt/0.2) + Bernoulli(frac·dt/0.2) acts, where whole and frac are the whole and fractional parts of
  Optima's acts in its 0.2-year step (as Optima counts them). Each act is an edge to a partner drawn uniformly from the
  partner population at the step's start, with its type (`kind`: 0 regular, 1 casual, 2 commercial) and Optima's
  condom use for the row (`condoms`, the share of acts with a condom; the condoms' efficacy is the disease's, as in
  EMOD′ and STIsim). Edges are one way, from the partner (p1) to the person
  whose act it is (p2), and last one step: Optima's acts by population pair don't balance between the two
  populations, so each side's acts are its own, not a partnership shared by both.
- `OptimaNetT` (transmission): over the network's edges, each act's hazard is −log(1 − q), q = Optima's per-act
  probability for the sexes of the pair × (1 − the edge's condom use × Optima's condom efficacy) × the partner's infectiousness at the step's
  start (as `OptimaT.sources()`: H's, over Optima's base, × effdx); times, for the person exposed, Optima's
  susceptibility (alleff), `force`, the heterogeneity factor (inhomo, from the population's prevalence at the step's
  start) and the chance of surviving background death in the step, as in `OptimaT`. A person is infected with
  probability 1 − exp(−Σ hazards of their acts), from the act drawn in proportion to its hazard.

To first order in the per-act probability this is `OptimaT`'s force of infection: Optima's acts with a population
have a fresh partner each, infected with the population's infectiousness-weighted prevalence.

The network swap's middle step (docs/components.md): `OptimaActs(mixing=table)` takes another model's measured mixing
(measured_mixing.py: acts per person-year of each population with each partner population, by type, and condom use, by year)
in place of Optima's acts and condom use. Everything else is as above: each act is drawn with Optima's whole and
fractional acts per 0.2-year step from the table's rate, to a partner drawn from the partner population; T is Optima's.

Draws are each person's (common/crn.py): a person's acts for each of their rows come from their own stream for the
step (two uniforms per row, whether or not the row has partners), and each act's partner from the acting person's
stream, as a position in the partner population (so partners still shift when that population changes).
"""
import numpy as np
import starsim as ss
import optima_prime as opp
from modules import OptimaT, ref, at, leaving, pop_of, NP
from common.crn import AgentDraws

KINDS = ('reg', 'cas', 'com')


def rows(sp):
    """ Optima's partnership rows, in optima_prime.Transmission's order: each row's kind (index into KINDS) """
    return np.concatenate([np.full(len(sp[f'acts{k}']), i) for i, k in enumerate(KINDS)])


class OptimaActs(ss.Network):
    """ Optima's acts as one-off contacts, each person's own: see the module docstring """
    one_way = True
    one_step = True

    def __init__(self, name='optima_acts', mixing=None, **kwargs):
        super().__init__(name=name, **kwargs)
        self.table = mixing # A measured mixing table (measured_mixing.load()), in place of Optima's acts and condom use; None, Optima's
        self.meta.kind = np.int8
        self.meta.condoms = ss.dtypes.float
        self.u_acts, self.u_partner = AgentDraws(), AgentDraws()
        self.binom = ss.binom(n=1, p=0.5) # Its inverse CDF only
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        r = ref()
        f = opp.Transmission(r)
        assert not r.simpars['actsinj'], 'Injecting (actsinj) is not handled'
        self.tvec, self.own, self.other, self.acts = f.tvec, f.p1, f.p2, f.acts # Each row: the population whose acts they are, the partner population, acts per year
        eff = r.simpars['effcondom']
        self.condoms = (1 - f.cond)/eff if eff else np.zeros_like(f.cond) # Condom use by row (Optima's factor is 1 − use × efficacy)
        self.kind = rows(r.simpars)
        assert len(self.kind) == len(self.own)
        if self.table is not None:
            import measured_mixing
            self.own, self.other, self.kind, self.tvec, self.acts, self.condoms = measured_mixing.rows(self.table)
        self.by_pop = [np.flatnonzero(self.own == a) for a in range(NP)]
        self.n_start = 0
        return

    def start_step(self):
        """ The partner pools: the people of each population at the step's start """
        super().start_step()
        ppl = self.sim.people
        self.n_start = ppl.uid.len_used
        au = ppl.auids
        pop = pop_of(self.sim, au)
        order = np.argsort(pop, kind='stable')
        self.pool = au[order]
        self.pool_start = np.searchsorted(pop[order], np.arange(NP + 1))
        return

    def acts_now(self):
        """ Optima's acts per person in its 0.2-year step, and condom use, by row, now """
        year = self.t.now('year')
        if self.table is not None: # A measured mixing: the calendar year's (as measured), held at the first and last years beyond them
            i = int(np.clip(np.floor(year + 1e-9) - self.tvec[0], 0, len(self.tvec) - 1))
            return self.acts[:, i]*opp.REF_DT, self.condoms[:, i]
        return at(self.acts, year, self.tvec)*opp.REF_DT, at(self.condoms, year, self.tvec)

    def step(self):
        """ This step's acts, of those present at its start and not dying or leaving """
        ppl = self.sim.people
        au = ppl.auids
        au = au[(au < self.n_start) & ~leaving(ppl, au, self.ti)]
        pop = pop_of(self.sim, au)
        order = np.argsort(pop, kind='stable')
        au, edges = au[order], np.searchsorted(pop[order], np.arange(NP + 1))
        acts, cond = self.acts_now()
        whole, frac = np.floor(acts), acts - np.floor(acts)
        k = self.t.dt_year/opp.REF_DT
        p1, p2, kind, cnd = [], [], [], []
        for a in range(NP):
            actors = au[edges[a]:edges[a+1]]
            if not len(actors):
                continue
            for r in self.by_pop[a]:
                b = self.other[r]
                lo, hi = self.pool_start[b], self.pool_start[b+1]
                u1, u2 = self.u_acts.draw(actors), self.u_acts.draw(actors) # Every row draws, so a person's later rows don't depend on others
                if hi == lo or acts[r] <= 0:
                    continue
                self.binom.set(n=int(whole[r]), p=k)
                n = self.binom.ppf(u1).astype(int) + (u2 < frac[r]*k)
                m = int(n.sum())
                if not m:
                    continue
                who = np.repeat(actors, n)
                p2.append(who)
                p1.append(self.pool[lo + np.minimum((self.u_partner.draw(who)*(hi - lo)).astype(int), hi - lo - 1)])
                kind.append(np.full(m, self.kind[r], np.int8))
                cnd.append(np.full(m, cond[r]))
        cat = lambda x, dtype: np.concatenate(x).astype(dtype) if x else np.zeros(0, dtype)
        e = self.edges
        e.p1, e.p2 = ss.uids(cat(p1, int)), ss.uids(cat(p2, int))
        e.kind, e.condoms = cat(kind, np.int8), cat(cnd, ss.dtypes.float)
        e.weight = np.ones(len(e.p1), ss.dtypes.float)
        return


class OptimaNetT(OptimaT):
    """
    Transmission over `OptimaActs` (see the module docstring), with `OptimaT`'s arguments, its sources (place × CD4
    band through the host) and its circumcision state

    Over another model's network (the network swap's step 3), each edge is a partnership in the step: if the network
    isn't one way, both partners are exposed to each other; if its edges have `acts` (whole acts in the step), the
    edge's hazard is acts × the per-act hazard, i.e. 1 − (1 − q)^acts for the partnership-step; its `condoms` is the
    share of its acts with a condom, as on Optima's acts.

    Args:
        network (str): the name of the network (None: the sim's one network)
    """
    def __init__(self, network='optima_acts', **kwargs):
        super().__init__(**kwargs)
        self.netname = network
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        sp = ref().simpars
        t = np.full((2, 2), np.nan) # Per-act probability by (exposed is male, partner is male), as optima_prime.Transmission by the sexes of the populations
        t[1, 1] = (sp['transmmi'] + sp['transmmr'])/2 # Insertive and receptive acts half each
        t[1, 0] = sp['transmfi']
        t[0, 1] = sp['transmfr']
        self.pertrans = t*self.beta
        self.effcondom = sp['effcondom']
        if self.netname is None:
            assert len(sim.networks) == 1, f'OptimaNetT without a network name needs one network, not {len(sim.networks)}'
            self.netname = sim.networks[0].name
        return

    def start_step(self):
        """ Each infected agent's infectiousness, and each population's multiplier on the hazard, from the step's start """
        super(OptimaT, self).start_step()
        sim, f = self.sim, self.foi
        ppl = sim.people
        self.n_start = ppl.uid.len_used
        year = self.t.now('year')
        au = ppl.auids
        pop = pop_of(sim, au)
        allpeople = np.maximum(np.bincount(pop, minlength=NP), 1e-300)
        inf = au[self.hiv.infected.raw[au]]
        _, rel = self.sources(inf)
        self.rel = np.zeros(self.n_start)
        self.rel[inf] = rel
        prev = np.bincount(pop_of(sim, inf), minlength=NP)/allpeople
        h = f.inhomopar
        inhomo = (h + f.eps)/(np.exp(h + f.eps) - 1)*np.exp(h*(1 - prev))
        bg = 1 - self.survival_by_pop()
        self.mult = f.at(f.alleff, year)*(f.force*inhomo*(1 - bg))[:, None] # Population × circumcision
        return

    def hazards(self):
        """ Each act's hazard, for acts from an infectious partner to someone susceptible (present at the step's start, not dying or leaving): (exposed, partners, hazards) """
        sim, ppl = self.sim, self.sim.people
        net = sim.networks[self.netname]
        e = net.edges
        src, dst, cond = np.asarray(e.p1), np.asarray(e.p2), np.asarray(e.condoms)
        acts = np.asarray(e.acts, float) if 'acts' in net.meta else None # Whole acts per edge in the step (another model's partnerships); None, one act per edge
        if not getattr(net, 'one_way', False): # Partnerships: both ways
            src, dst, cond = np.concatenate([src, dst]), np.concatenate([dst, src]), np.concatenate([cond, cond])
            acts = None if acts is None else np.concatenate([acts, acts])
        n = self.n_start
        ok = (src < n) & (dst < n)
        if acts is not None:
            ok &= acts > 0
        src, dst, cond = src[ok], dst[ok], cond[ok]
        acts = None if acts is None else acts[ok]
        ok = (self.rel[src] > 0) & ~self.hiv.infected.raw[dst] & ~leaving(ppl, dst, self.ti)
        src, dst, cond = src[ok], dst[ok], cond[ok]
        male = ~ppl.female.raw
        q = self.pertrans[male[dst].astype(int), male[src].astype(int)]*(1 - cond*self.effcondom)*self.rel[src]
        c = (self.circumcised.raw[dst] & male[dst]).astype(int)
        hz = -np.log1p(-np.minimum(q, 1))*self.mult[pop_of(sim, dst), c]
        if acts is not None:
            hz = hz*acts[ok]
        return dst, src, hz

    def step(self):
        """ Exposure over this step's acts, after the cascade (as OptimaT's): see the module docstring """
        ss.Disease.step(self)
        dst, src, hz = self.hazards()
        if not len(dst):
            return
        order = np.argsort(dst, kind='stable')
        dst, src, hz = dst[order], src[order], hz[order]
        who, first = np.unique(dst, return_index=True)
        tot = np.add.reduceat(hz, first)
        hit = self.u_hit.rvs(who) < -np.expm1(-tot)
        if not hit.any():
            return
        cum = np.cumsum(hz)
        before = cum[first] - hz[first]
        last = np.append(first[1:], len(hz)) - 1
        pick = np.searchsorted(cum, before[hit] + self.u_cell.rvs(who[hit])*tot[hit], side='right') # The act, by the recipient's own uniform
        pick = np.clip(pick, first[hit], last[hit])
        new = ss.uids(who[hit])
        self.hiv.infect(new, source=src[pick], route=np.full(len(new), self.ROUTE))
        return

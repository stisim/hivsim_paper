"""
Synthesis′ transmission (docs/synthesis/core_interfaces.md): HIV Synthesis's infection of people aged 15–64 by new
partners and by the long-term partner, per partner per quarter, after `hiv_synthesis_MLW21Jan25.sas` (6110–6640;
attribution 7755–8100), over `network.SynthPartners`.

- **Per-partner probability** by the partner's VL band (1: <2.7 log, 2: 2.7–3.7, 3: 3.7–4.7, 4: 4.7–5.7, 5: ≥5.7,
  6: primary): `tr_rate_undetec_vl`, then 0.01, 0.03, 0.06, 0.10 × `fold_tr`, and `tr_rate_primary` for primary; for
  a new partner each mean × `fold_tr_newp`, then a Normal jitter (SD 0.000025, 0.0025, 0.0075, 0.015, 0.025, 0.075),
  floored at 0 (6196–6203). The jitter is added after `fold_tr_newp`, as there, which matters when it is small. If
  the disease offers `band_rate(bands, factor)` it is used instead of this table (so that its own scale is the
  disease's); the person's own infectiousness toward their long-term partner is the disease's `infectiousness()`.
- **Acquisition**, × `fold_change_w` (women 20+), `fold_change_yw` (women under 20), `fold_change_sti` (with an STI,
  the network's), × 0.4 if circumcised (a `circumcised` state on any module), × a module's `prep_factor(uids)` if any
  (6674–6710).
- **New partners first**: the number of infected new partners, min(Poisson(newp × partner prevalence), newp), each
  with a VL band, tried in turn; the first that infects is the source (6116–6380). Then, if not infected, the long-term
  partner: suppressed → the undetectable rate; infected this step → primary; otherwise a fixed 0.05 × `fold_tr`, not
  the partner's VL (6407–6420). Superinfection is not modelled here.
- **Two modes**, the network's:
  - `proportional` (Synthesis): partner prevalence is the newp-weighted prevalence of the opposite sex in the person's
    chosen band last step; each infected partner's VL band is drawn from that band's newp-weighted VL mix (the
    sex-wide one if the band has nobody with HIV; in 20% of runs, short-term migration lowers the suppressed share,
    6276–6290). The source's cascade status is drawn after the fact (7755–8100): diagnosed with the share diagnosed
    among people with HIV in that VL band, weighted by all their partners (np = ep + newp, both sexes and all ages
    together); then never treated with the share never treated among those diagnosed; then on ART with the share on
    ART among those who started. (Synthesis splits these cells by resistance too; they are pooled here, which is the
    same in distribution when the person's transmitted resistance follows the cell's share.)
  - `traced`: the infected partners are the network's edges from agents with HIV; the source is that agent, its VL
    band and cascade status those at the step's start.
  - The long-term partner is virtual in both: its status is the network's `epdiag`/`epart` of last step, and, when
    diagnosed and not on ART, never treated with the VL band's share; started ART → on ART with the band's share,
    including when it is known to be on ART (8023–8090, followed as read; to clarify with UCL).
- **Seeding** (7175–7180): in the step at `startyr` (1989.25, also for Malawi), after transmission, people 15–64 with
  `newp` ≥ `newp_seed` (7) not yet infected are infected with probability 0.8, in primary infection, with no
  transmitted resistance; recorded with route 2 and category −1 (no source). (MSM seeding is off, as MSM are.)
- **Records** (`self.log()`): each infection's step, person, route (0 new partner, 1 long-term partner), source VL band
  (1–6), cascade status (0 undiagnosed, 1 diagnosed never treated, 2 on ART, 3 off ART: Synthesis's I_undiag,
  I_diag_naive, I_onart, I_offart) and source uid (−1 if virtual).
"""
import numpy as np
import pandas as pd
import scipy.stats as st
import starsim as ss
from synth_network import DEFAULTS as NET_DEFAULTS, band5

DEFAULTS = dict(
    tr_rate_primary=0.16, tr_rate_undetec_vl=0.0, fold_tr=1.0, fold_tr_newp=0.7,
    fold_change_w=NET_DEFAULTS['fold_change_w'], fold_change_yw=NET_DEFAULTS['fold_change_yw'], fold_change_sti=NET_DEFAULTS['fold_change_sti'],
    exp_setting_lower_p_vl1000=0, external_exp_factor=1.0, rate_exp_set_lower_p_vl1000=0.0,
    startyr=1989.25, newp_seed=7, # Seeding (151-160, 7175-7180): not overridden for Malawi, which starts in 1984
    # A sensitivity, not a reading: False treats a long-term partner infected this quarter like any other unsuppressed
    # one (0.05 × fold_tr, band 4) instead of primary (SAS 6416, followed by default)
    ep_primary=True,
)
TR_SD = np.array([0.000025, 0.0025, 0.0075, 0.015, 0.025, 0.075]) # Jitter by VL band 1–6
EP_SD = 0.0125 # The long-term partner's fixed rate's jitter
CATEGORIES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'off_art']
ROUTES = ['new_partner', 'long_term_partner', 'seed']


def tr_means(sp):
    """ Mean per-partner-per-quarter probability by VL band 1–6 """
    f = sp['fold_tr']
    return np.array([sp['tr_rate_undetec_vl'], 0.01*f, 0.03*f, 0.06*f, 0.10*f, sp['tr_rate_primary']])


def truncated_mean(m, s):
    """ E[max(0, m + sZ)] """
    m, s = np.asarray(m, float), np.asarray(s, float)
    z = np.where(s > 0, m/np.where(s > 0, s, 1), np.inf)
    return np.where(s > 0, m*st.norm.cdf(z) + s*st.norm.pdf(z), np.maximum(m, 0))


def capped_mean(m, s, a):
    """ E[min(1, a·max(0, m + sZ))], a > 0 """
    c = 1/np.asarray(a, float)
    return a*(truncated_mean(m, s) - truncated_mean(np.asarray(m) - c, s))


class SynthT(ss.Disease):
    """
    HIV Synthesis's transmission over `SynthPartners`: see the module docstring

    Args:
        pars (dict): one run's parameters by their SAS names (pars.sample()'s draw); missing ones from DEFAULTS
        network (str): the network's name
        expected (bool): also compute each step's expected numbers of infections by new and by long-term partners, by
            Synthesis's formula (`self.expected`, a list of pairs)
    """
    def __init__(self, pars=None, network='synth_partners', expected=False, name='synth_t', seed_offset=3201, **kwargs):
        super().__init__(name=name, **kwargs)
        self.sp = {**DEFAULTS, **{k: v for k, v in (pars or {}).items() if k in DEFAULTS}}
        self.netname, self.track_expected, self.seed_offset = network, expected, seed_offset
        self.records, self.expected = [], []
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng(sim.pars.rand_seed + self.seed_offset)
        self.mu = tr_means(self.sp)
        return

    @property
    def net(self):
        return self.sim.networks[self.netname]

    @property
    def hiv(self):
        return self.sim.diseases.hiv

    def find_state(self, name, uids):
        """ A state of that name on any module (False if none) """
        for mod in self.sim.modules:
            if mod is not self and hasattr(mod, name) and isinstance(getattr(mod, name), ss.Arr):
                return np.asarray(getattr(mod, name).raw[uids], bool)
        return np.zeros(len(uids), bool)

    def band_rate(self, bands, factor=1.0):
        """ A per-partner-per-quarter probability for each VL band (1–6), with its jitter """
        if hasattr(self.hiv, 'band_rate'):
            return self.hiv.band_rate(bands, factor)
        b = np.asarray(bands, int) - 1
        return np.maximum(0, self.mu[b]*factor + TR_SD[b]*self.rng.standard_normal(len(b)))

    def acquisition(self, uids):
        """ The exposed person's multiplier (6674–6710) """
        sp, ppl = self.sp, self.sim.people
        f, age = ppl.female.raw[uids], ppl.age.raw[uids]
        m = np.where(f & (age >= 20), sp['fold_change_w'], np.where(f & (age < 20), sp['fold_change_yw'], 1.0))
        m = m*np.where(self.net.sti.raw[uids], sp['fold_change_sti'], 1.0)
        m = m*np.where(~f & self.find_state('circumcised', uids), 0.4, 1.0)
        for mod in self.sim.interventions():
            if hasattr(mod, 'prep_factor'):
                m = m*mod.prep_factor(uids)
        return m

    def start_step(self):
        """ The sources' cascade status at the step's start (traced mode; their VL band is read in step(), after the
        disease's step_state() has set last period's VL) """
        super().start_step()
        ppl, hiv = self.sim.people, self.hiv
        n = ppl.uid.len_used
        au = ppl.auids
        iu = au[np.asarray(hiv.infected.raw[au], bool)]
        self.cat0 = np.zeros(n, int)
        if len(iu):
            reg = self.net.registd(iu)
            naive = np.asarray(hiv.naive.raw[iu], bool)
            onart = np.asarray(hiv.onart.raw[iu], bool)
            self.cat0[iu] = np.select([~reg, naive, onart], [0, 1, 2], 3)
        return

    def partner_mix(self, male, band):
        """ Proportional mode: partner prevalence and VL-band mix (rows) of the opposite sex in each person's band """
        T = self.net.totals
        opp = 1 - male.astype(int)
        p = T['prop_newp_i'][opp, band - 1]
        u = T['vl_band'][opp, band - 1, :].copy()
        none = u.sum(1) == 0
        u[none] = T['vl_band_sex'][opp[none]]
        return p, u

    def lower_suppressed(self, uids, u):
        """ Short-term migration (6276–6290): in some runs, partners less often suppressed """
        sp = self.sp
        if sp['exp_setting_lower_p_vl1000'] != 1:
            return u
        ppl = self.sim.people
        age, f = ppl.age.raw[uids], ppl.female.raw[uids]
        r = self.rng.random(len(uids))
        hit = (age >= 20) & (age < 50) & (r < np.where(f, sp['rate_exp_set_lower_p_vl1000']/2, sp['rate_exp_set_lower_p_vl1000']))
        u = u.copy()
        u[hit, 0] /= sp['external_exp_factor']
        return u

    def step(self):
        """ This step's infections by new and long-term partners (see the module docstring) """
        super().step()
        sim, net, hiv, rng = self.sim, self.net, self.hiv, self.rng
        ppl = sim.people
        au = ppl.auids
        au = au[au < len(net.inf0)]
        age = ppl.age.raw[au]
        sus = au[(age >= 15) & (age < 65) & ~np.asarray(hiv.infected.raw[au], bool)]
        newp, band = net.newp.raw[sus], net.age_band_newp.raw[sus]
        male = ~ppl.female.raw[sus]
        acq = self.acquisition(sus)
        fn = self.sp['fold_tr_newp']
        if self.track_expected:
            self.expected.append(self.expected_infections(sus, newp, band, male, acq))

        # New partners: (person index into sus, VL band, source uid) for each infected partner, in the order tried
        if net.mode == 'proportional':
            ok = (newp > 0) & (band > 0)
            i = np.flatnonzero(ok)
            p, u = self.partner_mix(male[i], band[i])
            u = self.lower_suppressed(sus[i], u)
            k = newp[i].astype(int)
            nip = np.minimum(rng.poisson(p*k), k)
            who = np.repeat(i, nip)
            cu = np.cumsum(np.repeat(u, nip, axis=0), 1)
            vlb = 1 + np.minimum((rng.random(len(who))[:, None]*cu[:, -1:] >= cu).sum(1), 5)
            src = np.full(len(who), -1)
        else:
            e = net.edges
            s, d = np.asarray(e.p1, int), np.asarray(e.p2, int)
            pos = np.full(ppl.uid.len_used, -1)
            pos[sus] = np.arange(len(sus))
            keep = (s < len(net.inf0)) & net.inf0[np.minimum(s, len(net.inf0) - 1)] & (pos[d] >= 0)
            who, src = pos[d[keep]], s[keep]
            vlb = np.asarray(hiv.vl_band(ss.uids(src)), int) if len(src) else np.zeros(0, int)
        risk = self.band_rate(vlb, fn)*acq[who]
        hit = rng.random(len(who)) < risk
        first = np.full(len(sus), len(who)) # Each person's first infected partner that infects (the order tried)
        np.minimum.at(first, who[hit], np.flatnonzero(hit))
        by_newp = first < len(who)

        # The long-term partner (6402–6640), for those not infected by a new partner
        epi = net.epi.raw[sus] & net.ep.raw[sus] & ~by_newp
        j = np.flatnonzero(epi)
        vls, ep1 = net.epvls.raw[sus[j]], net.epi_tm1.raw[sus[j]]
        prim = ~ep1 & bool(self.sp['ep_primary'])
        epb = np.where(vls, 1, np.where(prim, 6, 4))
        mean = np.where(vls, self.mu[0], np.where(prim, self.mu[5], 0.05*self.sp['fold_tr']))
        sd = np.where(vls, TR_SD[0], np.where(prim, TR_SD[5], EP_SD))
        reip = np.maximum(0, mean + sd*rng.standard_normal(len(j)))*acq[j]
        by_ep = j[rng.random(len(j)) < reip]

        # Infect and attribute
        n1 = np.flatnonzero(by_newp)
        sel = first[n1]
        vl_n, src_n = vlb[sel], src[sel]
        if net.mode == 'proportional':
            cat_n = self.draw_status(vl_n, rng)
        else:
            cat_n = self.cat0[src_n]
        epb_hit = epb[np.searchsorted(j, by_ep)]
        cat_e = self.ep_status(sus[by_ep], epb_hit, rng)
        new = np.concatenate([sus[n1], sus[by_ep]])
        if len(new):
            route = np.concatenate([np.zeros(len(n1), int), np.ones(len(by_ep), int)])
            source = np.concatenate([src_n, np.full(len(by_ep), -1)])
            vl_all = np.concatenate([vl_n, epb_hit])
            rb = net.totals.get('res_band', {})
            if rb: # Transmitted resistance for sources drawn from totals or virtual (source -1): the source's VL band's shares
                hiv.infect(ss.uids(new), source=source, route=route, tdr={c: v[vl_all - 1] for c, v in rb.items()})
            else:
                hiv.infect(ss.uids(new), source=source, route=route)
            self.records.append(dict(ti=np.full(len(new), self.ti), year=np.full(len(new), self.t.now('year')), uid=new, route=route,
                                     vl_source=np.concatenate([vl_n, epb_hit]), category=np.concatenate([cat_n, cat_e]), source=source,
                                     female=ppl.female.raw[new], age=ppl.age.raw[new]))
        self.seed(sus)
        return

    def seed(self, sus):
        """ HIV's introduction at startyr (7175-7180), after this step's transmission """
        if abs(self.t.now('year') - self.sp['startyr']) > 1e-6:
            return
        ppl, hiv = self.sim.people, self.hiv
        sus = sus[~np.asarray(hiv.infected.raw[sus], bool)]
        new = sus[(self.net.newp.raw[sus] >= self.sp['newp_seed']) & (self.rng.random(len(sus)) < 0.8)]
        if len(new):
            hiv.infect(ss.uids(new))
            k = len(new)
            self.records.append(dict(ti=np.full(k, self.ti), year=np.full(k, self.t.now('year')), uid=new, route=np.full(k, 2),
                                     vl_source=np.full(k, 0), category=np.full(k, -1), source=np.full(k, -1),
                                     female=ppl.female.raw[new], age=ppl.age.raw[new]))
        return

    def draw_status(self, vlb, rng):
        """ Proportional mode: the source's cascade status drawn from last step's shares by VL band (7961–8020) """
        T, k = self.net.totals, vlb - 1
        diag = rng.random(len(k)) < T['prop_diag'][k]
        naive = rng.random(len(k)) < T['prop_naive'][k]
        onart = rng.random(len(k)) < T['p_onart'][k]
        return np.select([~diag, naive, onart], [0, 1, 2], 3)

    def ep_status(self, uids, vlb, rng):
        """ The virtual long-term partner's status (8023–8070): diagnosis and ART from last step, the rest drawn """
        T, k, net = self.net.totals, vlb - 1, self.net
        diag, art = net.epdiag_tm1.raw[uids], net.epart_tm1.raw[uids]
        naive = ~art & (rng.random(len(k)) < T['prop_naive'][k])
        onart = rng.random(len(k)) < T['p_onart'][k]
        return np.select([~diag, naive, onart], [0, 1, 2], 3)

    def expected_infections(self, sus, newp, band, male, acq):
        """ Synthesis's expected number of infections this step among `sus` (before drawing), proportional mode's
        arithmetic: per person 1 − E[(1 − r)^nip] for new partners, nip = min(Poisson(newp·p), newp) and r the mean
        per-partner probability over the band's VL mix, then the long-term partner's for those not infected (short-term
        migration is ignored) """
        net, fn = self.net, self.sp['fold_tr_newp']
        ok = (newp > 0) & (band > 0)
        pnew = np.zeros(len(sus))
        if ok.any():
            p, u = self.partner_mix(male[ok], band[ok])
            u = u/np.maximum(u.sum(1, keepdims=True), 1e-300)
            r = (u*capped_mean((self.mu*fn)[None, :], TR_SD[None, :], acq[ok][:, None])).sum(1)
            k = newp[ok].astype(int)
            lam = p*k
            q = 1 - np.minimum(r, 1)
            js = np.arange(k.max() + 1)
            pmf = st.poisson.pmf(js[None, :], lam[:, None])
            pmf = np.where(js[None, :] < k[:, None], pmf, 0.0)
            tail = 1 - pmf.sum(1)
            e = (pmf*q[:, None]**js[None, :]).sum(1) + tail*q**k
            pnew[ok] = 1 - e
        epi = net.epi.raw[sus] & net.ep.raw[sus]
        vls, ep1 = net.epvls.raw[sus], net.epi_tm1.raw[sus]
        prim = ~ep1 & bool(self.sp['ep_primary'])
        mean = np.where(vls, self.mu[0], np.where(prim, self.mu[5], 0.05*self.sp['fold_tr']))
        sd = np.where(vls, TR_SD[0], np.where(prim, TR_SD[5], EP_SD))
        pep = np.where(epi, capped_mean(mean, sd, acq), 0.0)
        return float(pnew.sum()), float(((1 - pnew)*pep).sum())

    def log(self):
        """ One row per infection (see the module docstring) """
        if not self.records:
            return pd.DataFrame(columns=['ti', 'year', 'uid', 'route', 'vl_source', 'category', 'source', 'female', 'age'])
        return pd.DataFrame({k: np.concatenate([r[k] for r in self.records]) for k in self.records[0]})

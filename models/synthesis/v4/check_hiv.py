"""
Standalone checks of SynthHIV (no network, no other-cause death): a cohort infected at fixed ages, run untreated, or
started on ART and later stopped.

    python check_hiv.py    # env hp_v4; prints the numbers, about a minute

1. Untreated: survival from infection, and CD4/VL by years since infection, by age at infection.
2. ART: everyone with good adherence (adhav 0.95, adhvar 0.05) starts a regimen 2 years after infection; the share with
   VL < 2.7 among those on ART with nactive >= 3, from 6 months on ART; then ART stops for all at 4 years, and VL in
   the next step is compared with vmax before.
"""
import sys
from pathlib import Path
import numpy as np
import starsim as ss
sys.path.insert(0, str(Path(__file__).resolve().parent))
from synth_hiv import SynthHIV # noqa: E402

START = 2000


class Cohort(ss.Intervention):
    """ Infect everyone at the first step at fixed ages; optionally start ART at `art_at` years and stop it at `stop_at` """
    def __init__(self, ages=(25, 35, 45), art_at=None, stop_at=None, regimen=2, good_adh=True, **kwargs):
        super().__init__(**kwargs)
        self.ages, self.art_at, self.stop_at, self.regimen, self.good_adh = ages, art_at, stop_at, regimen, good_adh
        self.log = []
        return

    def step(self):
        ppl, h = self.sim.people, self.sim.diseases.hiv
        au = ppl.auids
        yrs = self.ti*0.25
        if self.ti == 0:
            ppl.age[au] = np.array(self.ages)[np.arange(len(au)) % len(self.ages)]
            h.infect(au)
        if self.art_at is not None and np.isclose(yrs, self.art_at):
            if self.good_adh:
                h.adhav[au], h.adhvar[au] = 0.95, 0.05
            h.start_art(au, regimen=self.regimen)
        if self.stop_at is not None and np.isclose(yrs, self.stop_at):
            self.stopped = h.stop_art(au)
            self.vmax_at_stop = h.vmax.raw[self.stopped].copy()
        inf = au[h.infected.raw[au]]
        self.log.append(dict(t=yrs, uids=inf.copy(), vl=h.vl.raw[inf].copy(), cd4=h.cd4.raw[inf].copy(), onart=h.onart.raw[inf].copy(),
                             nactive_tm1=h.nactive_tm1.raw[inf].copy(), tcur_tm1=h.tcur_tm1.raw[inf].copy(), vmax_tm1=h.vmax_tm1.raw[inf].copy(),
                             age0=h.age_infection.raw[inf].copy()))
        return


def make(n=6000, years=30, seed=1, **kwargs):
    hiv = SynthHIV(**{k: kwargs.pop(k) for k in list(kwargs) if k not in ('ages', 'art_at', 'stop_at', 'regimen', 'good_adh')})
    sim = ss.Sim(n_agents=n, start=START, stop=START + years, dt=0.25, diseases=hiv, interventions=Cohort(**kwargs), rand_seed=seed, verbose=0)
    sim.run()
    return sim


def untreated(n=6000, seed=1):
    sim = make(n=n, years=40, seed=seed)
    ppl, h = sim.people, sim.diseases.hiv
    log = sim.interventions.cohort.log
    age0 = log[0]['age0']
    uids0 = log[0]['uids']
    # Death time: the last step each was alive with HIV
    last = {}
    for rec in log:
        for u in rec['uids']:
            last[u] = rec['t']
    surv = np.array([last[u] + 0.25 for u in uids0])
    alive_end = np.isin(uids0, log[-1]['uids'])
    print('Untreated survival from infection (years), no other-cause death:')
    for a in sorted(set(age0)):
        s = surv[age0 == a]
        print(f'  age {a:.0f}: median {np.median(s):.1f}, IQR {np.percentile(s, 25):.1f}-{np.percentile(s, 75):.1f}, alive at 40 y {alive_end[age0 == a].mean():.1%}')
    print(f'  all: median {np.median(surv):.1f}')
    print('Median CD4 / VL among those alive, by years since infection (all ages):')
    for rec in log:
        if rec['t'] in (0.25, 1, 2, 4, 6, 8, 10, 12):
            print(f"  {rec['t']:>5}: CD4 {np.median(rec['cd4']):6.0f}  VL {np.median(rec['vl']):.2f}  (n={len(rec['uids'])})")
    r = sim.results.hiv
    print(f"  events over the run per person: WHO3 {r.who3_events.sum()/n:.2f}, TB {r.tb_events.sum()/n:.2f}, ADC {r.adc_events.sum()/n:.2f}; HIV deaths {r.hiv_deaths.sum()/n:.2f}")
    return sim, surv


def on_art(n=4000, seed=2, regimen=2):
    sim = make(n=n, years=6, seed=seed, art_at=2, stop_at=4, regimen=regimen)
    log = sim.interventions.cohort.log
    print(f'On ART ({regimen}) from 2 years after infection, good adherence:')
    for rec in log:
        if 2.5 <= rec['t'] < 4:
            sel = rec['onart'] & (rec['nactive_tm1'] >= 3) & (rec['tcur_tm1'] >= 0.25) # at least 6 months on ART by the end of this step
            print(f"  {rec['t']:.2f}: VL < 2.7 in {np.mean(rec['vl'][sel] < 2.7):.1%} of {sel.sum()} with nactive_tm1 >= 3 and >= 6 m on ART; "
                  f"all on ART: {np.mean(rec['vl'][rec['onart']] < 2.7):.1%}; median CD4 {np.median(rec['cd4'][rec['onart']]):.0f}")
    coh = sim.interventions.cohort
    after = next(rec for rec in log if np.isclose(rec['t'], 4.25))
    m = np.isin(after['uids'], coh.stopped)
    gap = after['vl'][m] - after['vmax_tm1'][m]
    print(f'  stopped at 4 y: next step VL − vmax_tm1: max |gap| {np.abs(gap).max():.2e} over {m.sum()} (VL {np.median(after["vl"][m]):.2f})')
    return sim


def sweep(n=3000):
    """ Median untreated survival (ages pooled) across gx and fx, and with core's fold_decr_hivdeath (0.25) """
    print('Median untreated survival by parameter (ages 25/35/45 pooled):')
    for kw in (dict(gx=1.0), dict(gx=1.5), dict(gx=2.0), dict(fx=0.70), dict(fx=1/0.70), dict(fold_decr_hivdeath=0.25)):
        log = make(n=n, years=40, seed=3, **kw).interventions.cohort.log
        last = {}
        for rec in log:
            last.update(dict.fromkeys(rec['uids'].tolist(), rec['t']))
        print(f"  {kw}: {np.median([last[u] + 0.25 for u in log[0]['uids'].tolist()]):.1f}")
    return


if __name__ == '__main__':
    untreated()
    sweep()
    on_art(regimen=2)
    on_art(regimen=3)

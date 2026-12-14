"""
Synthesis′'s natural history (models/synthesis/v4/synth_hiv.py, `SynthHIV`) driven the same way as the other models
in measure.py: a closed cohort infected at ages 20-24, 30-34 and 40-44, with the same arms of ART started and stopped
at fixed times since infection, recorded in the same form (one pickle per run in raw_results/nat_hist_side/, which
`measure.py summary` reads).

Differences from measure.py, all because SynthHIV runs here on its own (no SynthPop, network or cascade):
- no deaths from other causes, so nobody is censored before 21 years;
- quarterly steps (SynthHIV requires dt = 0.25), so CD4 and infectiousness are recorded every 3 months;
- "suppressive" ART is TDF/3TC/DTG (regimen 3) with each person's own adherence (Synthesis's pattern 2), so some
  fail and develop resistance; "non-suppressive" (arm u5) is the same regimen with adherence held at 0.3 (below 0.5,
  where Synthesis's table gives VL = its maximum − 0.5);
- relative infectiousness is the VL band's per-partner value over the chronic band's (3.7-4.7 log10, 0.03 per
  partner per quarter: `chronic_infectiousness()`), for this quarter's VL.

    python measure_synthesis.py [SEEDS]
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import pickle
from pathlib import Path
import numpy as np
import pandas as pd
import starsim as ss

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'models' / 'synthesis' / 'v4'))
sys.path.insert(0, str(HERE))
from synth_hiv import SynthHIV, TR_CHRONIC # noqa: E402
from measure import AGES, ARMS, SHARE, STORE, T0, STOP, MONTHS, N_PER_AGE # noqa: E402

DT = 0.25


class CohortART(ss.Intervention):
    """ Starts and stops ART on schedule, as an intervention (where Synthesis′'s cascade acts: SynthHIV's step reads
    what the interventions did before it) """
    def step(self):
        c, h = self.sim.analyzers.cohort, self.sim.diseases.hiv
        if self.ti == 0:
            return
        u = ss.uids(np.arange(c.n))
        ty = self.ti*DT
        live = np.isnan(c.t_end)
        go = live & ~c.started & (ty + 1e-6 >= c.t_art)
        if go.any():
            c.cd4_art[go] = h.cd4.raw[u[go]]
            h.start_art(u[go], regimen=3)
        c.started |= go
        st = live & c.started & ~c.stopped & (ty + 1e-6 >= c.t_stop)
        if st.any():
            h.stop_art(u[st])
        c.stopped |= st
        return


class Cohort(ss.Analyzer):
    """ Infects everyone at the first step at their age, and records (as measure.py's Cohort); CohortART gives ART """
    def init_post(self):
        super().init_post()
        ppl = self.sim.people
        self.rng = np.random.default_rng(self.sim.pars.rand_seed + 77)
        n = len(ppl.auids)
        self.n = n
        self.age_group = np.repeat(AGES, n//len(AGES) + 1)[:n]
        self.arm = self.rng.choice(list(SHARE), size=n, p=list(SHARE.values()))
        self.t_art = np.array([np.nan if ARMS[a][0] is None else ARMS[a][0] for a in self.arm])
        self.t_stop = np.array([np.nan if ARMS[a][2] is None else ARMS[a][2] for a in self.arm])
        self.started, self.stopped = np.zeros(n, bool), np.zeros(n, bool)
        self.cd4_art, self.t_end, self.cause, self.t_aids = (np.full(n, np.nan) for _ in range(4))
        self.cause = np.zeros(n, int)
        self.cd4m = np.full((n, MONTHS), np.nan, np.float32)
        self.relm = np.full((n, MONTHS), np.nan, np.float32)
        return

    def step(self):
        ppl, h = self.sim.people, self.sim.diseases.hiv
        u = ss.uids(np.arange(self.n))
        ty = self.ti*DT
        if self.ti == 0:
            ppl.age[u] = self.age_group + self.rng.random(self.n)*5
            self.age0 = ppl.age.raw[u].copy()
            self.female = ppl.female.raw[u].copy()
            h.infect(u)
            low = u[self.arm == 'u5']
            h.adhav[low], h.adhvar[low] = 0.3, 0.0
            return
        live = np.isnan(self.t_end)
        dead = live & np.isin(u, h.dead_uids)
        self.t_end[dead], self.cause[dead] = ty, 1
        live &= ~dead
        cd4 = h.cd4.raw[u]
        first = live & (cd4 < 200) & np.isnan(self.t_aids)
        self.t_aids[first] = ty
        m = int(round(ty*12))
        if m < MONTHS:
            band = h.vl_band(u, lag=0)
            tab = np.concatenate([[h.p.tr_rate_undetec_vl], TR_CHRONIC*h.p.fold_tr, [h.p.tr_rate_primary]])
            self.cd4m[live, m] = cd4[live]
            self.relm[live, m] = (tab[band - 1]/h.chronic_infectiousness())[live]
        return

    def finalize(self):
        super().finalize()
        d = pd.DataFrame(dict(uid=np.arange(self.n), age_group=self.age_group, age0=self.age0, female=self.female, arm=self.arm,
                              t_end=self.t_end, cause=self.cause, t_aids=self.t_aids, t_art=np.where(self.started, self.t_art, np.nan),
                              t_stop=np.where(self.stopped, self.t_stop, np.nan), cd4_art=self.cd4_art))
        self.out = dict(people=d, cd4=self.cd4m, rel=self.relm, dt=DT, follow=STOP - T0)
        return


def run(seed):
    n = N_PER_AGE*len(AGES)
    sim = ss.Sim(n_agents=n, start=T0, stop=STOP + DT, dt=DT, rand_seed=seed, verbose=0, diseases=SynthHIV(), interventions=CohortART(name='cohort_art'), analyzers=Cohort(name='cohort'))
    sim.run()
    STORE.mkdir(parents=True, exist_ok=True)
    (STORE / f'synthesis_p0_s{seed}.pkl').write_bytes(pickle.dumps(sim.analyzers.cohort.out))
    print('synthesis seed', seed, 'done', flush=True)


if __name__ == '__main__':
    for s in range(1, (int(sys.argv[1]) if len(sys.argv) > 1 else 3) + 1):
        run(s)

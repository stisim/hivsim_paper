"""
Natural history (H) measured the same way in EMOD′, Optima′ and HIVsim (docs/interim/nat_hist_side/nat_hist.md): each
model's own D, network, T, S and H as the swap runner builds them (`common/swaps` `build`), with no cascade (C) and
transmission switched off (tier 2's `beta` knob at 0), plus a cohort driver. In 2000 the driver infects a cohort of
people without HIV through the model's own H, at ages 20-24, 30-34 and 40-44, and then starts and stops ART on
fixed schedules through the model's `CascadeHost` (`start_art(uids, arm)`, `stop_art(uids)`), the way any cascade
does. Each person is followed to 2021 (21 years), or to death or leaving the population.

Arms (assigned at random within each age group):
    untreated   never on ART (half the cohort)
    s1          suppressive ART from 1 year after infection, never stopped
    s5          suppressive ART from 5 years
    s8          suppressive ART from 8 years (most start late, at low CD4)
    u5          non-suppressive ART from 5 years
    stop5_7     suppressive ART from 5 years, stopped at 7 years (2 years on ART), never restarted

Recorded per person: time of infection, of each ART start and stop, of first CD4 < 200, of death and its cause (HIV,
which includes deaths on ART, or other), or of leaving (Optima′'s population forcing); and, each month after
infection, CD4 and infectiousness relative to the model's own untreated chronic stage (the H interface's measure,
docs/components.md decision 7): EMOD′ and Optima′ `infectiousness()` / `chronic_infectiousness()`; HIVsim, sti.HIV's
`infectiousness()` (rel_trans, 1 in latent infection, times ART's multiplier).

    python measure.py runs [CORES]   # one pickle per run in raw_results/nat_hist_side/ (gitignored)
    python measure.py one MODEL      # a quick check, to 2003
    python measure.py summary        # survival.csv, curves.csv, art_mortality.csv, measured.csv, infectiousness.csv (and printed)

Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import pickle
import time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
STORE = REPO / 'raw_results' / 'nat_hist_side'
T0, STOP = 2000, 2021
AGES = [20, 30, 40] # Lower edges of the 5-year age groups at infection
N_PER_AGE = 3000 # Infected per age group per run (fewer if fewer people without HIV are that age)
ARMS = dict(untreated=(None, 'suppressive', None), s1=(1, 'suppressive', None), s5=(5, 'suppressive', None), s8=(8, 'suppressive', None),
            u5=(5, 'nonsuppressive', None), stop5_7=(5, 'suppressive', 7)) # arm: (years from infection to ART, arm, years from infection to stopping)
SHARE = dict(untreated=0.5, s1=0.1, s5=0.1, s8=0.1, u5=0.1, stop5_7=0.1)
RUNS = { # model: (factory file, slots, parameter sets, seeds, options)
    'emod': ('models/emod/v4/components.py', ['D', 'RN', 'S', 'T', 'H'], [0, 25, 50], 1, {}),
    'optima': ('models/optima/v4/components.py', ['D', 'S', 'T', 'H'], [0], 2, {}),
    'hivsim': ('models/hivsim/components.py', ['D', 'RN', 'V'], [0], 3, dict(n_agents=40_000)),
}
MONTHS = 12*(STOP - T0) + 1


def make_cohort(model):
    import starsim as ss

    class Cohort(ss.Analyzer):
        """ Infects the cohort in T0, starts and stops ART on schedule, and records each person (an analyzer, so it acts after the step's deaths are resolved; its infections and ART moves take effect from the next step) """
        def __init__(self, **kwargs):
            super().__init__(name='cohort', **kwargs)
            self.model = model
            self.uids = None
            return

        def init_post(self):
            super().init_post()
            self.host = self.sim.analyzers.outputs.host
            self.hiv = self.sim.diseases.hiv
            self.rng = np.random.default_rng(self.sim.pars.rand_seed + 77)
            return

        def infect(self, uids):
            hiv = self.hiv
            if self.model == 'hivsim':
                got = hiv.infect(uids)
                hiv.set_infection(got)
                return ss.uids(got)
            return ss.uids(hiv.infect(uids))

        def relinf(self, uids):
            hiv = self.hiv
            if self.model == 'hivsim':
                return np.asarray(hiv.infectiousness(uids), float)
            return hiv.infectiousness(uids)/hiv.chronic_infectiousness()

        def step(self):
            sim, ppl, now = self.sim, self.sim.people, self.t.now('year')
            host = self.host
            if self.uids is None:
                if now < T0 - 1e-9:
                    return
                au = ppl.auids
                age = host.age_years(au)
                free = ~np.asarray(host.infected(au), bool) & (ppl.ti_dead.raw[au] != sim.ti)
                picks, ages = [], []
                for a in AGES:
                    pool = au[free & (age >= a) & (age < a + 5)]
                    pick = self.rng.permutation(pool)[:N_PER_AGE]
                    picks.append(pick)
                    ages.append(np.full(len(pick), a))
                u = ss.uids(np.concatenate(picks))
                ag = np.concatenate(ages)
                got = self.infect(u)
                keep = np.isin(u, got)
                self.uids, n = u[keep], int(keep.sum())
                self.t_inf = now
                arm = self.rng.choice(list(SHARE), size=n, p=list(SHARE.values()))
                self.df = pd.DataFrame(dict(uid=np.asarray(self.uids), age_group=ag[keep], age0=host.age_years(self.uids), female=np.asarray(host.female(self.uids), bool), arm=arm))
                self.t_art = np.array([np.nan if ARMS[a][0] is None else ARMS[a][0] for a in arm]) # Years from infection
                self.t_stop = np.array([np.nan if ARMS[a][2] is None else ARMS[a][2] for a in arm])
                self.supp = np.array([ARMS[a][1] == 'suppressive' for a in arm])
                self.started = np.zeros(n, bool)
                self.stopped = np.zeros(n, bool)
                self.cd4_art = np.full(n, np.nan)
                self.t_end = np.full(n, np.nan) # Years from infection to death or leaving
                self.cause = np.zeros(n, int) # 0 followed to the end, 1 HIV death, 2 other death, 3 left the population
                self.t_aids = np.full(n, np.nan) # First CD4 < 200
                self.cd4m = np.full((n, MONTHS), np.nan, np.float32)
                self.relm = np.full((n, MONTHS), np.nan, np.float32)
                self.last_month = -1
            u = self.uids
            ty = now - self.t_inf
            live = np.isnan(self.t_end)
            # Deaths and departures of this step (resolved before analyzers)
            gone = live & (~ppl.alive.raw[u] | (ppl.ti_dead.raw[u] == sim.ti) | (ppl.ti_removed.raw[u] == sim.ti) if hasattr(ppl, 'ti_removed') else live & ~ppl.alive.raw[u])
            gone &= live
            if gone.any():
                g = u[gone]
                causes = np.asarray(ppl.cause_of_death.raw[g])
                names = np.array(ppl.causes + ['none'])[np.where(causes >= 0, causes, len(ppl.causes))]
                c = np.where(np.isin(names, ['hiv', 'art']), 1, np.where(names == 'none', 3, 2))
                self.t_end[gone] = ty
                self.cause[gone] = c
            live = np.isnan(self.t_end)
            lu = u[live]
            cd4 = np.asarray(self.host.cd4(lu), float)
            low = live.copy(); low[live] = cd4 < 200
            first = low & np.isnan(self.t_aids)
            self.t_aids[first] = ty
            m = int(np.floor(ty*12 + 1e-6))
            if m != self.last_month and m < MONTHS:
                self.cd4m[live, m] = cd4
                self.relm[live, m] = self.relinf(lu)
                self.last_month = m
            # ART on schedule (from the next step)
            go = live & ~self.started & (ty + 1e-6 >= self.t_art)
            for supp in (True, False):
                k = go & (self.supp == supp)
                if k.any():
                    self.cd4_art[k] = np.asarray(self.host.cd4(u[k]), float)
                    self.host.start_art(u[k], 'suppressive' if supp else 'nonsuppressive')
            self.started |= go
            st = live & self.started & ~self.stopped & (ty + 1e-6 >= self.t_stop)
            if st.any():
                self.host.stop_art(u[st])
            self.stopped |= st
            return

        def finalize(self):
            super().finalize()
            d = self.df
            d['t_end'], d['cause'], d['t_aids'], d['t_art'], d['t_stop'], d['cd4_art'] = self.t_end, self.cause, self.t_aids, self.t_art, self.t_stop, self.cd4_art
            d.loc[~self.started, 't_art'] = np.nan
            d.loc[~self.stopped, 't_stop'] = np.nan
            self.out = dict(people=d, cd4=self.cd4m, rel=self.relm, dt=float(self.t.dt_year), follow=STOP - self.t_inf)
            return

    return Cohort


def run_one(args):
    model, pid, seed = args
    out = STORE / f'{model}_p{pid}_s{seed}.pkl'
    if out.exists():
        return model, pid, seed, 0.0, ''
    try:
        from common import swaps
        path, slots, pids, seeds, opts = RUNS[model]
        cfg = dict(pairs={model: [pid]}, seeds=1, stop=STOP, models={model: path})
        cell = dict(swaps.cells(cfg)[0], seed=seed, cell=f'p{pid}_s{seed}')
        sim = swaps.build({s: model for s in slots} | opts, cell, cfg, knobs=dict(beta=0.0))
        if model == 'hivsim': # sti.ART holds ART's states and biology; with no cascade, it starts and stops no one itself
            sys.path.insert(0, str(REPO / 'models' / 'hivsim'))
            import components as hc
            sim.pars['interventions'] = list(sim.pars['interventions']) + [hc.make_art('cascade')]
        sim.pars['analyzers'] = list(sim.pars['analyzers']) + [make_cohort(model)()]
        T = time.time()
        sim.run()
        STORE.mkdir(parents=True, exist_ok=True)
        out.write_bytes(pickle.dumps(sim.analyzers.cohort.out))
        return model, pid, seed, time.time() - T, ''
    except Exception:
        import traceback
        return model, pid, seed, 0.0, traceback.format_exc()


def runs(cores):
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(m, p, 100*i + s) for m, (_, _, pids, seeds, _) in RUNS.items() for i, p in enumerate(pids) for s in range(1, seeds + 1)]
    with ProcessPoolExecutor(cores) as ex:
        for r in ex.map(run_one, jobs):
            print(*r[:4], r[4][-3000:], flush=True)


# %% Summary

GRID = np.arange(0, 21.0001, 0.25)


def km(t, event, grid=GRID):
    """ Kaplan-Meier survival S(t) at each grid point, and the median (NaN if not reached) """
    t, event = np.asarray(t, float), np.asarray(event, bool)
    times = np.unique(t[event])
    s, ts, ss_ = 1.0, [0.0], [1.0]
    for x in times:
        d = np.sum((t == x) & event)
        r = np.sum(t >= x)
        s *= 1 - d/r
        ts.append(x); ss_.append(s)
    ts, ss_ = np.array(ts), np.array(ss_)
    S = ss_[np.searchsorted(ts, grid, side='right') - 1]
    below = ts[ss_ <= 0.5]
    return S, (below[0] if len(below) else np.nan)


def load(model):
    files = sorted(STORE.glob(f'{model}_*.pkl'))
    rs = [pickle.loads(f.read_bytes()) for f in files]
    if not rs:
        return None
    ppl = pd.concat([r['people'].assign(run=i) for i, r in enumerate(rs)], ignore_index=True)
    ppl['follow'] = rs[0]['follow']
    return ppl, np.concatenate([r['cd4'] for r in rs]), np.concatenate([r['rel'] for r in rs]), len(rs)


def summary():
    surv, curves, artm, meas, inf_rows = [], [], [], [], []
    for model in list(RUNS) + ['synthesis', 'tlo']: # Synthesis′ from measure_synthesis.py, the TLO port from measure_tlo.py
        got = load(model)
        if got is None:
            continue
        ppl, cd4, rel, nruns = got
        end = ppl.t_end.fillna(ppl.follow).to_numpy()
        hivd = (ppl.cause == 1).to_numpy()
        # 1. Untreated survival from infection, and time to CD4 < 200 or HIV death, by age at infection
        un = (ppl.arm == 'untreated').to_numpy()
        for ag in AGES + ['all']:
            m = un & ((ppl.age_group == ag).to_numpy() if ag != 'all' else True)
            S, med = km(end[m], hivd[m])
            aids_t = np.fmin(ppl.t_aids.to_numpy(), np.where(hivd, end, np.nan))
            ev_a = np.isfinite(aids_t)
            Sa, med_a = km(np.where(ev_a, aids_t, end)[m], ev_a[m])
            surv += [dict(model=model, age_group=ag, what='hiv_survival', years=g, value=v) for g, v in zip(GRID, S)]
            surv += [dict(model=model, age_group=ag, what='aids_free', years=g, value=v) for g, v in zip(GRID, Sa)]
            meas.append(dict(model=model, age_group=ag, n=int(m.sum()), runs=nruns, median_survival=med, median_to_aids=med_a,
                             surv_5y=S[GRID == 5][0], surv_10y=S[GRID == 10][0], surv_15y=S[GRID == 15][0], surv_20y=S[GRID == 20][0],
                             share_hiv_deaths_followed=float(hivd[m].mean())))
        # Lifetime infectiousness of an untreated infection: the mean relative infectiousness of those alive each month, times
        # survival from HIV (Kaplan-Meier), summed (in years at the untreated chronic level); and the part in the first 6 months
        r = pd.Series([np.nanmean(rel[un, mo]) if np.isfinite(rel[un, mo]).sum() >= 20 else np.nan for mo in range(MONTHS)]).ffill(limit=2)
        if model == 'hivsim': # Recorded before the first step, when sti.HIV hasn't yet set acute infectiousness
            r[0] = r[1]
        if model == 'synthesis': # Recorded quarterly from the end of the first quarter: the primary quarter is tr_rate_primary/chronic (0.16/0.03)
            r[0:3] = 0.16/0.03
        Sm, _ = km(end[un], hivd[un], grid=np.arange(MONTHS)/12)
        w = (r.to_numpy()*Sm)[:MONTHS - 1]/12
        inf_rows.append(dict(model=model, first_6m=w[:6].sum(), first_year=w[:12].sum(), total_21y=w.sum(), share_first_6m=w[:6].sum()/w.sum(),
                             years_alive_21y=Sm[:MONTHS - 1].sum()/12, mean_rel_alive=w.sum()/(Sm[:MONTHS - 1].sum()/12),
                             rel_1y=r[12], rel_5y=r[60], rel_10y=r[120], rel_15y=r[180]))
        # 2-3. Monthly means of relative infectiousness and CD4 quantiles, by arm (all ages)
        for arm in ARMS:
            a = (ppl.arm == arm).to_numpy()
            for mo in range(MONTHS):
                r, c = rel[a, mo], cd4[a, mo]
                ok = np.isfinite(r)
                if ok.sum() < 20:
                    continue
                cc = c[np.isfinite(c) & (c < 1e5)]
                curves.append(dict(model=model, arm=arm, years=mo/12, n=int(ok.sum()), relinf=float(r[ok].mean()),
                                   cd4_p25=np.percentile(cc, 25) if len(cc) else np.nan, cd4_med=np.median(cc) if len(cc) else np.nan, cd4_p75=np.percentile(cc, 75) if len(cc) else np.nan))
        # 4. HIV death rate by time on ART (per 100 person-years), and after stopping; untreated, by time since infection
        bins = [0, 0.5, 1, 2, 3, 5, 10, 21]
        def rates(t0, t1, label, arm):
            """ Person-time and HIV deaths in each bin of time since t0 (per person, years since infection), up to t1 (or the end) """
            ok = np.isfinite(t0)
            s, e = t0[ok], np.minimum(end[ok], t1[ok])
            dead = hivd[ok] & (end[ok] <= t1[ok] + 1e-9)
            for lo, hi in zip(bins[:-1], bins[1:]):
                py = np.clip(np.minimum(e - s, hi) - lo, 0, None).sum()
                d = (dead & (e - s >= lo) & (e - s < hi)).sum()
                if py > 0:
                    artm.append(dict(model=model, arm=arm, clock=label, lo=lo, hi=hi, py=py, deaths=int(d), rate100=100*d/py))
        inf = np.full(len(ppl), np.inf)
        for arm in ARMS:
            a = (ppl.arm == arm).to_numpy()
            t_art = np.where(a, ppl.t_art.to_numpy(), np.nan)
            t_stop = ppl.t_stop.to_numpy()
            if arm == 'untreated':
                rates(np.where(a, 0.0, np.nan), inf, 'since_infection', arm)
            elif arm == 'stop5_7':
                rates(t_art, np.where(np.isfinite(t_stop), t_stop, inf), 'on_art', arm)
                rates(np.where(a, t_stop, np.nan), inf, 'since_stop', arm)
            else:
                rates(t_art, inf, 'on_art', arm)
        # Survival after stopping ART (arm stop5_7), from the stop; and HIV survival from infection in each ART arm
        a = (ppl.arm == 'stop5_7').to_numpy() & np.isfinite(ppl.t_stop.to_numpy())
        S, med = km((end - ppl.t_stop.to_numpy())[a], hivd[a])
        meas.append(dict(model=model, age_group='after_stop', n=int(a.sum()), runs=nruns, median_survival=med, surv_5y=S[GRID == 5][0], surv_10y=S[GRID == 10][0]))
        for arm in ARMS:
            m = (ppl.arm == arm).to_numpy()
            S, _ = km(end[m], hivd[m])
            surv += [dict(model=model, age_group='all', what=f'hiv_survival_{arm}', years=g, value=v) for g, v in zip(GRID, S)]
        # CD4 at ART start, by arm
        for arm in ['s1', 's5', 's8', 'u5', 'stop5_7'] if ppl.cd4_art.notna().any() else []:
            a = (ppl.arm == arm).to_numpy() & np.isfinite(ppl.t_art.to_numpy())
            c = ppl.cd4_art.to_numpy()[a]
            meas.append(dict(model=model, age_group=f'cd4_at_start_{arm}', n=int(a.sum()), runs=nruns, median_survival=np.median(c) if len(c) else np.nan,
                             surv_5y=np.mean(c < 200) if len(c) else np.nan))
    surv, curves, artm, meas, infx = (pd.DataFrame(x) for x in (surv, curves, artm, meas, inf_rows))
    infx.round(4).to_csv(HERE / 'infectiousness.csv', index=False)
    surv.round(4).to_csv(HERE / 'survival.csv', index=False)
    curves.round(4).to_csv(HERE / 'curves.csv', index=False)
    artm.round(4).to_csv(HERE / 'art_mortality.csv', index=False)
    meas.round(4).to_csv(HERE / 'measured.csv', index=False)
    with pd.option_context('display.width', 250, 'display.max_columns', 30, 'display.max_rows', 500):
        print(meas.round(3).to_string())
        print(infx.round(3).to_string())
        print(artm.round(3).to_string())


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'summary'
    if what == 'runs':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
    elif what == 'one': # A quick check: one model, a short run, into a scratch store
        STOP = int(sys.argv[3]) if len(sys.argv) > 3 else 2003
        MONTHS = 12*(STOP - T0) + 1
        STORE = REPO / 'raw_results' / 'nat_hist_side_check'
        m = sys.argv[2]
        res = run_one((m, RUNS[m][2][0], 1))
        print(res)
        if not res[4]:
            r = pickle.loads((STORE / f'{m}_p{RUNS[m][2][0]}_s1.pkl').read_bytes())
            p = r['people']
            print(p.groupby('arm').agg(n=('uid', 'size'), dead_hiv=('cause', lambda c: (c == 1).sum()), other=('cause', lambda c: (c == 2).sum()), left=('cause', lambda c: (c == 3).sum()), started=('t_art', lambda x: x.notna().sum())))
            print('mean CD4 by month', np.round(np.nanmean(r['cd4'], 0)[::6], 0))
            print('mean relinf by month', np.round(np.nanmean(r['rel'], 0)[::3], 2))
    else:
        summary()

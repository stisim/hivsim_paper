"""
The treatment cascade measured the same way in EMOD′, Optima′ and HIVsim (docs/interim/art_side/art_side.md):
each model as the swap runner builds it (all slots its own), with `CascadeTrack` watching every person's place in
the cascade through the model's `CascadeHost.cascade_stage()`, each step.

    python measure.py runs [CORES]   # small runs, one pickle each in raw_results/art_side/ (gitignored)
    python measure.py summary        # measured.csv, km.csv (and printed)

Measured, 2005-2024 (Malawi):
- diagnosis rate per person-year among people with HIV not yet diagnosed, by sex; the share of diagnoses at CD4 < 200;
  and the share from a symptom-triggered test where the model has one (EMOD′'s symptomatic presentation, HIVsim's
  low-CD4 testing);
- time from diagnosis to the first ART start (Kaplan-Meier, censored at death or the end), by period of diagnosis;
- the share suppressed (on the suppressive arm) among those 6-12 months after an ART start (person-time weighted);
- the rate of stopping ART (alive) per person-year on ART, and of restarting per person-year off ART after an
  interruption, with the share restarting within 1 year (Kaplan-Meier).
A stop and a restart within the same step (EMOD′'s dropout with an immediate restart) are not seen: they are not an
interruption.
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
STORE = REPO / 'raw_results' / 'art_side'
Y0, Y1 = 1960, 2026 # Accumulator years
STOP = 2025
RUNS = { # model: (factory file, slots, parameter sets, seeds)
    'emod': ('models/emod/v4/components.py', ['D', 'RN', 'S', 'T', 'H', 'C'], [0, 25, 50], 2),
    'optima': ('models/optima/v4/components.py', ['D', 'S', 'T', 'H', 'C'], [0], 4),
    'hivsim': ('models/hivsim/components.py', ['D', 'RN', 'V', 'C'], [0], 8),
}
LABELS = {} # uid -> the pathway of a positive test in this step (filled by the patches below)
SYMPTOM_PATHWAYS = {'cx_sym_test_p', 'low_cd4_testing'} # EMOD′'s symptomatic presentation; HIVsim's testing of CD4 < 200


def patch():
    """ Record which pathway's test found each positive (EMOD′'s condensed cascade, HIVsim's HIVTest) """
    from common.cascade import cascade as cx
    old = cx.Test.administer
    def administer(self, uids):
        out = old(self, uids)
        for u in np.asarray(out['positive']):
            LABELS[int(u)] = self.name
        return out
    cx.Test.administer = administer
    import stisim as sti
    old_step = sti.HIVTest.step
    def step(self, uids=None):
        out = old_step(self, uids=uids)
        for u in np.asarray(out['positive']):
            LABELS[int(u)] = self.name
        return out
    sti.HIVTest.step = step


def make_track():
    import starsim as ss

    class CascadeTrack(ss.Analyzer):
        """ Each person's diagnosis, ART starts and stops, and suppression, through the host's cascade_stage() """
        def __init__(self, **kwargs):
            super().__init__(name='cascadetrack', **kwargs)
            self.define_states(ss.BoolArr('dx', default=False), ss.BoolArr('on', default=False), ss.FloatArr('t_dx'), ss.FloatArr('t_art1'),
                               ss.FloatArr('t_start'), ss.FloatArr('t_seen'), ss.IntArr('n_starts', default=0), ss.IntArr('band_dx', default=-1),
                               ss.BoolArr('sym_dx', default=False), ss.BoolArr('fem', default=False))
            n = Y1 - Y0
            self.acc = {k: np.zeros((n, 2)) for k in ['py_undx', 'n_dx', 'n_dx_low', 'n_dx_sym', 'py_on', 'n_stop', 'py_off', 'n_restart', 'py_win', 'py_win_sup', 'py_supp']}
            self.stops, self.restarts = [], [] # (uid, year)
            return

        def step(self):
            host = self.sim.analyzers.outputs.host
            ppl, now = self.sim.people, self.t.now('year')
            dt = self.t.dt_year
            au = ppl.auids
            au = au[host.age_years(au) >= 0]
            if not len(au):
                return
            dying = np.asarray(host.dying(au), bool)
            inf = np.asarray(host.infected(au), bool)
            st = host.cascade_stage(au)
            was_on, was_dx = self.on.raw[au], self.dx.raw[au]
            on = np.where(dying, was_on, np.asarray(st['on_art'], bool) & inf) # Those dying this step: as before
            dx = (np.asarray(st['diagnosed'], bool) | on) & inf | was_dx
            sup = np.asarray(st['suppressive'], bool) & on
            fem = np.asarray(host.female(au), bool).astype(int)
            self.fem[au] = fem.astype(bool)
            yi = int(np.floor(now + 1e-9)) - Y0
            if not 0 <= yi < Y1 - Y0:
                return
            A = self.acc
            def add(key, mask, w=1.0):
                A[key][yi] += w*np.bincount(fem[mask], minlength=2)
            # Diagnoses
            new_dx = dx & ~was_dx
            u = au[new_dx]
            self.t_dx[u] = now
            band = np.asarray(host.cd4_band(u))
            self.band_dx[u] = band
            sym = np.array([LABELS.get(int(x), '') in SYMPTOM_PATHWAYS for x in u], bool)
            self.sym_dx[u] = sym
            add('py_undx', inf & ~dx, dt)
            add('n_dx', new_dx)
            low = np.zeros(len(au), bool); low[new_dx] = band >= 4 # CD4 < 200 (bands gt50, lt50)
            add('n_dx_low', low)
            s = np.zeros(len(au), bool); s[new_dx] = sym
            add('n_dx_sym', s)
            LABELS.clear()
            # ART starts and stops
            start = on & ~was_on
            first = start & (self.n_starts.raw[au] == 0)
            self.t_art1[au[first]] = now
            restart = start & ~first
            add('n_restart', restart)
            self.restarts += [(int(x), now) for x in au[restart]]
            self.n_starts[au[start]] += 1
            self.t_start[au[start]] = now
            stop = ~on & was_on & ~dying
            add('n_stop', stop)
            self.stops += [(int(x), now) for x in au[stop]]
            self.on[au] = on
            self.dx[au] = dx
            add('py_on', on & ~start, dt) # On ART through the step (start of the step to its end)
            add('py_supp', sup & ~start, dt)
            add('py_off', ~on & (self.n_starts.raw[au] > 0) & inf & ~dying & ~stop, dt)
            since = now - self.t_start.raw[au]
            win = on & (since >= 0.5 - 1e-6) & (since < 1 - 1e-6)
            add('py_win', win, dt)
            add('py_win_sup', win & sup, dt)
            self.t_seen[au] = now
            return

        def finalize(self):
            super().finalize()
            uids = np.arange(len(self.t_dx.raw))
            self.people = pd.DataFrame(dict(uid=uids, t_dx=self.t_dx.raw, t_art1=self.t_art1.raw, t_seen=self.t_seen.raw, band_dx=self.band_dx.raw,
                                            sym_dx=self.sym_dx.raw, female=self.fem.raw))
            self.people = self.people[np.isfinite(self.people.t_dx)]
            return

    return CascadeTrack


def run_one(args):
    model, pid, seed = args
    out = STORE / f'{model}_p{pid}_s{seed}.pkl'
    if out.exists():
        return model, pid, seed, 0.0, ''
    try:
        patch()
        from common import swaps
        path, slots, pids, seeds = RUNS[model]
        cfg = dict(pairs={model: [pid]}, seeds=1, stop=STOP, models={model: path})
        cell = dict(swaps.cells(cfg)[0], seed=seed, cell=f'p{pid}_s{seed}')
        sim = swaps.build({s: model for s in slots}, cell, cfg)
        sim.pars['analyzers'] = list(sim.pars['analyzers']) + [make_track()()]
        T = time.time()
        sim.run()
        tr = sim.analyzers.cascadetrack
        res = dict(acc=tr.acc, people=tr.people, stops=tr.stops, restarts=tr.restarts, dt=tr.t.dt_year)
        STORE.mkdir(parents=True, exist_ok=True)
        out.write_bytes(pickle.dumps(res))
        return model, pid, seed, time.time() - T, ''
    except Exception as e:
        import traceback
        return model, pid, seed, 0.0, traceback.format_exc()


def runs(cores):
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(m, p, 100*i + s) for m, (_, _, pids, seeds) in RUNS.items() for i, p in enumerate(pids) for s in range(1, seeds + 1)]
    with ProcessPoolExecutor(cores) as ex:
        for r in ex.map(run_one, jobs):
            print(*r[:4], r[4][-2000:], flush=True)


def km(t, event, horizon):
    """ Kaplan-Meier: the share with the event by each horizon (years) """
    order = np.argsort(t)
    t, event = t[order], event[order]
    s, n, out, j = 1.0, len(t), {}, 0
    times = np.unique(t[event])
    surv = []
    at_risk = len(t)
    for x in times:
        d = ((t == x) & event).sum()
        at_risk = (t >= x).sum()
        s *= 1 - d/at_risk
        surv.append((x, s))
    surv = np.array(surv) if surv else np.zeros((0, 2))
    def S(h):
        k = np.searchsorted(surv[:, 0], h, side='right') - 1 if len(surv) else -1
        return 1.0 if k < 0 else surv[k, 1]
    res = {h: 1 - S(h) for h in horizon}
    res['curve'] = [1 - S(h) for h in GRID]
    med = surv[surv[:, 1] <= 0.5, 0]
    res['median'] = med[0] if len(med) else np.nan
    return res


GRID = np.round(np.arange(0, 10.001, 1/12), 4) # Years, for the cumulative curves (curves.csv)
PERIODS = [(2005, 2010), (2010, 2015), (2015, 2020), (2020, 2025)]


def summary():
    rows, kms, curves = [], [], []
    for model in RUNS:
        files = sorted(STORE.glob(f'{model}_*.pkl'))
        if not files:
            continue
        rs = [pickle.loads(f.read_bytes()) for f in files]
        A = {k: sum(r['acc'][k] for r in rs) for k in rs[0]['acc']}
        for a, b in PERIODS + [(2005, 2025)]:
            sl = slice(a - Y0, b - Y0)
            g = {k: v[sl].sum(0) for k, v in A.items()} # by sex (0 male, 1 female)
            t = {k: v.sum() for k, v in g.items()}
            rows.append(dict(model=model, period=f'{a}-{b - 1}', runs=len(rs),
                             dx_rate_m=g['n_dx'][0]/g['py_undx'][0], dx_rate_f=g['n_dx'][1]/g['py_undx'][1], dx_rate=t['n_dx']/t['py_undx'],
                             dx_low_cd4=t['n_dx_low']/t['n_dx'], dx_symptom=t['n_dx_sym']/t['n_dx'],
                             supp_6_12m=t['py_win_sup']/t['py_win'] if t['py_win'] else np.nan, supp_on_art=t['py_supp']/t['py_on'],
                             stop_rate=t['n_stop']/t['py_on'], stop_rate_m=g['n_stop'][0]/g['py_on'][0], stop_rate_f=g['n_stop'][1]/g['py_on'][1],
                             restart_rate=t['n_restart']/t['py_off'] if t['py_off'] else np.nan,
                             py_undx=t['py_undx'], py_on=t['py_on'], py_off=t['py_off']))
        # Time from diagnosis to ART, and from an interruption to a restart (Kaplan-Meier, per run then pooled)
        ppl = pd.concat([r['people'].assign(run=i) for i, r in enumerate(rs)])
        ppl = ppl[ppl.t_dx < STOP]
        end = np.minimum(ppl.t_seen, STOP - 1e-9)
        ev = np.isfinite(ppl.t_art1).to_numpy()
        dur = np.where(ev, ppl.t_art1 - ppl.t_dx, end - ppl.t_dx)
        for a, b in PERIODS + [(2005, 2025)]:
            m = ((ppl.t_dx >= a) & (ppl.t_dx < b)).to_numpy()
            for sex in ['all', 'm', 'f']:
                ms = m & (True if sex == 'all' else (ppl.female.to_numpy() == (sex == 'f')))
                k = km(dur[ms], ev[ms], [0.25, 1, 5])
                curves += [dict(model=model, what='dx_to_art', period=f'{a}-{b - 1}', sex=sex, years=g_, share=c_) for g_, c_ in zip(GRID, k['curve'])] if sex == 'all' else []
                kms.append(dict(model=model, what='dx_to_art', period=f'{a}-{b - 1}', sex=sex, n=int(ms.sum()), same_step=float(np.mean(dur[ms][ev[ms]] < 1e-6)) if ev[ms].any() else np.nan,
                                by_3m=k[0.25], by_1y=k[1], by_5y=k[5], median_y=k['median']))
        # Interruptions: each stop to the next start by the same person (censored at the person's last step)
        ep = []
        for i, r in enumerate(rs):
            restarts = pd.DataFrame(r['restarts'], columns=['uid', 't']).sort_values('t')
            seen = r['people'].set_index('uid').t_seen
            last = {}
            for uid, tt in r['restarts']:
                last.setdefault(uid, []).append(tt)
            for uid, ts in r['stops']:
                nxt = [x for x in last.get(uid, []) if x > ts]
                tseen = seen.get(uid, np.nan) if uid in seen.index else np.nan
                ep.append((i, ts, min(nxt) if nxt else np.nan, tseen))
        ep = pd.DataFrame(ep, columns=['run', 't_stop', 't_restart', 't_seen'])
        if len(ep):
            evr = np.isfinite(ep.t_restart).to_numpy()
            endr = np.where(np.isfinite(ep.t_seen), np.minimum(ep.t_seen, STOP - 1e-9), STOP - 1e-9)
            durr = np.where(evr, ep.t_restart - ep.t_stop, endr - ep.t_stop)
            for a, b in PERIODS + [(2005, 2025)]:
                m = ((ep.t_stop >= a) & (ep.t_stop < b)).to_numpy()
                if m.sum():
                    k = km(durr[m], evr[m], [0.25, 1, 5])
                    curves += [dict(model=model, what='stop_to_restart', period=f'{a}-{b - 1}', sex='all', years=g_, share=c_) for g_, c_ in zip(GRID, k['curve'])]
                    kms.append(dict(model=model, what='stop_to_restart', period=f'{a}-{b - 1}', sex='all', n=int(m.sum()), same_step=np.nan,
                                    by_3m=k[0.25], by_1y=k[1], by_5y=k[5], median_y=k['median']))
    rows, kms = pd.DataFrame(rows), pd.DataFrame(kms)
    rows.round(4).to_csv(HERE / 'measured.csv', index=False)
    kms.round(4).to_csv(HERE / 'km.csv', index=False)
    pd.DataFrame(curves).round(4).to_csv(HERE / 'curves.csv', index=False)
    with pd.option_context('display.width', 250, 'display.max_columns', 30):
        print(rows.round(3).to_string())
        print(kms.round(3).to_string())


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'summary'
    if what == 'runs':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
    elif what == 'one': # A quick check: one model, short
        STOP = int(sys.argv[3]) if len(sys.argv) > 3 else 2008
        print(run_one((sys.argv[2], RUNS[sys.argv[2]][2][0], 1)))
    else:
        summary()

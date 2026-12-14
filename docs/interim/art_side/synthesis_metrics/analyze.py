"""Cascade metrics from run_metrics.py outputs. Pools runs in a set (sums of events and PY; KM on pooled episodes)."""
from pathlib import Path
ROOT = Path(__file__).resolve().parents[4] # the repo
OUT = ROOT / 'raw_results' / 'art_side_synthesis' # per-run metrics (not committed)
import sys, glob, pickle
import numpy as np, pandas as pd
sys.path.insert(0, str(ROOT / 'models/synthesis/v4'))
import synth_outputs as so

PER = [(2005, 2010), (2010, 2015), (2015, 2020), (2020, 2025)]
LAB = ['2005-09', '2010-14', '2015-19', '2020-24']

def km(dur, event, ts):
    """KM: P(event by t) for t in ts; dur in quarters, event bool"""
    dur, event = np.asarray(dur, float), np.asarray(event, bool)
    times = np.unique(dur[event]); s = 1.0; S = {}
    for t in times:
        n = (dur >= t).sum(); d = ((dur == t) & event).sum(); s *= 1 - d/n; S[t] = s
    surv = lambda t: min([1.0] + [v for k, v in S.items() if k <= t])
    q = lambda p: next((k for k, v in S.items() if 1 - v >= p), np.inf)
    return [1 - surv(t) for t in ts], [q(0.25), q(0.5), q(0.75)]

def metrics(runs):
    out = {}
    yrs = runs[0]['years']; tend = int(np.argmin(abs(yrs - 2024.75)))
    pidx = lambda ti, a, b: (yrs[ti.astype(int)] >= a) & (yrs[ti.astype(int)] < b)
    for (a, b), lab in zip(PER, LAB):
        o = {}; m = (yrs >= a) & (yrs < b)
        dx = sum(r['dx_by'][m].sum(0) for r in runs); py = sum(r['py_undx'][m].sum(0) for r in runs)
        te = sum(r['tests_undx'][m].sum(0) for r in runs)
        o['dx/PY undx M'], o['dx/PY undx F'] = dx/py
        o['tests/PY undx M'], o['tests/PY undx F'] = te/py
        src = np.concatenate([r['dx_src'][np.isfinite(r['ti_diag']) & (r['ti_diag'] >= 0)][pidx(r['ti_diag'][np.isfinite(r['ti_diag']) & (r['ti_diag'] >= 0)], a, b)] for r in runs])
        o['n dx'] = len(src)
        o['% dx HIV-symptom (WHO4/TB/WHO3)'] = 100*np.mean(src == 447)
        o['% dx non-HIV symptom'] = 100*np.mean(src == 406)
        o['% dx ANC/postpartum'] = 100*np.mean(np.isin(src, [618, 622]))
        o['% dx general'] = 100*np.mean(np.isin(src, [435, 439]))
        o['% dx VMMC/SW/self'] = 100*np.mean(np.isin(src, [574, 431, 424]))
        # Dx -> ART (first start), KM, censored at death or 2024.75
        dur, ev = [], []
        for r in runs:
            td, ta, la = r['ti_diag'], r['ti_art'], r['last_alive'][:len(r['ti_diag'])]
            k = np.isfinite(td) & (td >= 0); k[k] = pidx(td[k], a, b)
            end = np.minimum(la[k], tend)
            started = np.isfinite(ta[k]) & (ta[k] <= tend)
            dur.append(np.where(started, ta[k] - td[k], end - td[k])); ev.append(started)
        dur, ev = np.concatenate(dur), np.concatenate(ev)
        (p0, p1, p5), (q1, q2, q3) = km(dur, ev, [0, 4, 20])
        o['dx->ART: % same quarter'] = 100*p0
        o['dx->ART median, IQR (y)'] = f'{q2/4:.2f} ({q1/4:.2f}-{q3/4:.2f})'
        o['% not on ART by 1y'] = 100*(1 - p1); o['% not on ART by 5y'] = 100*(1 - p5)
        # Suppression after first start
        for lag in (6, 12):
            v = np.concatenate([r[f'vl{lag}'][np.isfinite(r['ti_art'][:r['tracker_N']])][pidx(r['ti_art'][:r['tracker_N']][np.isfinite(r['ti_art'][:r['tracker_N']])], a, b)] for r in runs])
            on = np.concatenate([r[f'on{lag}'][np.isfinite(r['ti_art'][:r['tracker_N']])][pidx(r['ti_art'][:r['tracker_N']][np.isfinite(r['ti_art'][:r['tracker_N']])], a, b)] for r in runs])
            alive = np.isfinite(v)
            o[f'% VL<1000 at {lag}m (alive, on ART)'] = 100*np.mean(v[alive & on] < 3)
            o[f'% VL<1000 at {lag}m (all alive starters)'] = 100*np.mean(v[alive] < 3)
        # Interruptions per PY on ART
        ni = sum(pidx(r['interruptions'][:, 1], a, b).sum() for r in runs if len(r['interruptions']))
        o['interruptions/PY on ART'] = ni/sum(r['py_onart'][m].sum() for r in runs)
        # Restart after interruption, KM, censored at death or 2024.75
        dur, ev = [], []
        for r in runs:
            I, R = r['interruptions'], r['restarts']
            if not len(I): continue
            I = I[pidx(I[:, 1], a, b)]
            for u, t in I:
                nxt = R[(R[:, 0] == u) & (R[:, 1] > t), 1] if len(R) else []
                if len(nxt) and nxt.min() <= tend: dur.append(nxt.min() - t); ev.append(True)
                else: dur.append(min(r['last_alive'][u], tend) - t); ev.append(False)
        (p1, p5), (_, q2, _) = km(dur, ev, [4, 20])
        o['% restart within 1y'], o['% restart within 5y'] = 100*p1, 100*p5
        o['restart median (y)'] = q2/4
        out[lab] = o
    return pd.DataFrame(out)

def load(pat):
    runs = []
    for f in sorted(glob.glob(pat)):
        r = pickle.load(open(f, 'rb')); r['tracker_N'] = len(r['vl6']); runs.append(r)
    return runs

if __name__ == '__main__':
    pd.set_option('display.width', 200); pd.set_option('display.max_colwidth', 30)
    d25 = load(f'{OUT}/d25_s*.pkl')
    allr = load(f'{OUT}/d*_s1.pkl')
    acc = [r for r in allr if so.passes(r['outputs'])['all']]
    print('draw 25 seeds:', [r['seed'] for r in d25])
    print('accepted draws (seed 1):', [r['draw'] for r in acc], f'{len(acc)}/{len(allr)}')
    for name, runs in (('draw 25 x 8 seeds', d25), ('accepted draws', acc), ('all 200 draws', [r for r in allr])):
        print(f'\n== {name} ==')
        print(metrics(runs).round(3).to_string())

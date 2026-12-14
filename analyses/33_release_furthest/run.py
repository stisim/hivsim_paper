"""
Analysis 33: (a) EMOD′ and Optima′ on released Starsim 4.0.1 / STIsim 2.0.0 against analysis 32's own runs (old pin);
(b) the furthest hybrid both ways (C+H, which carries the other model's infectiousness on ART), with own, C and H.
See README.md. Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python (no PYTHONPATH).

    python run.py artinf          # the ART multipliers held by each direction's C+H at the start
    python run.py runs [CORES]    # analysis 27's four arms both ways, 48 cells each, store raw_results/swaps_a33
    python run.py check           # (a): outputs/release.csv, release.txt
    python run.py comp [CORES]    # the same at analysis 29's fitted knobs (compensated)
    python run.py tables [comp]   # (b): outputs/cells.csv, steps.csv, closure.csv, report.txt
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import time
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from common import swaps # noqa: E402

spec = importlib.util.spec_from_file_location('tables27', REPO / 'analyses' / '27_h_swap' / 'tables.py')
t27 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t27) # Analysis 27's tables; t27.run is analysis 27's run.py (its configs)
t27.COUNTS = t27.COUNTS + ['on_art_n', 'hiv_deaths'] # Printed in thousands too (t27.fmt, t27.level)

STORE = REPO / 'raw_results' / 'swaps_a33'
A32 = Path(__file__).resolve().parents[2] / 'raw_results/swaps_a32' # Analysis 32's runs, old pin (main checkout)
OUT = HERE / 'outputs'
FITS = REPO / 'analyses' / '29_h_refit' / 'outputs' / 'fits.json' # Analysis 29's knob fits (old pin)
DIRECTIONS = ['emod', 'optima']
YEARS = t27.YEARS
Q = ['new_infections', 'sexual', 'plhiv', 'on_art_n', 'hiv_deaths'] + t27.SHARES
LABEL = dict(emod='into EMOD′ (Optima\'s C and H)', optima='into Optima′ (EMOD\'s C and H)')


def config(direction, calibration='uncalibrated'):
    """ Analysis 27's config for a direction (own, C, H, CH), without burn-ins saved; compensated: at analysis 29's fitted knobs """
    c = dict(t27.run.config(direction), burnin=False)
    if calibration == 'compensated':
        import json
        from common.swaps import refit
        c = refit.compensated(c, pd.DataFrame(json.loads(FITS.read_text())))
    return c


def scale(direction):
    return 100 if direction == 'emod' else t27.optima_scale()


def artinf():
    """ The multipliers on sexual infectiousness on ART that each direction's C+H holds at the start, against each own model's """
    lines = []
    for d in DIRECTIONS:
        c = config(d)
        for arm in ('own', 'CH'):
            sim = swaps.build(c['hybrids'][c['arms'].index(arm)], swaps.cells(c)[0], dict(c, stop=1991))
            sim.init()
            h = sim.diseases.hiv
            hosts = [getattr(i, 'host', None) for i in sim.interventions.values()]
            host = next((x for x in hosts if x is not None and hasattr(x, 'tables')), None)
            what = f'H {type(h).__name__}; host {type(next((x for x in hosts if x is not None), None)).__name__}; '
            if hasattr(h, 'txfactor'):
                what += f'OptimaH.txfactor (untreated, svl, usvl) {list(np.round(h.txfactor, 4))}'
            if host is not None:
                what += 'host ART tables (arm, sex): multiplier, days to suppression ' + '; '.join(f'{k}: {v["ART_Multiplier_On_Transmission_Prob_Per_Act"]}, {v["Days_To_Achieve_Viral_Suppression"]}' for k, v in sorted(host.tables.items()))
            lines.append(f'{LABEL[d]}, {arm}: {what}')
    OUT.mkdir(exist_ok=True)
    (OUT / 'artinf.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


def runs(cores, calibration='uncalibrated'):
    import starsim, stisim
    print(starsim.__version__, starsim.__file__, stisim.__version__, stisim.__file__, flush=True)
    for d in DIRECTIONS:
        T = time.time()
        rows = swaps.runner.run(config(d, calibration), out=STORE, cores=cores)
        print(d, len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)


def load(direction, calibration='uncalibrated'):
    """ This analysis's runs of a direction: t27.quantities per arm, cell and year """
    cfg = config(direction, calibration)
    df = swaps.runner.load(cfg, out=STORE)
    names = {swaps.name(h): a for h, a in zip(cfg['hybrids'], cfg['arms'])}
    df['arm'] = df.name.map(names)
    rows = []
    for (arm, cell), d in df.groupby(['arm', 'cell']):
        q = t27.quantities(d.drop(columns=['arm', 'cell', 'name', 'hybrid']), scale(direction))
        q['arm'], q['cell'] = arm, cell
        rows.append(q.reset_index())
    return pd.concat(rows, ignore_index=True).assign(direction=direction)


def cells_of(calibration='uncalibrated'):
    c = pd.concat([load(d, calibration) for d in DIRECTIONS], ignore_index=True)
    took = c[c.year == 2020].set_index(['direction', 'arm', 'cell']).prev.ge(t27.TAKEOFF).rename('took_off')
    return c.join(took, on=['direction', 'arm', 'cell'])


# %% (a) Release check

def old_own(direction):
    """ Analysis 32's own runs of a direction (old pin), by cell: t27.quantities """
    man = pd.read_csv(A32 / 'manifest.csv')
    own = swaps.name(config(direction)['hybrids'][0])
    hid, = man[man.name == own].hybrid.unique()
    rows = []
    for f in sorted((A32 / hid).glob('*.csv.gz')):
        q = t27.quantities(pd.read_csv(f), scale(direction))
        q['cell'] = f.name.split('.')[0]
        rows.append(q.reset_index())
    pins = man[man.hybrid == hid][['commit', 'starsim', 'stisim']].drop_duplicates().to_dict('records')
    return pd.concat(rows, ignore_index=True), hid, pins


def check():
    cells = cells_of()
    man = pd.read_csv(STORE / 'manifest.csv')
    rows, lines = [], []
    for d in DIRECTIONS:
        old, hid, pins = old_own(d)
        new = cells[(cells.direction == d) & (cells.arm == 'own')]
        newpins = man[(man.name == swaps.name(config(d)['hybrids'][0])) & (man.beta == 1) & (man.art_uptake == 1)][['commit', 'starsim', 'stisim']].drop_duplicates().to_dict('records')
        lines.append(f'{d}: old {hid} {pins}; new {newpins}')
        for y in YEARS:
            a = old[old.year == y].set_index('cell')
            b = new[new.year == y].set_index('cell').reindex(a.index)
            for q in Q:
                x = (b[q] - a[q]).to_numpy(float)
                rows.append(dict(model=d, year=y, q=q, old=a[q].mean(), new=b[q].mean(), d=x.mean(), se=x.std(ddof=1)/np.sqrt(len(x)),
                                 sd_runs=a[q].std(ddof=1), n=len(x), identical=int((x == 0).sum())))
        # Every year 2000-2024: paired z per output, and the first year any cell differs
        a = old.set_index(['cell', 'year'])
        b = new.set_index(['cell', 'year']).reindex(a.index)
        diff = (b[Q] - a[Q]).reset_index()
        diff = diff[diff.year.between(1980, 2024)]
        first = diff[(diff[Q].fillna(0) != 0).any(axis=1)].year.min()
        by = diff[diff.year >= 2000].groupby('year')[Q].agg(lambda x: x.mean()/(x.std(ddof=1)/np.sqrt(len(x))) if x.std() > 0 else 0.0)
        rel = (diff[diff.year >= 2000].groupby('year')[Q].mean()/old[old.year >= 2000].groupby('year')[Q].mean().abs())
        lines.append(f'  first year any cell differs: {first}; 2000-2024, per output: years with |z| > 2 (of 25), mean z, mean relative difference:')
        lines += [f'    {q:16s} {int((by[q].abs() > 2).sum()):2d}  {by[q].mean():+.2f}  {rel[q].mean():+.4f}' for q in Q]
        by.assign(model=d).to_csv(OUT / f'release_z_by_year_{d}.csv')
    g = pd.DataFrame(rows)
    g['z'] = g.d/g.se.replace(0, np.nan)
    g['rel'] = g.d/g.old.abs().replace(0, np.nan)
    g['d_over_sd'] = g.d/g.sd_runs
    g['flag'] = (g.z.abs() > 2) & (g.rel.abs() > 0.01)
    OUT.mkdir(exist_ok=True)
    g.round(5).to_csv(OUT / 'release.csv', index=False)
    lines.append(f'Own arms, new env − analysis 32 (old pin), paired by cell; flagged (|z| > 2 and > 1%): {int(g.flag.sum())} of {len(g)}')
    lines.append(f'max |z| {g.z.abs().max():.2f}; max |relative difference| {g.rel.abs().max():.4f}; identical cell-values: {g.identical.sum()} of {g.n.sum()}')
    pd.set_option('display.width', 220)
    lines.append(g.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    (OUT / 'release.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


# %% (b) The furthest hybrid

def closure(cells):
    """ Per direction, year and quantity: the gap (other model's own − this model's own), C+H − own (paired), its share
    of the gap, and what remains (other model's own − C+H, Welch) """
    rows = []
    for d in DIRECTIONS:
        other = 'optima' if d == 'emod' else 'emod'
        for y in YEARS:
            w = cells[(cells.direction == d) & (cells.year == y)].pivot_table(index='cell', columns='arm', values=Q, aggfunc='first')
            o = cells[(cells.direction == other) & (cells.arm == 'own') & (cells.year == y)]
            for q in Q:
                gap, gse = t27.welch(o[q], w[q]['own'])[:2]
                m, lo, hi, n = t27.ci(w[q]['CH'] - w[q]['own'])
                rem, rse, _, _, _, _ = t27.welch(o[q], w[q]['CH'])
                rows.append(dict(direction=d, year=y, quantity=q, own=w[q]['own'].mean(), other_own=o[q].mean(), CH=w[q]['CH'].mean(),
                                 gap=gap, gap_lo=gap - 1.96*gse, gap_hi=gap + 1.96*gse, delta=m, lo=lo, hi=hi, n=n,
                                 share=m/gap, share_lo=min(lo/gap, hi/gap), share_hi=max(lo/gap, hi/gap),
                                 remains=rem, rem_lo=rem - 1.96*rse, rem_hi=rem + 1.96*rse))
    return pd.DataFrame(rows)


def one(calibration):
    """ Cells, steps (analysis 27's), closure and the report's lines for one calibration """
    cells = cells_of(calibration).assign(calibration=calibration)
    gap = {}
    for y in YEARS:
        for q in t27.Q:
            gap[(y, q)] = cells[(cells.direction == 'optima') & (cells.arm == 'own') & (cells.year == y)][q].mean() - cells[(cells.direction == 'emod') & (cells.arm == 'own') & (cells.year == y)][q].mean()
    st = t27.steps(cells, gap, False).assign(calibration=calibration)
    cl = closure(cells).assign(calibration=calibration)
    lines = [f'=== {calibration} ===', '']
    tk = cells[cells.year == 2020].groupby(['direction', 'arm']).took_off.agg(['sum', 'size'])
    lines += ['Take-off (prevalence ≥ 0.5% at the end of 2020), cells:', tk.to_string(), '']
    lines += ['Levels (means over cells)', cells[cells.year.isin(YEARS)].groupby(['year', 'direction', 'arm'])[Q].mean().round(1).to_string(), '']
    for d in DIRECTIONS:
        for y in YEARS:
            x = cl[(cl.direction == d) & (cl.year == y)].set_index('quantity')
            lines.append(f'{LABEL[d]}, {y}: gap = other own − own (95%); C+H − own paired (95%); share of the gap closed (95%, gap fixed); what remains = other own − C+H (95%)')
            for q in Q:
                r = x.loc[q]
                lines.append(f'  {q:16s} own {t27.level(r.own, q):>8s}  other {t27.level(r.other_own, q):>8s}  C+H {t27.level(r.CH, q):>8s}  gap {t27.fmt(r.gap, r.gap_lo, r.gap_hi, q):>26s}'
                             f'  Δ {t27.fmt(r.delta, r.lo, r.hi, q):>26s}  share {r.share:5.2f} ({r.share_lo:5.2f}, {r.share_hi:5.2f})  remains {t27.fmt(r.remains, r.rem_lo, r.rem_hi, q):>26s}')
            lines.append('')
    for y in YEARS:
        for d in DIRECTIONS:
            x = st[(st.direction == d) & (st.year == y)]
            lines.append(f'{LABEL[d]}, {y}: steps as analysis 27, paired Δ (95% CI); share of the gap')
            for s in list(t27.STEPS) + ['interaction', 'Shapley C', 'Shapley H']:
                r = x[x.step == s].set_index('quantity')
                lines.append(f'  {s:14s}' + ''.join(f'{t27.fmt(r.delta[k], r.lo[k], r.hi[k], k):>30s}' for k in ['new_infections'] + t27.SHARES))
                lines.append(f'  {"":14s}' + ''.join(f'{r.share_of_gap[k]:>30.2f}' for k in ['new_infections'] + t27.SHARES))
            lines.append('')
    return cells, st, cl, lines


def tables(calibrations=('uncalibrated',)):
    res = [one(c) for c in calibrations]
    OUT.mkdir(exist_ok=True)
    cells = pd.concat([r[0] for r in res], ignore_index=True)
    cells[cells.year.isin(YEARS)].to_csv(OUT / 'cells.csv', index=False)
    pd.concat([r[1] for r in res], ignore_index=True).to_csv(OUT / 'steps.csv', index=False)
    pd.concat([r[2] for r in res], ignore_index=True).to_csv(OUT / 'closure.csv', index=False)
    lines = ['Analysis 33 (b): the furthest hybrid (C+H) both ways, on Starsim 4.0.1 / STIsim 2.0.0', ''] + [l for r in res for l in r[3]]
    (OUT / 'report.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'artinf':
        artinf()
    elif cmd == 'runs':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 48)
    elif cmd == 'comp':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 48, 'compensated')
    elif cmd == 'check':
        check()
    elif cmd == 'tables':
        tables(('uncalibrated', 'compensated') if 'comp' in sys.argv[2:] else ('uncalibrated',))

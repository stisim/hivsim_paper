"""
Analysis 39: step 3 of the network swap, EMOD′'s actual network in Optima′ (N=emod on Optima′'s D); see README.md.
Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python (no PYTHONPATH).

    python run.py smoke ARM STOP       # one arm in cell p0_s1
    python run.py check_off CORES      # off: own and N (analysis 36) in cell p0_s1 reproduce analysis 36's stored runs
    python run.py stats CORES          # realised partnership statistics: EMOD′'s network on Optima′ against EMOD′'s own
    python run.py runs CORES [SEEDS]   # N3 and CHN3 on level 2, paired by cell: raw_results/swaps_a39
    python run.py refit CORES          # each arm's knobs (beta, art_uptake) refitted by pair: outputs/fits.json
    python run.py comp CORES           # the arms at their fitted knobs (compensated)
    python run.py tables               # outputs/cells.csv (with analysis 36's arms), closure.csv, increment.csv, shapley.csv, report.txt
"""
import os
for k in ('NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'RAYON_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import sys
import time
import json
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
OUT = HERE / 'outputs'
RAW = REPO.parent.parent.parent / 'raw_results' if '.claude' in REPO.parts else REPO / 'raw_results' # A worktree writes to the main checkout's raw_results
STORE = RAW / 'swaps_a39'
A36 = REPO / 'analyses' / '36_network_swap'
A36_STORE, A36_MIX = RAW / 'swaps_a36', RAW / 'a36_mixing' # Analysis 36's runs (its own and N arms, uncalibrated, for check_off; EMOD′'s own runs)
A36_OFF = dict(own='889ce983a70d', N='895280418c2e') # Analysis 36's stored hybrids (uncalibrated, to 2025)
PIDS, SEEDS, END = [0, 25, 50], 16, 2025 # Analysis 36's cells
MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py')


def cells(seeds=SEEDS):
    from common import swaps
    return swaps.cells(dict(pairs={'emod': PIDS}, seeds=seeds))


# %% The arms

BASE = dict(D='optima', N='optima', S='optima', T='optima', H='optima', C='optima', network=True) # Analysis 36's
ARMS = dict(N3=dict(N='emod'), CHN3=dict(N='emod', C='emod', H='emod'))
A36_ARMS = dict(own={}, N=dict(mixing='emod'), CH=dict(C='emod', H='emod'), CHN=dict(C='emod', H='emod', mixing='emod'))
LABEL = dict(own='Optima′ (level 2)', N='N: EMOD′\'s mixing (step 2)', N3='N3: EMOD′\'s network (step 3)', CH='C+H', CHN='C+H+N', CHN3='C+H+N3', emod='EMOD′')


def config(seeds=SEEDS, arms=ARMS):
    """ The runner's config: Optima′ on level 2 with EMOD′'s network (N=emod), with or without EMOD′'s C and H; analysis 36's cells """
    return dict(hybrids=[dict(BASE, **v) for v in arms.values()], arms=list(arms), pairs={'emod': PIDS}, seeds=seeds, stop=END, models=MODELS, burnin=False)


def smoke(arm, stop):
    from common import swaps
    from common.outputs import yearly
    arms = dict(ARMS, **A36_ARMS)
    c = config(arms=arms)
    T = time.time()
    sim = swaps.build(c['hybrids'][c['arms'].index(arm)], swaps.cells(c)[0], dict(c, stop=stop)).run()
    y = yearly(sim.analyzers.outputs)
    print(y[['year', 'pop', 'plhiv', 'new_infections', 'tx_n', 'tx_undiagnosed', 'tx_diagnosed_naive']].to_string())
    print(arm, type(sim.networks[0]).__name__, len(sim.networks[0]), f'{time.time() - T:.0f} s')


def off_one(arm, cell='p0_s1'):
    from common import swaps
    from common.outputs import yearly
    c = config(arms=A36_ARMS)
    sim = swaps.build(c['hybrids'][c['arms'].index(arm)], next(x for x in swaps.cells(c) if x['cell'] == cell), c).run()
    return arm, yearly(sim.analyzers.outputs).reset_index(drop=True)


def check_off(cores=2, cell='p0_s1'):
    """ With this code, analysis 36's own and N arms in a cell (built by the runner, as analysis 36 did) equal its stored runs: outputs/off_check.txt """
    import multiprocessing
    L = []
    with multiprocessing.get_context('forkserver').Pool(cores) as pool:
        for arm, a in pool.starmap(off_one, [(a, cell) for a in A36_OFF]):
            b = pd.read_csv(A36_STORE / A36_OFF[arm] / f'{cell}.csv.gz')
            same = a.shape == b.shape and np.array_equal(a.to_numpy(float), b.to_numpy(float), equal_nan=True)
            L.append(f'Analysis 36\'s {arm} ({LABEL[arm]}), cell {cell}, rebuilt with this code against its stored run ({A36_OFF[arm]}): {"identical" if same else "DIFFERENT"} ({a.shape[0]} years × {a.shape[1]} columns)')
    OUT.mkdir(exist_ok=True)
    (OUT / 'off_check.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


# %% Realised partnership statistics

WINDOWS = [(1995, 2005), (2010, 2020)]
STATS_SEEDS = 4
PSTATS = RAW / 'a39_partner_stats.csv.gz' # Per run, group and type (not committed)


def stats_one(job):
    """ One run with the partnership statistics (network_stats.PartnerStats) in each window: EMOD′'s own (its network
    without HIV, which changes no partnership rule), or N3 (EMOD′'s network on Optima′, the whole hybrid, uncalibrated) """
    which, pid, seed = job
    from common import swaps
    ec = swaps.runner.load_model('emod', MODELS['emod'])
    import network_stats as ns
    an = [ns.PartnerStats(a, b, name=f'stats_{a}') for a, b in WINDOWS]
    stop = WINDOWS[-1][1]
    if which == 'emod':
        sim = ec.make_sim(ec.pars(pid), seed=seed, stop=stop, hiv=False, cascade=None, analyzers=an)
    else:
        c = config(arms=dict(N3=ARMS['N3']))
        cell = next(x for x in swaps.cells(c) if x['pids']['emod'] == pid and x['seed'] % 100 == seed)
        sim = swaps.build(c['hybrids'][0], cell, dict(c, stop=stop), outputs=False)
        sim.pars.analyzers = list(sim.pars.analyzers or []) + an
    sim.run()
    return pd.concat([a.table().assign(window=f'{w[0]}-{w[1]}') for a, w in zip(sim.analyzers.values(), WINDOWS)]).assign(model=which, set=pid, seed=seed)


def stats(cores):
    """ The statistics, EMOD′'s own and N3, sets × STATS_SEEDS seeds: outputs/partner_stats.csv, partner_checks.txt """
    import multiprocessing
    jobs = [(w, p, s) for w in ('emod', 'N3') for p in PIDS for s in range(1, STATS_SEEDS + 1)]
    with multiprocessing.get_context('forkserver').Pool(cores) as pool:
        df = pd.concat(pool.map(stats_one, jobs), ignore_index=True)
    OUT.mkdir(exist_ok=True)
    df.to_csv(PSTATS, index=False, float_format='%.6g')
    stats_report(df)


def stats_report(df=None):
    sys.path.insert(0, str(REPO / 'models' / 'emod' / 'v4'))
    import network_stats as ns
    df = pd.read_csv(PSTATS) if df is None else df
    L = ['Realised partnership statistics, EMOD′\'s network on Optima′\'s people (N3, uncalibrated) against EMOD′\'s own (network without HIV), adults 15-49,',
         f'EMOD′ sets {PIDS} × {STATS_SEEDS} seeds each; ratio N3 / EMOD′ own of each rate, conditioned on sex, age band and Risk (LOW, MEDIUM, HIGH),',
         'then combined over groups with EMOD′ own\'s person-years (so the population\'s composition, Optima′\'s, does not enter), and unconditioned (each model\'s own population).', '']
    rates = ['per_person', 'new_per_py', 'acts_per_rel_year', 'condom_share', 'dur_years']
    for w in sorted(df.window.unique()):
        d = df[df.window == w]
        L.append(f'{w}:')
        e = ns.summary(d[d.model == 'emod'], ['sex', 'band', 'risk'])
        o = ns.summary(d[d.model == 'N3'], ['sex', 'band', 'risk'])
        j = e.join(o, lsuffix='_e', rsuffix='_o')
        L.append(f'  {"type":12s}' + ''.join(f'{r:>26s}' for r in rates))
        for t in ['TRANSITORY', 'INFORMAL', 'MARITAL', 'COMMERCIAL']:
            jt = j.xs(t, level='type')
            cells_ = []
            for r in rates:
                wgt = jt.py_e if r in ('per_person', 'new_per_py') else jt.new_e # Std population: EMOD′'s person-years (or its new partnerships, for per-partnership rates)
                ok = np.isfinite(jt[f'{r}_e']) & np.isfinite(jt[f'{r}_o']) & (wgt > 0)
                std = np.average(jt[f'{r}_o'][ok], weights=wgt[ok])/np.average(jt[f'{r}_e'][ok], weights=wgt[ok])
                cells_.append(f'{std:8.3f}')
            L.append(f'  {t:12s}' + ''.join(f'{c:>26s}' for c in cells_))
        for by, name in (([], 'all adults'), (['sex'], 'by sex'), (['risk'], 'by Risk')):
            se = ns.summary(d[d.model == 'emod'], by) if by else ns.summary(d[d.model == 'emod'].assign(all=0), ['all'])
            so = ns.summary(d[d.model == 'N3'], by) if by else ns.summary(d[d.model == 'N3'].assign(all=0), ['all'])
            L.append(f'  unconditioned, {name}: partnerships per person, EMOD′ own | N3 (by type T/I/M/C); share with 2+ at once')
            for idx in se.index:
                L.append(f'    {str(idx):28s} {se.loc[idx, "per_person"]:.3f} | {so.loc[idx, "per_person"]:.3f}   concurrent {se.loc[idx, "concurrent"]:.3f} | {so.loc[idx, "concurrent"]:.3f}')
        L.append('')
    (OUT / 'partner_checks.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def mixing_one(pid):
    """ N3 in a cell (seed 1, uncalibrated, to END) with analysis 36's mixing analyzer, its people labelled by their Optima population """
    from common import swaps
    c = config(arms=dict(N3=ARMS['N3']))
    cell = next(x for x in swaps.cells(c) if x['pids']['emod'] == pid and x['seed'] % 100 == 1)
    sim = swaps.build(c['hybrids'][0], cell, c, outputs=False)
    import measured_mixing as mm
    import poplabel as pl
    lab = pl.emod_label
    pl.emod_label = lambda s, uids=None: s.people.optima_pop.raw[s.people.auids if uids is None else uids] # Optima′'s people carry their population
    sim.pars.analyzers = [mm.Mixing()]
    sim.run()
    pl.emod_label = lab
    return pid, sim.analyzers.mixing.arrays()


def mixing3(cores=3):
    """ N3's realised mixing (acts per person-year by population, all partners and types, and condom share) against
    the step-2 table (EMOD′'s own mixing, analysis 36), 2005 and 2020: outputs/mixing_n3.txt """
    import multiprocessing
    sys.path.append(str(REPO / 'models' / 'optima' / 'v4'))
    import measured_mixing as mm
    import poplabel as pl
    with multiprocessing.get_context('forkserver').Pool(cores) as pool:
        res = dict(pool.map(mixing_one, PIDS))
    L = ['Acts per person-year by Optima population (all partners and types; condom share in brackets): EMOD′\'s own (the step-2 table, per set) | N3 (EMOD′\'s network on Optima′\'s people, seed 1, uncalibrated)', '']
    rows = []
    for y in (1995, 2005, 2020):
        L.append(f'{y}: {"population":10s}' + ''.join(f'{"set " + str(p):>36s}' for p in PIDS))
        for i, p in enumerate(pl.POPS):
            cells_ = []
            for pid in PIDS:
                t = mm.load(pid)
                t = t[(t.year == y) & (t.own == p)]
                z = res[pid]
                k = list(z['years']).index(y)
                a, c, py = z['acts'][k, i].sum(), z['condom_acts'][k, i].sum(), z['py'][k, i]
                sw = z['acts'][k, i, :2].sum() # With FSW or clients
                rows.append(dict(year=y, pop=p, set=pid, emod=t.acts.sum(), emod_cond=(t.acts*t.condoms).sum()/max(t.acts.sum(), 1e-300), n3=a/max(py, 1e-300), n3_cond=c/max(a, 1e-300),
                                 emod_sw=t[t.other.isin(['FSW', 'Clients'])].acts.sum(), n3_sw=sw/max(py, 1e-300)))
                r = rows[-1]
                cells_.append(f'{r["emod"]:7.1f} ({100*r["emod_cond"]:4.1f}%) | {r["n3"]:7.1f} ({100*r["n3_cond"]:4.1f}%)')
            if any(r['emod'] > 0 or r['n3'] > 0 for r in rows[-3:]):
                L.append(f'      {p:10s}' + ''.join(f'{c:>36s}' for c in cells_))
        L.append('')
    pd.DataFrame(rows).to_csv(OUT / 'mixing_n3.csv', index=False, float_format='%.5g')
    (OUT / 'mixing_n3.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


# %% Runs

FITS = OUT / 'fits.json'


def calibrated(calibration='uncalibrated', seeds=SEEDS):
    c = config(seeds)
    if calibration == 'compensated':
        from common.swaps import refit
        c = refit.compensated(c, pd.DataFrame(json.loads(FITS.read_text())))
    return c


def runs(cores, seeds=SEEDS, calibration='uncalibrated'):
    from common import swaps
    import starsim, stisim
    print(starsim.__version__, stisim.__version__, flush=True)
    T = time.time()
    rows = swaps.runner.run(calibrated(calibration, seeds), out=STORE, cores=cores)
    print(len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)


REFIT_BOUNDS, REFIT_STAGES = np.log(10), 5 # Wider than the refit's default (1/4-4, 3 stages): uncalibrated N3 needs beta beyond 4 (pilot: at 4, PLHIV in 2020 is about 0.8 of Optima′'s own and falling)


def refit_arms(cores):
    from common.swaps import refit
    T = time.time()
    refit.BOUNDS = REFIT_BOUNDS
    fits = refit.refit(config(), out=STORE, cores=cores, stages=REFIT_STAGES)
    OUT.mkdir(exist_ok=True)
    FITS.write_text(fits.drop(columns='history').to_json(orient='records', indent=1))
    print(fits.drop(columns='history').to_string(), f'\n{time.time() - T:.0f} s', flush=True)


# %% Tables

YEARS = [2020, 2024]
Q = ['new_infections', 'undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']
NAMES = dict(new_infections='new infections', undiagnosed='undiagnosed', diagnosed_naive='diagnosed never treated', on_art='on ART', interrupted='interrupted')
ALL = ['own', 'N', 'N3', 'CH', 'CHN', 'CHN3', 'emod']


def t27():
    import importlib.util
    spec = importlib.util.spec_from_file_location('tables27', REPO / 'analyses' / '27_h_swap' / 'tables.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cells_of(calibration='uncalibrated'):
    """ This analysis's arms per cell and year (t27.quantities), with analysis 36's (its outputs/cells.csv, same cells and seeds) """
    from common import swaps
    t = t27()
    cfg = calibrated(calibration)
    df = swaps.runner.load(cfg, out=STORE)
    rows = []
    if len(df):
        names = {swaps.name(h): a for h, a in zip(cfg['hybrids'], cfg['arms'])}
        df['arm'] = df.name.map(names)
        scale = t.optima_scale()
        for (arm, cell), d in df.groupby(['arm', 'cell']):
            q = t.quantities(d[[c for c in d.columns if c not in ('arm', 'cell', 'name', 'hybrid')]], scale)
            rows.append(q.reset_index().assign(arm=arm, cell=cell, calibration=calibration))
    a36 = pd.read_csv(A36 / 'outputs' / 'cells.csv')
    rows.append(a36[a36.calibration == calibration])
    c = pd.concat(rows, ignore_index=True)
    c = c[c.year.isin(YEARS)]
    complete = c.groupby('cell').arm.nunique() == len(ALL)
    return c[c.cell.isin(complete[complete].index)]


def tables():
    res = [one(c) for c in ('uncalibrated', 'compensated') if c == 'uncalibrated' or FITS.exists()]
    OUT.mkdir(exist_ok=True)
    for i, name in enumerate(['cells', 'closure', 'increment', 'shapley']):
        pd.concat([r[i] for r in res], ignore_index=True).to_csv(OUT / f'{name}.csv', index=False)
    L = [l for r in res for l in r[4]]
    (OUT / 'report.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def share_ci(m, lo, hi, gap):
    return m/gap, (min(lo, hi)/gap if gap > 0 else max(lo, hi)/gap), (max(lo, hi)/gap if gap > 0 else min(lo, hi)/gap)


def one(calibration):
    t = t27()
    cells = cells_of(calibration)
    n = cells.cell.nunique()
    clo, inc, shp = [], [], []
    L = [f'=== Analysis 39: EMOD′\'s network into Optima′ (step 3), with analysis 36\'s arms; {n} cells (EMOD′ sets {PIDS}), {calibration} ===', '',
         'Levels: mean (95% t interval) over cells; new infections and PLHIV in thousands, shares in % of sexual transmissions', '']
    for y in YEARS:
        L.append(f'{y}' + ''.join(f'{NAMES[q]:>26s}' for q in Q) + f'{"PLHIV":>26s}{"prevalence %":>14s}')
        for arm in ALL:
            d = cells[(cells.arm == arm) & (cells.year == y)]
            L.append(f'  {arm:6s}' + ''.join(f'{t.fmt(*t.ci(d[q])[:3], q).replace("+", ""):>26s}' for q in Q) + f'{t.fmt(*t.ci(d.plhiv)[:3], "plhiv").replace("+", ""):>26s}{100*d.prev.mean():14.2f}')
        L.append('')
    for y in YEARS:
        w = cells[cells.year == y].pivot_table(index='cell', columns='arm', values=Q, aggfunc='first')
        L.append(f'{y}: gap = EMOD′ − Optima′ own (Welch 95%); each arm − own, paired by cell (95%), share of the gap (gap fixed); remains = EMOD′ − arm (Welch 95%)')
        for q in Q:
            gap, gse = t.welch(w[q]['emod'], w[q]['own'])[:2]
            L.append(f'  {NAMES[q]:24s} own {t.level(w[q]["own"].mean(), q):>7s}  EMOD′ {t.level(w[q]["emod"].mean(), q):>7s}  gap {t.fmt(gap, gap - 1.96*gse, gap + 1.96*gse, q)}')
            for arm in ('N', 'N3', 'CH', 'CHN', 'CHN3'):
                m, lo, hi, k = t.ci(w[q][arm] - w[q]['own'])
                rem, rse = t.welch(w[q]['emod'], w[q][arm])[:2]
                s, slo, shi = share_ci(m, lo, hi, gap)
                clo.append(dict(year=y, quantity=q, arm=arm, own=w[q]['own'].mean(), arm_mean=w[q][arm].mean(), emod=w[q]['emod'].mean(), gap=gap, gap_lo=gap - 1.96*gse, gap_hi=gap + 1.96*gse,
                                delta=m, lo=lo, hi=hi, n=k, share=s, share_lo=slo, share_hi=shi, remains=rem, rem_lo=rem - 1.96*rse, rem_hi=rem + 1.96*rse))
                L.append(f'    {arm:5s} Δ {t.fmt(m, lo, hi, q):>26s}  share {s:6.2f} ({slo:5.2f}, {shi:5.2f})  remains {t.fmt(rem, rem - 1.96*rse, rem + 1.96*rse, q):>26s}')
            for a, b, label in (('N3', 'N', 'step 2 → 3 alone'), ('CHN3', 'CHN', 'step 2 → 3 with C+H')):
                m, lo, hi, k = t.ci(w[q][a] - w[q][b])
                s, slo, shi = share_ci(m, lo, hi, gap)
                inc.append(dict(year=y, quantity=q, step=label, arm=a, base=b, delta=m, lo=lo, hi=hi, n=k, share=s, share_lo=slo, share_hi=shi))
                L.append(f'    {label:20s} ({a} − {b}) {t.fmt(m, lo, hi, q):>26s} = {s:5.2f} ({slo:5.2f}, {shi:5.2f}) of the gap')
            parts = dict(N3=((w[q]['N3'] - w[q]['own']) + (w[q]['CHN3'] - w[q]['CH']))/2,
                         CH=((w[q]['CH'] - w[q]['own']) + (w[q]['CHN3'] - w[q]['N3']))/2,
                         interaction=w[q]['CHN3'] - w[q]['CH'] - w[q]['N3'] + w[q]['own'])
            for part, x in parts.items():
                m, lo, hi, k = t.ci(x)
                s, slo, shi = share_ci(m, lo, hi, gap)
                shp.append(dict(year=y, quantity=q, part=part, delta=m, lo=lo, hi=hi, n=k, share_of_gap=s, share_lo=slo, share_hi=shi))
            L.append('    Shapley of CHN3 − own (2×2, paired): ' + '; '.join(f'{r["part"]} {t.fmt(r["delta"], r["lo"], r["hi"], q)} = {r["share_of_gap"]:.2f}' for r in shp[-3:]))
        L.append('')
    if calibration == 'compensated':
        f = pd.DataFrame(json.loads(FITS.read_text()))
        L += ['Fitted knobs of the N3 arms (refit by pair; score: the refit\'s emulated score)', f[['name', 'key', 'beta', 'art_uptake', 'score', 'edge', 'stages']].to_string(index=False), '']
    return (cells.assign(calibration=calibration), pd.DataFrame(clo).assign(calibration=calibration), pd.DataFrame(inc).assign(calibration=calibration),
            pd.DataFrame(shp).assign(calibration=calibration), L)


if __name__ == '__main__':
    cmd, a = sys.argv[1], sys.argv[2:]
    if cmd == 'smoke':
        smoke(a[0], float(a[1]))
    elif cmd == 'check_off':
        check_off(int(a[0]) if a else 2)
    elif cmd == 'stats':
        stats(int(a[0]))
    elif cmd == 'mixing3':
        mixing3()
    elif cmd == 'stats_report':
        stats_report()
    elif cmd == 'runs':
        runs(int(a[0]), int(a[1]) if len(a) > 1 else SEEDS)
    elif cmd == 'refit':
        refit_arms(int(a[0]))
    elif cmd == 'comp':
        runs(int(a[0]), SEEDS, 'compensated')
    elif cmd == 'tables':
        tables()

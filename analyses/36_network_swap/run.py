"""
Analysis 36: the network swap into Optima′ through the middle step (EMOD′'s measured mixing as one-off contacts); see
README.md. Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python (no PYTHONPATH).

    python run.py measure CORES        # EMOD′'s own runs (analysis 33's cells) with mixing.Mixing: raw_results/a36_mixing
    python run.py mixing               # models/optima/v4/emod_mixing.csv.gz, and the checks: outputs/mixing_checks.txt
    python run.py runs CORES [SEEDS]   # Optima′'s four arms (own, N, CH, CHN) on level 2, paired by cell: raw_results/swaps_a36
    python run.py refit CORES          # each arm's knobs (beta, art_uptake) refitted by pair: outputs/fits.json
    python run.py comp CORES           # the four arms at their fitted knobs (compensated)
    python run.py check_emod           # EMOD′'s own run built by the runner equals the measurement run
    python run.py tables               # outputs/cells.csv, closure.csv, shapley.csv, report.txt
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
EMOD, OPT = REPO / 'models' / 'emod' / 'v4', REPO / 'models' / 'optima' / 'v4'
sys.path.insert(0, str(REPO))
OUT = HERE / 'outputs'
MIX = REPO / 'raw_results' / 'a36_mixing'
STORE = REPO / 'raw_results' / 'swaps_a36'
PIDS, SEEDS, END = [0, 25, 50], 16, 2025 # Analysis 33's cells (analysis 27's config): EMOD′ sets × seeds, to 2025
MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py')


def cells(seeds=SEEDS):
    from common import swaps
    return swaps.cells(dict(pairs={'emod': PIDS}, seeds=seeds))


# %% 1. EMOD′'s mixing

def measure_one(cell):
    """ EMOD′'s own run in a cell (as the runner builds it: its slots in the canonical order, Outputs last), with
    mixing.Mixing: its yearly outputs and the mixing arrays, to MIX """
    sys.path.insert(0, str(EMOD))
    sys.path.append(str(OPT)) # After EMOD′'s folder (both have an extract_cascade); for mixing and poplabel
    import components as ec
    from cascade_host import EmodHost
    from common.outputs import Outputs, yearly
    import measured_mixing as mixing
    f = MIX / f'{cell["cell"]}.npz'
    if f.exists():
        return cell['cell'], 'stored'
    T = time.time()
    sim = ec.make_sim(ec.pars(cell['pids']['emod']), seed=cell['seed'], stop=END, analyzers=[mixing.Mixing(), Outputs(EmodHost, scale=ec.SCALE)])
    sim.run()
    yearly(sim.analyzers.outputs).to_csv(MIX / f'{cell["cell"]}.csv.gz', index=False)
    np.savez_compressed(MIX / f'{cell["cell"]}.tmp.npz', pid=cell['pids']['emod'], seed=cell['seed'], **sim.analyzers.mixing.arrays())
    os.replace(MIX / f'{cell["cell"]}.tmp.npz', f)
    return cell['cell'], f'{time.time() - T:.0f} s'


def measure(cores):
    import multiprocessing
    MIX.mkdir(parents=True, exist_ok=True)
    with multiprocessing.get_context('forkserver').Pool(cores) as pool:
        for c, msg in pool.imap_unordered(measure_one, cells()):
            print(c, msg, flush=True)


def optima_acts(years):
    """ Optima's own acts per person-year by (own, other, kind) and condom use, for comparison: DataFrame """
    sys.path.insert(0, str(OPT))
    import optima_prime as opp
    import modules as om
    import acts as oa
    import poplabel as pl
    r = om.ref()
    f = opp.Transmission(r)
    kind = oa.rows(r.simpars)
    eff = r.simpars['effcondom']
    rows = []
    for y in years:
        a, c = om.at(f.acts, y + 0.5, f.tvec), om.at((1 - f.cond)/eff, y + 0.5, f.tvec)
        rows.append(pd.DataFrame(dict(year=y, own=np.array(pl.POPS)[f.p1], other=np.array(pl.POPS)[f.p2], kind=kind, acts=a, condoms=c)))
    return pd.concat(rows, ignore_index=True)


def mixing_table():
    """ The committed table from the measurement runs, and the checks (outputs/mixing_checks.txt) """
    sys.path.append(str(OPT))
    import measured_mixing as mm
    import poplabel as pl
    runs = {}
    for f in sorted(MIX.glob('*.npz')):
        z = dict(np.load(f))
        runs.setdefault(int(z['pid']), []).append(z)
    n = {k: len(v) for k, v in runs.items()}
    years = runs[PIDS[0]][0]['years']
    keep = years < END # The runs stop at the start of END
    for v in runs.values():
        for z in v:
            for k in ('acts', 'condom_acts', 'py', 'total'):
                z[k] = z[k][keep]
            z['years'] = z['years'][keep]
    years = years[keep]
    df = mm.table(runs)
    df.to_csv(mm.TABLE, index=False, float_format='%.6g', compression='gzip')
    allruns = [z for v in runs.values() for z in v]
    L = [f'EMOD′\'s mixing on Optima\'s populations: {sum(n.values())} runs (sets {n}), years {years[0]}-{years[-1]}; table {mm.TABLE.relative_to(REPO)}, {len(df):,} rows, {mm.TABLE.stat().st_size/1e3:.0f} kB', '']
    # 1. Every act is labelled: labelled acts (each counted once per side) = 2 × all acts on the network, by year and type
    lab = np.array([z['acts'].sum(axis=(1, 2)) for z in allruns])
    tot = np.array([z['total'] for z in allruns])
    L.append(f'1. Labelled acts / (2 × the network\'s acts), every run, year and type: min {np.min(lab/(2*np.maximum(tot, 1e-300))):.12f}, max {np.max(lab/(2*np.maximum(tot, 1e-300))):.12f}')
    # 2. Balance: a's acts with b = b's acts with a
    asym = max(np.abs(z['acts'] - z['acts'].transpose(0, 2, 1, 3)).max() for z in allruns)
    L.append(f'2. Balance between populations (largest |acts(a, b) − acts(b, a)| over runs, years, pairs, types): {asym:.3g} acts')
    # 3. The table reproduces EMOD′'s totals: Σ over pairs of (table rate × person-years) = labelled acts, per set, year, type
    L.append('3. The table (as stored, 6 significant figures) × person-years, summed over pairs, against EMOD′\'s acts (both sides), per set, year and type: largest relative difference')
    for pid, v in runs.items():
        t = df[df.set == str(pid)]
        py = sum(z['py'] for z in v)
        a = t.own.map(pl.POPS.index).to_numpy()
        back = np.zeros((len(years), len(mm.TYPES)))
        np.add.at(back, ((t.year - years[0]).to_numpy(), t.type.map(mm.TYPES.index).to_numpy()), t.acts.to_numpy()*py[(t.year - years[0]).to_numpy(), a])
        ref = sum(z['acts'].sum(axis=(1, 2)) for z in v)
        cond = np.zeros_like(back)
        np.add.at(cond, ((t.year - years[0]).to_numpy(), t.type.map(mm.TYPES.index).to_numpy()), (t.acts*t.condoms).to_numpy()*py[(t.year - years[0]).to_numpy(), a])
        cref = sum(z['condom_acts'].sum(axis=(1, 2)) for z in v)
        L.append(f'   set {pid}: acts {np.nanmax(np.abs(back/ref - 1)):.2e}; condom acts {np.nanmax(np.abs(cond/np.where(cref > 0, cref, np.nan) - 1)):.2e}')
    # 4. EMOD′'s acts per person-year (all ages), and the share with a condom, by type, every 5 years (pooled)
    py = sum(z['py'] for z in allruns).sum(1)
    A = sum(z['acts'] for z in allruns).sum(axis=(1, 2))/2
    C = sum(z['condom_acts'] for z in allruns).sum(axis=(1, 2))/2
    L += ['', '4. EMOD′\'s coital acts per person per year (whole population), by type, and the share with a condom (pooled over runs)', f'   {"year":>6s}' + ''.join(f'{t:>22s}' for t in mm.TYPES)]
    for i in range(0, len(years), 5):
        L.append(f'   {years[i]:6d}' + ''.join(f'{A[i, t]/py[i]:13.2f} ({100*C[i, t]/max(A[i, t], 1e-300):4.1f}%)' for t in range(len(mm.TYPES))))
    # 5. Noise: the run-to-run relative SE of each (pair, type)'s rate in a year, acts-weighted, pooled table; by set
    rates = np.array([z['acts']/np.maximum(z['py'], 1e-300)[:, :, None, None] for z in allruns])
    m, se = rates.mean(0), rates.std(0, ddof=1)/np.sqrt(len(rates))
    w = sum(z['acts'] for z in allruns)
    ok = m > 0
    L += ['', f'5. Noise of the pooled table: acts-weighted mean relative SE of a (year, pair, type) rate {np.sum(w[ok]*se[ok]/m[ok])/w[ok].sum():.3f}; of a population\'s total rate by year {np.mean([np.average((rates.sum((3, 4)).std(0, ddof=1)/np.sqrt(len(rates))/np.maximum(rates.sum((3, 4)).mean(0), 1e-300))[i], weights=w.sum((2, 3))[i]) for i in range(len(years))]):.4f}']
    # 6. By set, and against Optima's own: acts per person-year by population (all partners and types), 2005 and 2020
    opt = optima_acts([2005, 2020])
    L += ['', '6. Acts per person per year by population, all partners and types: EMOD′ by set and pooled, and Optima\'s own (Optima: mid-year); condom share in brackets']
    for y in (2005, 2020):
        L.append(f'   {y}: {"population":10s}' + ''.join(f'{"EMOD′ " + s:>18s}' for s in [str(p) for p in PIDS] + ['all']) + f'{"Optima":>18s}')
        for p in pl.POPS:
            cells_ = []
            for s in [str(q) for q in PIDS] + ['all']:
                t = df[(df.set == s) & (df.year == y) & (df.own == p)]
                cells_.append(f'{t.acts.sum():10.1f} ({100*(t.acts*t.condoms).sum()/max(t.acts.sum(), 1e-300):4.1f}%)')
            o = opt[(opt.year == y) & (opt.own == p)]
            cells_.append(f'{o.acts.sum():10.1f} ({100*(o.acts*o.condoms).sum()/max(o.acts.sum(), 1e-300):4.1f}%)')
            if t.acts.sum() > 0 or o.acts.sum() > 0:
                L.append(f'         {p:10s}' + ''.join(f'{c:>18s}' for c in cells_))
    # 7. Who women and men have their acts with, pooled 2020: share of each sex's acts by partner group (FSW/clients, general by age)
    L += ['', '7. Mixing by partner: share of each population\'s acts (2020) with sex workers or clients, and the mean partner age band (general populations), EMOD′ pooled | Optima']
    def summary(t, col='other'):
        t = t[t.acts > 0]
        sw = t[t[col].isin(['FSW', 'Clients'])].acts.sum()/t.acts.sum()
        g = t[~t[col].isin(['FSW', 'Clients', 'MSM'])]
        age = np.average(g[col].str.extract(r'(\d+)')[0].astype(float), weights=g.acts) if len(g) else np.nan
        return sw, age
    for p in pl.POPS[:2] + [q for q in pl.POPS[3:] if 15 <= int(q[1:].split('-')[0].rstrip('+')) < 65]:
        e = summary(df[(df.set == 'all') & (df.year == 2020) & (df.own == p)])
        o = summary(opt[(opt.year == 2020) & (opt.own == p)])
        L.append(f'   {p:10s} with FSW/clients {100*e[0]:5.1f}% | {100*o[0]:5.1f}%   partner age band from {e[1]:5.1f} | {o[1]:5.1f}')
    OUT.mkdir(exist_ok=True)
    (OUT / 'mixing_checks.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def contrast():
    """ EMOD′'s mixing against Optima's, as Optima′ uses them: acts a year (millions) at Optima's population sizes, by
    who they are between, and the share without a condom, 1990, 2005 and 2020: outputs/mixing_contrast.txt """
    sys.path.append(str(OPT))
    import measured_mixing as mm
    import modules as om
    import poplabel as pl
    import optima_prime as opp
    r = opp.load(full=True)
    people = r.raw['people'].sum(axis=0) # Populations × time (Optima's settings.tvec)
    tvec = np.asarray(r.simpars['tvec'])
    emod = mm.load('all')
    opt = optima_acts([1990, 2005, 2020])
    sw = lambda p: p.isin(['FSW', 'Clients'])
    L = ['Acts a year in millions at Optima\'s population sizes (each act counted for both sides, as each person\'s own), and the share without a condom',
         'between: sex workers or clients with each other ("sex work"); sex workers or clients with others; neither ("general"); EMOD′ (pooled sets) | Optima', '']
    for y in (1990, 2005, 2020):
        size = people[:, int(np.argmin(np.abs(tvec - (y + 0.5))))]
        L.append(f'{y}:')
        for lab, t in (('EMOD′', emod[emod.year == y]), ('Optima', opt[opt.year == y])):
            n = t.own.map(pl.POPS.index).map(lambda i: size[i])
            acts = t.acts*n/1e6
            un = acts*(1 - t.condoms)
            grp = np.where(sw(t.own) & sw(t.other), 'sex work', np.where(sw(t.own) | sw(t.other), 'with sw/clients', 'general'))
            parts = []
            for g in ('sex work', 'with sw/clients', 'general'):
                m = grp == g
                parts.append(f'{g} {acts[m].sum():7.0f} ({100*un[m].sum()/max(acts[m].sum(), 1e-300):3.0f}% unprotected)')
            L.append(f'  {lab:7s} total {acts.sum():7.0f} ({100*un.sum()/acts.sum():3.0f}%); ' + '; '.join(parts))
    OUT.mkdir(exist_ok=True)
    (OUT / 'mixing_contrast.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


# %% 2. The arms

ARMS = dict(own={}, N=dict(mixing='emod'), CH=dict(C='emod', H='emod'), CHN=dict(C='emod', H='emod', mixing='emod'))
LABEL = dict(own='Optima′ (level 2)', N='N: EMOD′\'s mixing', CH='C+H: EMOD′\'s interventions and natural history', CHN='C+H+N', emod='EMOD′')


def config(seeds=SEEDS):
    """ The runner's config: Optima′ on level 2 (N is Optima′'s one-off contacts, with Optima's mixing or EMOD′'s measured
    mixing for the cell's set), with or without EMOD′'s C and H; analysis 33's cells """
    base = dict(D='optima', N='optima', S='optima', T='optima', H='optima', C='optima', network=True)
    return dict(hybrids=[dict(base, **v) for v in ARMS.values()], arms=list(ARMS), pairs={'emod': PIDS}, seeds=seeds, stop=END, models=MODELS, burnin=False)


def smoke(arm, stop):
    from common import swaps
    from common.outputs import yearly
    c = config()
    T = time.time()
    sim = swaps.build(c['hybrids'][c['arms'].index(arm)], swaps.cells(c)[0], dict(c, stop=stop)).run()
    y = yearly(sim.analyzers.outputs)
    print(y[['year', 'pop', 'plhiv', 'new_infections', 'tx_n', 'tx_undiagnosed', 'tx_diagnosed_naive']].to_string())
    print(arm, type(sim.networks[0]).__name__, len(sim.networks[0].own), f'{time.time() - T:.0f} s')


FITS = OUT / 'fits.json'


def calibrated(calibration='uncalibrated', seeds=SEEDS):
    """ The config, uncalibrated or compensated (each arm at its refitted knobs, `refit` below, by pair) """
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


def refit_arms(cores):
    """ Tier 2's refit of every arm (beta and art_uptake, common/swaps/refit.py), by pair: outputs/fits.json """
    from common.swaps import refit
    T = time.time()
    fits = refit.refit(config(), out=STORE, cores=cores)
    OUT.mkdir(exist_ok=True)
    FITS.write_text(fits.drop(columns='history').to_json(orient='records', indent=1))
    print(fits.drop(columns='history').to_string(), f'\n{time.time() - T:.0f} s', flush=True)


def check_emod(cell='p0_s1'):
    """ EMOD′'s own run in a cell built by the runner (analysis 27's config) equals the measurement run's outputs (the
    mixing analyzer draws no random numbers): outputs/emod_reference_check.txt """
    from common import swaps
    from common.outputs import yearly
    sys.path.insert(0, str(REPO / 'analyses' / '27_h_swap'))
    import run as r27
    c = r27.config('emod')
    sim = swaps.build(c['hybrids'][c['arms'].index('own')], next(x for x in swaps.cells(c) if x['cell'] == cell), c).run()
    a = yearly(sim.analyzers.outputs).reset_index(drop=True)
    b = pd.read_csv(MIX / f'{cell}.csv.gz')
    same = a.shape == b.shape and np.allclose(a.to_numpy(float), b.to_numpy(float), equal_nan=True, rtol=0, atol=0)
    text = f'EMOD′ own, cell {cell}: built by the runner and run without the mixing analyzer, against the measurement run: {"identical" if same else "DIFFERENT"} ({a.shape[0]} years × {a.shape[1]} columns)'
    OUT.mkdir(exist_ok=True)
    (OUT / 'emod_reference_check.txt').write_text(text + '\n')
    print(text)


# %% 3. Tables

YEARS = [2020, 2024]
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']
Q = ['new_infections'] + SHARES
NAMES = dict(new_infections='new infections', undiagnosed='undiagnosed', diagnosed_naive='diagnosed never treated', on_art='on ART', interrupted='interrupted')


def t27():
    import importlib.util
    spec = importlib.util.spec_from_file_location('tables27', REPO / 'analyses' / '27_h_swap' / 'tables.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def cells_of(calibration='uncalibrated'):
    """ Every arm's runs and EMOD′'s own, per cell and year (t27.quantities): DataFrame with `arm` """
    from common import swaps
    t = t27()
    cfg = calibrated(calibration)
    df = swaps.runner.load(cfg, out=STORE)
    names = {swaps.name(h): a for h, a in zip(cfg['hybrids'], cfg['arms'])}
    df['arm'] = df.name.map(names)
    rows = []
    scale = t.optima_scale()
    for (arm, cell), d in df.groupby(['arm', 'cell']):
        q = t.quantities(d[[c for c in d.columns if c not in ('arm', 'cell', 'name', 'hybrid')]], scale)
        rows.append(q.reset_index().assign(arm=arm, cell=cell))
    for f in sorted(MIX.glob('*.csv.gz')):
        q = t.quantities(pd.read_csv(f), 100)
        rows.append(q.reset_index().assign(arm='emod', cell=f.name.split('.')[0]))
    c = pd.concat(rows, ignore_index=True)
    complete = c.groupby('cell').arm.nunique() == len(ARMS) + 1 # Cells with every arm
    return c[c.cell.isin(complete[complete].index)].assign(calibration=calibration)


def tables():
    res = [one(c) for c in ('uncalibrated', 'compensated') if c == 'uncalibrated' or FITS.exists()]
    OUT.mkdir(exist_ok=True)
    for i, name in enumerate(['cells', 'closure', 'shapley']):
        pd.concat([r[i] for r in res], ignore_index=True).to_csv(OUT / f'{name}.csv', index=False)
    L = [l for r in res for l in r[3]]
    (OUT / 'report.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def one(calibration):
    t = t27()
    cells = cells_of(calibration)
    n = cells.cell.nunique()
    clo, shp = [], []
    L = [f'=== Analysis 36: the network swap into Optima′ (level 2), {n} cells (EMOD′ sets {PIDS}), {calibration} ===', '',
         'Levels: mean (95% t interval) over cells; new infections and PLHIV in thousands, shares in % of sexual transmissions; EMOD′ is its own runs (as calibrated)', '']
    for y in YEARS:
        L.append(f'{y}' + ''.join(f'{NAMES[q]:>26s}' for q in Q) + f'{"PLHIV":>26s}{"prevalence %":>14s}{"took off":>10s}')
        for arm in list(ARMS) + ['emod']:
            d = cells[(cells.arm == arm) & (cells.year == y)]
            took = (cells[(cells.arm == arm) & (cells.year == 2020)].prev >= t.TAKEOFF).sum()
            L.append(f'  {arm:6s}' + ''.join(f'{t.fmt(*t.ci(d[q])[:3], q).replace("+", ""):>26s}' for q in Q) + f'{t.fmt(*t.ci(d.plhiv)[:3], "plhiv").replace("+", ""):>26s}{100*d.prev.mean():14.2f}{took:7d}/{n}')
        L.append('')
    for y in YEARS:
        w = cells[cells.year == y].pivot_table(index='cell', columns='arm', values=Q, aggfunc='first')
        L.append(f'{y}: gap = EMOD′ − Optima′ own (Welch 95%); each arm − own, paired by cell (95%), and share of the gap closed (gap fixed); what remains = EMOD′ − arm (Welch 95%)')
        for q in Q:
            gap, gse = t.welch(w[q]['emod'], w[q]['own'])[:2]
            L.append(f'  {NAMES[q]:24s} own {t.level(w[q]["own"].mean(), q):>7s}  EMOD′ {t.level(w[q]["emod"].mean(), q):>7s}  gap {t.fmt(gap, gap - 1.96*gse, gap + 1.96*gse, q)}')
            for arm in ('N', 'CH', 'CHN'):
                m, lo, hi, k = t.ci(w[q][arm] - w[q]['own'])
                rem, rse = t.welch(w[q]['emod'], w[q][arm])[:2]
                clo.append(dict(year=y, quantity=q, arm=arm, own=w[q]['own'].mean(), arm_mean=w[q][arm].mean(), emod=w[q]['emod'].mean(), gap=gap, gap_lo=gap - 1.96*gse, gap_hi=gap + 1.96*gse,
                                delta=m, lo=lo, hi=hi, n=k, share=m/gap, share_lo=min(lo, hi)/gap if gap > 0 else max(lo, hi)/gap, share_hi=max(lo, hi)/gap if gap > 0 else min(lo, hi)/gap,
                                remains=rem, rem_lo=rem - 1.96*rse, rem_hi=rem + 1.96*rse))
                r = clo[-1]
                L.append(f'    {arm:4s} Δ {t.fmt(m, lo, hi, q):>26s}  share {r["share"]:6.2f} ({r["share_lo"]:5.2f}, {r["share_hi"]:5.2f})  remains {t.fmt(rem, r["rem_lo"], r["rem_hi"], q):>26s}')
            parts = dict(N=((w[q]['N'] - w[q]['own']) + (w[q]['CHN'] - w[q]['CH']))/2,
                         CH=((w[q]['CH'] - w[q]['own']) + (w[q]['CHN'] - w[q]['N']))/2,
                         interaction=w[q]['CHN'] - w[q]['CH'] - w[q]['N'] + w[q]['own'])
            for part, x in parts.items():
                m, lo, hi, k = t.ci(x)
                shp.append(dict(year=y, quantity=q, part=part, delta=m, lo=lo, hi=hi, n=k, share_of_gap=m/gap, share_lo=min(lo, hi)/gap if gap > 0 else max(lo, hi)/gap, share_hi=max(lo, hi)/gap if gap > 0 else min(lo, hi)/gap))
            L.append('    Shapley (2×2, paired): ' + '; '.join(f'{r["part"]} {t.fmt(r["delta"], r["lo"], r["hi"], q)} = {r["share_of_gap"]:.2f} of the gap' for r in shp[-3:]))
        L.append('')
    if calibration == 'compensated':
        f = pd.DataFrame(json.loads(FITS.read_text()))
        L += ['Fitted knobs (refit by pair; score: the refit\'s emulated score, mean squared distance in sds over the stopping rule\'s parts)',
              f[['name', 'key', 'beta', 'art_uptake', 'score', 'edge', 'stages']].to_string(index=False), '']
    return cells[cells.year.isin(YEARS)], pd.DataFrame(clo).assign(calibration=calibration), pd.DataFrame(shp).assign(calibration=calibration), L


if __name__ == '__main__':
    cmd, a = sys.argv[1], sys.argv[2:]
    if cmd == 'measure':
        measure(int(a[0]))
    elif cmd == 'mixing':
        mixing_table()
    elif cmd == 'contrast':
        contrast()
    elif cmd == 'smoke':
        smoke(a[0], float(a[1]))
    elif cmd == 'runs':
        runs(int(a[0]), int(a[1]) if len(a) > 1 else SEEDS)
    elif cmd == 'refit':
        refit_arms(int(a[0]))
    elif cmd == 'comp':
        runs(int(a[0]), SEEDS, 'compensated')
    elif cmd == 'check_emod':
        check_emod()
    elif cmd == 'tables':
        tables()
    elif cmd == 'measure_one':
        print(measure_one(next(c for c in cells() if c['cell'] == a[0])))

"""
Analysis 36: the network swap into Optima′ through the middle step (EMOD′'s measured mixing as one-off contacts); see
README.md. Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python (no PYTHONPATH).

    python run.py measure CORES        # EMOD′'s own runs (analysis 33's cells) with mixing.Mixing: raw_results/a36_mixing
    python run.py mixing               # models/optima/v4/emod_mixing.csv.gz, and the checks: outputs/mixing_checks.txt
    python run.py runs CORES [SEEDS]   # Optima′'s four arms (own, N, CH, CHN) on level 2, paired by cell: raw_results/swaps_a36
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


def runs(cores, seeds=SEEDS):
    from common import swaps
    import starsim, stisim
    print(starsim.__version__, stisim.__version__, flush=True)
    T = time.time()
    rows = swaps.runner.run(config(seeds), out=STORE, cores=cores)
    print(len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)


if __name__ == '__main__':
    cmd, a = sys.argv[1], sys.argv[2:]
    if cmd == 'measure':
        measure(int(a[0]))
    elif cmd == 'mixing':
        mixing_table()
    elif cmd == 'smoke':
        smoke(a[0], float(a[1]))
    elif cmd == 'runs':
        runs(int(a[0]), int(a[1]) if len(a) > 1 else SEEDS)
    elif cmd == 'measure_one':
        print(measure_one(next(c for c in cells() if c['cell'] == a[0])))

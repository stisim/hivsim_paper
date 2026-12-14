"""
Analysis 38: HIVsim ↔ EMOD′ hybrids beyond analysis 16's path, with the new bridges: every subset of D, RN, V, C
(16 hybrids), uncalibrated. See README.md. Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python.

    python run.py carecheck [CORES] [SEEDS]  # HIVsim's care through the host (care_on_host.py) against its own, on HIVsim
    python run.py pilot [CORES]              # the 16 hybrids in 2 cells, to 2025 (store swaps_a38_pilot)
    python run.py runs [CORES]               # the 16 hybrids in 48 cells (EMOD′ sets 0, 25, 50 x 16 seeds), to 2025
    python run.py tables [pilot]             # outputs/cells.csv (the swap explorer's format), means.csv, shapley.csv, report.txt
    python run.py optima [CORES]             # HIVsim ↔ Optima′, the cascade both ways (own, own, and each C in the other), 16 seeds
    python run.py optima_tables              # outputs/cells_optima.csv, report_optima.txt
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import time
import itertools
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
spec.loader.exec_module(t27) # Analysis 27's tables (quantities, ci, fmt)

RAW = REPO.parents[2] / 'raw_results' if '.claude' in REPO.parts else REPO / 'raw_results' # A worktree stores in the main checkout's
OUT = HERE / 'outputs'
SLOTS = ['D', 'RN', 'V', 'C']
YEARS = [2010, 2020, 2024]
Q = ['new_infections', 'plhiv', 'on_art_n', 'hiv_deaths', 'art_coverage'] + t27.SHARES
TAKEOFF = t27.TAKEOFF


def short(choice):
    return ''.join('H' if choice[k] == 'hivsim' else 'E' for k in SLOTS)


def hybrids():
    return [{s: 'hivsim' if b == 'H' else 'emod' for s, b in zip(SLOTS, bits)} for bits in itertools.product('HE', repeat=4)]


def config(pilot=False):
    """ Every subset (16 hybrids); pairs as analysis 33 (EMOD′ sets 0, 25, 50; HIVsim's one provisional set), 16 seeds;
    the pilot: 2 cells """
    c = dict(hybrids=hybrids(), pairs={'hivsim': [0, 0, 0], 'emod': [0, 25, 50]}, seeds=16, stop=2025, burnin=False)
    if pilot:
        c = dict(c, pairs={'hivsim': [0, 0], 'emod': [0, 25]}, seeds=1)
    return c


def store(pilot=False):
    return RAW / ('swaps_a38_pilot' if pilot else 'swaps_a38')


def runs(cores, pilot=False):
    import starsim, stisim
    print(starsim.__version__, stisim.__version__, store(pilot), flush=True)
    T = time.time()
    rows = swaps.runner.run(config(pilot), out=store(pilot), cores=cores)
    print(len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)
    for r in rows:
        if r['error']:
            print(r['name'], r['cell'], r['error'])


# %% HIVsim's care through the host against its own

def care_one(args):
    variant, seed = args
    sys.path.insert(0, str(REPO / 'models' / 'hivsim'))
    import swap
    from common.outputs import Outputs, yearly
    import components
    sim = swap.make_sim(variant, seed=seed, stop=2025, analyzers=[Outputs(components.HOST if variant == 'own' else components.bridges.StisimHostOn)])
    sim.run()
    q = t27.quantities(yearly(sim.analyzers.outputs), sim.pop_scale)
    return q.reset_index().assign(variant=variant, seed=seed)


def carecheck(cores, seeds):
    """ HIVsim with its own care (STIsim's modules) and with care_on_host.HostCare on its own host, same seeds (not the
    same draws): in distribution, per quantity and year, Welch's difference and its z """
    import multiprocessing
    jobs = [(v, s) for s in range(1, seeds + 1) for v in ('own', 'host')]
    with multiprocessing.get_context('forkserver').Pool(cores) as pool:
        df = pd.concat(pool.map(care_one, jobs), ignore_index=True)
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / 'carecheck_runs.csv', index=False)
    rows = []
    for y in YEARS:
        for q in Q + ['diagnosed']:
            a, b = (df[(df.variant == v) & (df.year == y)][q].dropna() for v in ('own', 'host'))
            d, se = b.mean() - a.mean(), np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
            rows.append(dict(year=y, quantity=q, own=a.mean(), host=b.mean(), diff=d, se=se, z=d/se if se else np.nan, rel=d/a.mean() if a.mean() else np.nan, sd_runs=a.std(ddof=1)))
    g = pd.DataFrame(rows)
    g.round(5).to_csv(OUT / 'carecheck.csv', index=False)
    print(g.to_string(index=False, float_format=lambda x: f'{x:.4g}'))


# %% Tables

def scales():
    """ People per agent of each D: EMOD′'s 100; HIVsim's sim.pop_scale (its 1985 population over 10,000 agents) """
    sys.path.insert(0, str(REPO / 'models' / 'hivsim'))
    import swap
    sim = swap.make_sim('own', stop=1986)
    sim.init()
    return dict(hivsim=float(sim.pop_scale), emod=100.0)


def stored(pilot=False):
    """ The store's runs by its manifest (one hybrid ID per name there), not by IDs recomputed from today's code, which
    change with any edit under models/ or common/ """
    out = store(pilot)
    man = pd.read_csv(out / 'manifest.csv')
    man = man[man.error.isna()]
    assert man.groupby('name').hybrid.nunique().max() == 1, 'more than one version of a hybrid in the store'
    dfs = [pd.read_csv(out / r.hybrid / f'{r.cell}.csv.gz').assign(hybrid=r.hybrid, name=r.name, cell=r.cell, pair=int(r.cell[1]), seed=r.seed,
           **dict(kv.split('=') for kv in r.name.split(','))) for r in man.drop_duplicates(['hybrid', 'cell']).itertuples()]
    return pd.concat(dfs, ignore_index=True)


def cells_of(pilot=False):
    df = stored(pilot)
    sc = scales()
    rows = []
    for (name, cell), d in df.groupby(['name', 'cell']):
        choice = {s: d[s].iloc[0] for s in SLOTS}
        q = t27.quantities(d.drop(columns=['cell', 'name', 'hybrid'] + SLOTS), sc[choice['D']])
        q['arm'], q['cell'], q['pair'], q['seed'] = short(choice), cell, d.pair.iloc[0], d.seed.iloc[0]
        rows.append(q.reset_index())
    c = pd.concat(rows, ignore_index=True).assign(direction='hivsim', calibration='uncalibrated')
    took = c[c.year == 2020].set_index(['arm', 'cell']).prev.ge(TAKEOFF).rename('took_off')
    return c.join(took, on=['arm', 'cell'])


def shapley(cells, y, q):
    """ Shapley value of each slot (H → E) for quantity q in year y, from the 16 hybrids' means over cells, with the
    paired 95% t interval of each value (a weighted sum of the hybrids' per-cell values) """
    from math import factorial
    w = cells[cells.year == y].pivot_table(index='cell', columns='arm', values=q, aggfunc='first')
    n = len(SLOTS)
    out = []
    for i, s in enumerate(SLOTS):
        val = pd.Series(0.0, index=w.index)
        for bits in itertools.product('HE', repeat=n):
            if bits[i] == 'E':
                continue
            k = sum(b == 'E' for b in bits)
            wt = factorial(k)*factorial(n - k - 1)/factorial(n)
            with_s = ''.join('E' if j == i else b for j, b in enumerate(bits))
            val = val + wt*(w[with_s] - w[''.join(bits)])
        out.append(dict(year=y, quantity=q, slot=s, **dict(zip(['value', 'lo', 'hi', 'n'], t27.ci(val.dropna())))))
    return out


def tables(pilot=False):
    cells = cells_of(pilot)
    OUT.mkdir(exist_ok=True)
    suffix = '_pilot' if pilot else ''
    cells[cells.year.isin(YEARS)].to_csv(OUT / f'cells{suffix}.csv', index=False)
    lines = [f'Analysis 38: HIVsim ↔ EMOD′, every subset of D, RN, V, C (H = HIVsim, E = EMOD′), uncalibrated{" (pilot)" if pilot else ""}', '']
    tk = cells[cells.year == 2020].groupby('arm').took_off.agg(['sum', 'size'])
    lines += ['Take-off (prevalence ≥ 0.5% at the end of 2020), cells:', tk.T.to_string(), '']
    means = cells[cells.year.isin(YEARS)].groupby(['year', 'arm'])[Q].mean()
    means.round(3).to_csv(OUT / f'means{suffix}.csv')
    lines += ['Means over all cells', means.round(1).to_string(), '']
    off = cells[cells.took_off]
    lines += ['Means over cells that took off', off[off.year.isin(YEARS)].groupby(['year', 'arm'])[Q].mean().round(1).to_string(), '']
    if not pilot:
        sh = pd.DataFrame([r for y in (2020, 2024) for q in ['new_infections'] + t27.SHARES for r in shapley(cells, y, q)])
        sh.to_csv(OUT / 'shapley.csv', index=False)
        for y in (2020, 2024):
            lines.append(f'Shapley values, {y} (HIVsim → EMOD′; all cells, shares over cells where defined in all 16), 95% t interval')
            for q in ['new_infections'] + t27.SHARES:
                x = sh[(sh.year == y) & (sh.quantity == q)].set_index('slot')
                lines.append(f'  {q:16s}' + ''.join(f'  {s}: {t27.fmt(x.value[s], x.lo[s], x.hi[s], q):>26s}' for s in SLOTS))
            lines.append('')
    (OUT / f'report{suffix}.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


# %% HIVsim ↔ Optima′: the cascade both ways

OPTIMA = dict(HHHH=dict(D='hivsim', RN='hivsim', V='hivsim', C='hivsim'), HHHO=dict(D='hivsim', RN='hivsim', V='hivsim', C='optima'),
              OOOO=dict(D='optima', RN='optima', V='optima', C='optima'), OOOH=dict(D='optima', RN='optima', V='optima', C='hivsim'))


def config_optima():
    return dict(hybrids=list(OPTIMA.values()), pairs={'hivsim': [0], 'optima': [0]}, seeds=16, stop=2025, burnin=False,
                models={'optima': 'models/optima/v4/components.py'})


def runs_optima(cores):
    T = time.time()
    rows = swaps.runner.run(config_optima(), out=RAW / 'swaps_a38_optima', cores=cores)
    print(len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)


def optima_tables():
    out = RAW / 'swaps_a38_optima'
    man = pd.read_csv(out / 'manifest.csv')
    man = man[man.error.isna()].drop_duplicates(['hybrid', 'cell'])
    arm = {swaps.name(c): a for a, c in OPTIMA.items()}
    sc = dict(optima=float(t27.optima_scale()))
    for m in ('components', 'modules'): # Both models name their modules so; let HIVsim's import its own
        sys.modules.pop(m, None)
    sc['hivsim'] = scales()['hivsim']
    rows = []
    for r in man.itertuples():
        q = t27.quantities(pd.read_csv(out / r.hybrid / f'{r.cell}.csv.gz'), sc[OPTIMA[arm[r.name]]['D']])
        rows.append(q.reset_index().assign(arm=arm[r.name], cell=r.cell, seed=r.seed))
    c = pd.concat(rows, ignore_index=True).assign(direction='hivsim_optima', calibration='uncalibrated')
    took = c[c.year == 2020].set_index(['arm', 'cell']).prev.ge(TAKEOFF).rename('took_off')
    c = c.join(took, on=['arm', 'cell'])
    OUT.mkdir(exist_ok=True)
    c[c.year.isin(YEARS)].to_csv(OUT / 'cells_optima.csv', index=False)
    lines = ['Analysis 38: HIVsim ↔ Optima′, the cascade both ways (H = HIVsim, O = Optima′; D, RN, V, C), uncalibrated, 16 seeds', '',
             'Take-off, cells:', c[c.year == 2020].groupby('arm').took_off.agg(['sum', 'size']).T.to_string(), '',
             'Means over all cells', c[c.year.isin(YEARS)].groupby(['year', 'arm'])[Q].mean().round(1).to_string(), '']
    for y in (2020, 2024):
        w = c[c.year == y]
        lines.append(f'{y}: C step, paired by cell (95% t): into HIVsim (HHHO − HHHH) and into Optima′ (OOOH − OOOO); gap = other own − own')
        for q in ['new_infections'] + t27.SHARES:
            p = w.pivot_table(index='cell', columns='arm', values=q, aggfunc='first')
            for base, step, oth in (('HHHH', 'HHHO', 'OOOO'), ('OOOO', 'OOOH', 'HHHH')):
                m, lo, hi, n = t27.ci((p[step] - p[base]).dropna())
                lines.append(f'  {q:16s} {step} − {base}: {t27.fmt(m, lo, hi, q):>26s}   gap {p[oth].mean() - p[base].mean():+9.1f}')
        lines.append('')
    (OUT / 'report_optima.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'carecheck':
        carecheck(int(sys.argv[2]) if len(sys.argv) > 2 else 16, int(sys.argv[3]) if len(sys.argv) > 3 else 32)
    elif cmd == 'pilot':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 16, pilot=True)
    elif cmd == 'runs':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 16)
    elif cmd == 'tables':
        tables('pilot' in sys.argv[2:])
    elif cmd == 'optima':
        runs_optima(int(sys.argv[2]) if len(sys.argv) > 2 else 16)
    elif cmd == 'optima_tables':
        optima_tables()

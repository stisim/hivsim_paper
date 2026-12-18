"""
Analysis 41: EMOD′ and Optima′ with draws by person (common random numbers). See README.md.

    python run.py runs TAG [CORES]   # analysis 33's own and C+H arms both ways, CELLS cells, to 2025, with the code of
                                     # CODE (default this checkout) and whichever Starsim is imported; stored in
                                     # raw_results/a41/TAG/<direction>/<arm>/<cell>.csv.gz
    SEEDS=48 ONLY=emod/own python run.py runs TAG CORES   # extra cells, for the check only
    python run.py check              # validity: after_nofix's own runs against before's (analysis 33's method)
    python run.py vrf                # variance reduction of C+H − own, before vs after (and after_nofix)

Tags: `before` (main's code, CODE=<a checkout of main>, released Starsim 4.0.1); `after_nofix` (this branch, Starsim
4.0.1); `after` (this branch, PYTHONPATH=~/src/starsim-newborn-crn: newborns' slots from their mother's, which
common/crn.py turns on). The sims are built with the runner's build() and run here, not through swaps.run(): the
runner's hybrid IDs don't see a patched Starsim.
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import time
import importlib.util
from pathlib import Path
from multiprocessing import get_context
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CODE = Path(os.environ.get('CODE', REPO)).resolve() # The checkout whose models are run
STORE = REPO / 'raw_results' / 'a41'
OUT = HERE / 'outputs'
DIRECTIONS = ['emod', 'optima']
ARMS = ['own', 'CH']
YEARS = [2010, 2020, 2024]
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']
COUNTS = ['new_infections', 'plhiv', 'on_art_n']
DEATHS = ['hiv_deaths']
Q = COUNTS + DEATHS + SHARES


def t27():
    """ Analysis 27's tables (quantities()) and run.py (configs), from CODE """
    sys.path.insert(0, str(CODE))
    spec = importlib.util.spec_from_file_location('tables27', CODE / 'analyses' / '27_h_swap' / 'tables.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def config(t, direction):
    c = dict(t.run.config(direction), burnin=False)
    c['seeds'] = int(os.environ.get('SEEDS', c['seeds'])) # more seeds per parameter set (check: own arms only)
    return c


def one(job):
    tag, direction, arm, cell = job
    t = t27()
    from common import swaps, outputs
    c = config(t, direction)
    out = STORE / tag / direction / arm / f'{cell["cell"]}.csv.gz'
    if out.exists():
        return job, 0.0, ''
    T = time.time()
    try:
        sim = swaps.build(c['hybrids'][c['arms'].index(arm)], cell, c)
        sim.run()
        out.parent.mkdir(parents=True, exist_ok=True)
        outputs.yearly(sim.analyzers.outputs).to_csv(out.with_suffix('.tmp'), index=False, compression='gzip')
        os.replace(out.with_suffix('.tmp'), out)
        return job, time.time() - T, ''
    except Exception as e:
        import traceback
        return job, time.time() - T, traceback.format_exc()[-2000:]


def runs(tag, cores):
    import starsim, stisim
    t = t27()
    from common import swaps
    if (CODE / 'common' / 'crn.py').exists():
        import common.crn # noqa: F401 (turns on newborns' slots from their mother's, where Starsim has the option)
    print(tag, CODE, starsim.__version__, starsim.__file__, stisim.__version__, 'crn_newborns' in starsim.options and starsim.options.crn_newborns, flush=True)
    only = os.environ.get('ONLY', '') # e.g. ONLY=emod/own
    jobs = [(tag, d, a, cell) for d in DIRECTIONS for a in ARMS for cell in swaps.cells(config(t, d)) if only in ('', f'{d}/{a}')]
    T = time.time()
    with get_context('forkserver').Pool(cores) as pool:
        for k, (job, sec, err) in enumerate(pool.imap_unordered(one, jobs)):
            print(k, job[1], job[2], job[3]['cell'], f'{sec:.0f} s', err, flush=True)
    print(f'done {len(jobs)} in {time.time() - T:.0f} s', flush=True)


def load(tag):
    t = t27()
    sys.path.insert(0, str(REPO / 'models' / 'optima' / 'v4'))
    scale = dict(emod=100, optima=t.optima_scale())
    rows = []
    for f in sorted((STORE / tag).glob('*/*/*.csv.gz')):
        direction, arm = f.parent.parent.name, f.parent.name
        q = t.quantities(pd.read_csv(f), scale[direction]).reset_index()
        q['direction'], q['arm'], q['cell'] = direction, arm, f.name.split('.')[0]
        rows.append(q)
    return pd.concat(rows, ignore_index=True).assign(tag=tag)


def check():
    """ Analysis 33's release check: after_nofix's own runs against before's, paired by cell (now independent draws) """
    a, b = load('before'), load('after_nofix')
    rows = []
    for d in DIRECTIONS:
        for y in [2000, 2010, 2020, 2024]:
            x = a[(a.direction == d) & (a.arm == 'own') & (a.year == y)].set_index('cell')
            z = b[(b.direction == d) & (b.arm == 'own') & (b.year == y)].set_index('cell').reindex(x.index)
            for q in Q + ['pop']:
                diff = (z[q] - x[q]).to_numpy(float)
                se = diff.std(ddof=1)/np.sqrt(len(diff))
                rel = diff.mean()/x[q].mean() if x[q].mean() else np.nan
                rows.append(dict(model=d, year=y, q=q, before=x[q].mean(), after=z[q].mean(), d=diff.mean(), se=se, z=diff.mean()/se if se else np.nan,
                                 rel=rel, sd_runs=x[q].std(ddof=1), n=len(diff), flag=bool(abs(diff.mean()/se) > 2 and abs(rel) > 0.01) if se else False))
    df = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / 'check.csv', index=False)
    print(df.round(3).to_string())
    print('flagged:', int(df.flag.sum()), 'of', len(df))


def vrf_table(df, B=2000, seed=0):
    """ VRF = (var(own) + var(CH)) / var(CH − own) per direction, output and year, with a 95% bootstrap interval over cells """
    rng = np.random.default_rng(seed)
    rows = []
    for (d, y), g in df[df.year.isin(YEARS)].groupby(['direction', 'year']):
        own = g[g.arm == 'own'].set_index('cell')
        ch = g[g.arm == 'CH'].set_index('cell').reindex(own.index)
        ok = ch.index[ch['pop'].notna()]
        own, ch = own.loc[ok], ch.loc[ok]
        n = len(ok)
        idx = rng.integers(n, size=(B, n))
        for q in Q:
            a, b = own[q].to_numpy(float), ch[q].to_numpy(float)
            f = lambda a, b: (a.var(ddof=1) + b.var(ddof=1))/(b - a).var(ddof=1)
            boot = np.array([f(a[i], b[i]) for i in idx])
            rows.append(dict(direction=d, year=y, q=q, n=n, vrf=f(a, b), lo=np.nanpercentile(boot, 2.5), hi=np.nanpercentile(boot, 97.5),
                             var_paired=(b - a).var(ddof=1), delta=(b - a).mean()))
    return pd.DataFrame(rows)


def vrf():
    tabs = []
    for tag in ['before', 'after_nofix', 'after']:
        if (STORE / tag).exists():
            tabs.append(vrf_table(load(tag)).assign(tag=tag))
    df = pd.concat(tabs, ignore_index=True)
    OUT.mkdir(exist_ok=True)
    df.to_csv(OUT / 'vrf.csv', index=False)
    wide = df.pivot_table(index=['direction', 'q', 'year'], columns='tag', values='vrf').round(2)
    ratio = df.pivot_table(index=['direction', 'q', 'year'], columns='tag', values='var_paired')
    if 'before' in ratio and 'after' in ratio:
        wide['paired var before/after'] = (ratio['before']/ratio['after']).round(2)
    wide.to_csv(OUT / 'vrf_wide.csv')
    print(wide.to_string())


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'runs':
        runs(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 24)
    elif what == 'check':
        check()
    elif what == 'vrf':
        vrf()

"""
Analysis 31: EmodHost.dying counts deaths from any cause. See README.md.

    python run.py run [CORES]
    python run.py compare
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / 'analyses' / '27_h_swap'))
STORE = REPO / 'raw_results' / 'swaps_a31'
OLD_STORE = REPO / '.claude' / 'worktrees' / 'agent-a0c9d77fb9f499574' / 'raw_results' / 'swaps'
OLD = dict(own='08abe74f0eea', C='74c5122f8f4b') # Analysis 27's arms at 60a6a73, default knobs
COLS = ['new_infections', 'hiv_deaths', 'plhiv', 'on_art', 'tx_undiagnosed', 'tx_diagnosed_naive', 'tx_art_lt6m', 'tx_art_supp', 'tx_art_nonsupp', 'tx_interrupted']
YEARS = [2020, 2024]
OUT = HERE / 'outputs'


def config():
    import run as r27 # analysis 27
    c = r27.config('emod')
    keep = [i for i, a in enumerate(c['arms']) if a in OLD]
    return dict(c, hybrids=[c['hybrids'][i] for i in keep], arms=[c['arms'][i] for i in keep])


def compare():
    from common import swaps
    c = config()
    man = pd.read_csv(STORE / 'manifest.csv')
    rows, lines = [], []
    for choice, arm in zip(c['hybrids'], c['arms']):
        new_id, = man[man.name == swaps.name(choice)].hybrid.unique() # As run (the ID hashes the code, so don't recompute it)
        for cell in swaps.runner.cells(c):
            a = pd.read_csv(OLD_STORE / OLD[arm] / f'{cell["cell"]}.csv.gz').set_index('year')
            b = pd.read_csv(STORE / new_id / f'{cell["cell"]}.csv.gz').set_index('year')
            for y in YEARS:
                for col in COLS:
                    rows.append(dict(arm=arm, cell=cell['cell'], year=y, col=col, old=a.loc[y, col], new=b.loc[y, col]))
    df = pd.DataFrame(rows)
    df['d'] = df.new - df.old
    g = df.groupby(['arm', 'year', 'col']).agg(old=('old', 'mean'), new=('new', 'mean'), d=('d', 'mean'), se=('d', lambda x: x.std(ddof=1)/np.sqrt(len(x))), sd_runs=('old', 'std'), n=('d', 'size')).reset_index()
    g['z'] = g.d / g.se.replace(0, np.nan)
    g['rel'] = g.d / g.old.abs().replace(0, np.nan)
    g['flag'] = (g.z.abs() > 2) & (g.rel.abs() > 0.01)
    OUT.mkdir(exist_ok=True)
    g.round(5).to_csv(OUT / 'compare.csv', index=False)
    lines.append(f'{len(df) // (len(COLS) * len(YEARS))} paired runs; flagged (|z| > 2 and > 1%): {int(g.flag.sum())} of {len(g)}')
    lines.append(f'max |z| {g.z.abs().max():.2f}; max |relative difference| {g.rel.abs().max():.4f}; identical cells: {(df.d == 0).mean():.0%}')
    pd.set_option('display.width', 200)
    lines.append(g.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    (OUT / 'report.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    what = sys.argv[1]
    if what == 'run':
        from common import swaps
        swaps.runner.run(config(), out=STORE, cores=int(sys.argv[2]) if len(sys.argv) > 2 else None)
    elif what == 'compare':
        compare()

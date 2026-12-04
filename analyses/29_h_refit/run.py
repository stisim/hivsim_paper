"""
Analysis 29: analysis 27's H step (with the C step and C+H), both ways, uncalibrated and compensated (analysis 28's
refit), on the code with Optima′'s pregnancy record; and the A-ii check (see README.md). Run detached, with Starsim
and STIsim on PYTHONPATH:

    PYTHONNOUSERSITE=1 PYTHONPATH=/tmp/ss-nov16:/tmp/sti-pr conda run -n hp_rc3 python run.py fit [CORES]
    ... run.py runs [CORES]     # both directions' four arms, uncalibrated and compensated; and A-ii; 48 cells each
    ... run.py tables           # outputs/*.csv, outputs/report.txt, outputs/steps_<year>.png
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import json
import importlib.util
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from common import swaps # noqa: E402
from common.swaps import refit # noqa: E402

spec = importlib.util.spec_from_file_location('tables27', REPO / 'analyses' / '27_h_swap' / 'tables.py')
t27 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(t27) # Analysis 27's tables (its `run` is analysis 27's run.py: the hybrids of each direction)
r27 = t27.run
CONFIG27 = r27.config # Analysis 27's, kept: tables point r27.config at each arm's config

OUT = HERE / 'outputs'
DIRECTIONS = ['emod', 'optima']
AII = 'analyses/29_h_refit/variants/optima_aii.py'
FIT_SEEDS = 3


def base(direction):
    """ Analysis 27's config for a direction (own, C, H, CH), without burn-ins saved (as analysis 28) """
    return dict(CONFIG27(direction), burnin=False)


def combined():
    """ Every hybrid of both directions, for the refit (each fit is keyed by hybrid and parameter sets) """
    cfgs = [base(d) for d in DIRECTIONS]
    hyb = [h for c in cfgs for h in c['hybrids']]
    return dict(cfgs[0], hybrids=hyb, arms=[f'{d}_{a}' for d, c in zip(DIRECTIONS, cfgs) for a in c['arms']])


def aii():
    """ Optima′ with A-ii (variants/optima_aii.py), every slot, on analysis 27's cells """
    c = base('optima')
    return dict(c, hybrids=[{s: 'optima_aii' for s in ['D', 'S', 'T', 'H', 'C']}], arms=['own'], models=dict(c['models'], optima_aii=AII))


def fits():
    return pd.DataFrame(json.loads((OUT / 'fits.json').read_text()))


def config(direction, arm='uncalibrated'):
    c = base(direction)
    return refit.compensated(c, fits()) if arm == 'compensated' else c


def fit(cores=100):
    OUT.mkdir(exist_ok=True)
    f = refit.refit(combined(), cores=cores, seeds=FIT_SEEDS, stages=5)
    (OUT / 'fits.json').write_text(json.dumps(f.to_dict('records'), indent=1, default=float))
    f.drop(columns=['history']).to_csv(OUT / 'fits.csv', index=False)
    print(f.drop(columns=['history', 'key']).round(3).to_string(), flush=True)


def runs(cores=100):
    for arm in ('uncalibrated', 'compensated'):
        for d in DIRECTIONS:
            rows = swaps.run(config(d, arm), cores=cores)
            print(arm, d, len(rows), 'runs,', sum(bool(r['error']) for r in rows), 'errors', flush=True)
    rows = swaps.run(aii(), cores=cores)
    print('A-ii', len(rows), 'runs,', sum(bool(r['error']) for r in rows), 'errors', flush=True)


# %% Tables

def cells_of(arm):
    """ Analysis 27's per-cell quantities for both directions under `arm`'s config, with take-off """
    r27.config = lambda direction: config(direction, arm)
    c = pd.concat([t27.load(d) for d in DIRECTIONS], ignore_index=True)
    took = c[c.year == 2020].set_index(['direction', 'arm', 'cell']).prev.ge(t27.TAKEOFF).rename('took_off')
    return c.join(took, on=['direction', 'arm', 'cell']).assign(calibration=arm)


def gap_of(c):
    g = {}
    for yr in t27.YEARS:
        e = c[(c.direction == 'emod') & (c.arm == 'own') & (c.year == yr)]
        o = c[(c.direction == 'optima') & (c.arm == 'own') & (c.year == yr)]
        for q in t27.Q:
            g[(yr, q)] = o[q].mean() - e[q].mean()
    return g


def absorbed(cu, cc):
    """ Per direction, step, year and quantity: compensated Δ − uncalibrated Δ, paired by cell """
    rows = []
    for (d, yr), u in cu[cu.year.isin(t27.YEARS)].groupby(['direction', 'year']):
        k = cc[(cc.direction == d) & (cc.year == yr)]
        wu = u.pivot_table(index='cell', columns='arm', values=t27.Q, aggfunc='first')
        wc = k.pivot_table(index='cell', columns='arm', values=t27.Q, aggfunc='first')
        for q in t27.Q:
            for name, (a, b) in t27.STEPS.items():
                m, lo, hi, n = t27.ci((wc[q][b] - wc[q][a]) - (wu[q][b] - wu[q][a]))
                rows.append(dict(direction=d, year=yr, quantity=q, step=name, delta=m, lo=lo, hi=hi, n=n))
    return pd.DataFrame(rows)


def aii_check(cu):
    """ A-ii against A-i, Optima′ on its own, paired by cell (same seeds; draws differ from the first birth's PMTCT term) """
    r27.config = lambda direction: aii()
    a = t27.load('optima')
    o = cu[(cu.direction == 'optima') & (cu.arm == 'own')]
    rows = []
    for yr in t27.YEARS:
        x = a[a.year == yr].set_index('cell')
        y = o[o.year == yr].set_index('cell')
        for q in t27.Q + ['mtct']:
            m, lo, hi, n = t27.ci(x[q] - y[q].reindex(x.index))
            rows.append(dict(year=yr, quantity=q, a_i=y[q].mean(), a_ii=x[q].mean(), delta=m, lo=lo, hi=hi, n=n))
    return pd.DataFrame(rows)


def tables():
    OUT.mkdir(exist_ok=True)
    cu, cc = cells_of('uncalibrated'), cells_of('compensated')
    cells = pd.concat([cu, cc], ignore_index=True)
    cells[cells.year.isin(t27.YEARS)].to_csv(OUT / 'cells.csv', index=False)
    st = []
    for c in (cu, cc):
        s = t27.steps(c, gap_of(c), False)
        st.append(s.assign(calibration=c.calibration.iloc[0]))
    st = pd.concat(st, ignore_index=True)
    st.to_csv(OUT / 'steps.csv', index=False)
    ab = absorbed(cu, cc)
    ab.to_csv(OUT / 'absorbed.csv', index=False)
    ck = aii_check(cu)
    ck.to_csv(OUT / 'aii.csv', index=False)
    q = refit.targets()
    lines = ['Analysis 29: the H and C steps both ways, uncalibrated and compensated', '', 'Fitted knobs', fits().drop(columns=['history', 'key', 'name']).round(3).to_string(), '']
    levels = cells[cells.year == 2020].groupby(['calibration', 'direction', 'arm'])[t27.Q].mean()
    lines += ['Levels 2020 (means over cells)', levels.round(1).to_string(), '']
    for cal in ('uncalibrated', 'compensated'):
        for yr in t27.YEARS:
            for d in DIRECTIONS:
                x = st[(st.calibration == cal) & (st.direction == d) & (st.year == yr)]
                lines.append(f'{cal}, direction {d}, {yr}: paired Δ (95% CI); share of the gap')
                for s in list(t27.STEPS) + ['interaction', 'Shapley C', 'Shapley H']:
                    r = x[x.step == s].set_index('quantity')
                    lines.append(f'  {s:14s}' + ''.join(f'{t27.fmt(r.delta[k], r.lo[k], r.hi[k], k):>34s}' for k in t27.Q))
                    lines.append(f'  {"":14s}' + ''.join(f'{r.share_of_gap[k]:>34.2f}' for k in t27.Q))
                lines.append('')
    lines += ['Absorbed (compensated Δ − uncalibrated Δ, paired by cell)', ab.round(2).to_string(), '', 'A-ii − A-i (Optima′ on its own, paired by cell)', ck.round(3).to_string()]
    (OUT / 'report.txt').write_text('\n'.join(lines) + '\n')
    for yr in t27.YEARS:
        figure(st, yr)
    print('\n'.join(lines))


def figure(st, year):
    """ outputs/steps_<year>.png: each step's paired Δ (95% CI), uncalibrated (open) and compensated (filled), per direction """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    st = st[(st.year == year) & ~st.conditioned]
    qs = ['new_infections'] + t27.SHARES
    names = ['C first', 'H first', 'C second', 'H second', 'C and H']
    fig, axes = plt.subplots(1, len(qs), figsize=(17, 4.5), sharey=True)
    for ax, q in zip(axes, qs):
        for k, (d, col, lab) in enumerate((('emod', '#1f5fa8', 'into EMOD′'), ('optima', '#c0611a', 'into Optima′'))):
            for j, cal in enumerate(('uncalibrated', 'compensated')):
                r = st[(st.direction == d) & (st.quantity == q) & (st.calibration == cal)].set_index('step').loc[names]
                u = 1e3 if q == 'new_infections' else 1
                y = np.arange(len(names)) + (2*k + j - 1.5)*0.17
                ax.errorbar(r.delta/u, y, xerr=[(r.delta - r.lo)/u, (r.hi - r.delta)/u], fmt='o', color=col, mfc=col if j else 'white', ms=4, label=f'{lab}, {cal}')
        ax.axvline(0, color='0.6', lw=0.8)
        ax.set_title('New infections (thousands)' if q == 'new_infections' else q.replace('_', ' ') + ' (points)', fontsize=10)
    axes[0].set_yticks(range(len(names)), names)
    axes[0].invert_yaxis()
    axes[-1].legend(fontsize=7)
    fig.suptitle(f'Analysis 29, {year}: paired Δ (95% CI over 48 cells) of each step; open uncalibrated, filled compensated')
    fig.tight_layout()
    fig.savefig(OUT / f'steps_{year}.png', dpi=120)


if __name__ == '__main__':
    cmd = sys.argv[1]
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    dict(fit=lambda: fit(n), runs=lambda: runs(n), tables=tables)[cmd]()

"""
Analysis 28: tier 2's compensated refit, on analysis 24's hybrids (see README.md). Run detached, with Starsim and
STIsim on PYTHONPATH:

    PYTHONNOUSERSITE=1 PYTHONPATH=/tmp/ss-nov16:/tmp/sti-pr conda run -n hp_rc3 python run.py fit [CORES]
    ... run.py runs [CORES]     # uncalibrated and compensated, 3 pairs x 16 seeds, to 2025
    ... run.py tables           # outputs/*.csv and outputs/report.txt
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from common import swaps # noqa: E402
from common.swaps import refit # noqa: E402

OUT = HERE / 'outputs'
E = dict(D='emod', RN='emod', V='emod', C='emod')
OPT = dict(D='optima', S='optima', T='optima', H='optima', C='optima')
HYBRIDS = dict(emod=E, emod_optC=dict(E, C='optima'), optima=OPT, optima_emodC=dict(OPT, C='emod'))
LABEL = {swaps.name(h): k for k, h in HYBRIDS.items()}
CONFIG = dict(hybrids=list(HYBRIDS.values()), pairs=dict(emod=[0, 25, 50], optima=[None]*3), seeds=16, stop=2025,
              models=dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py'), burnin=False) # No burn-ins saved: the disk is full
FIT_SEEDS = 3
YEARS = [2020, 2024]
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted'] # Figure 3A (D8): % of sexual transmissions by the source's status
Q = ['new_infections', 'sexual'] + SHARES + ['plhiv', 'art_coverage']


def fit(cores=60):
    OUT.mkdir(exist_ok=True)
    fits = refit.refit(CONFIG, cores=cores, seeds=FIT_SEEDS)
    fits.insert(0, 'hybrid', fits.name.map(LABEL))
    (OUT / 'fits.json').write_text(json.dumps(fits.to_dict('records'), indent=1, default=float))
    fits.drop(columns=['history']).to_csv(OUT / 'fits.csv', index=False)
    print(fits.drop(columns=['history', 'name', 'key']).round(3).to_string(), flush=True)


def fits():
    return pd.DataFrame(json.loads((OUT / 'fits.json').read_text()))


def alt_fits(variant='no_mphia'):
    """ The fits with the knobs re-optimised under another score (sensitivity.py; provisional, for the secondary arm) """
    f = fits()
    s = pd.read_csv(OUT / 'sensitivity.csv').query('score_variant == @variant').set_index(['hybrid', 'key'])
    idx = pd.MultiIndex.from_arrays([f.hybrid, f.key])
    f['beta'], f['art_uptake'], f['score'] = (s[c].reindex(idx).to_numpy() for c in ('beta', 'art_uptake', 'emulated_score'))
    assert f[['beta', 'art_uptake']].notna().all().all()
    return f


def arms():
    """ Uncalibrated; compensated (the refit); and compensated with the knobs fitted without the MPHIA part (sensitivity) """
    return [('uncalibrated', CONFIG), ('compensated', refit.compensated(CONFIG, fits())), ('compensated_no_mphia', refit.compensated(CONFIG, alt_fits()))]


def runs(cores=60):
    for label, cfg in arms():
        rows = swaps.run(cfg, cores=cores)
        print(label, len(rows), 'runs,', sum(bool(r['error']) for r in rows), 'errors', flush=True)


# %% Tables

def ci(x):
    """ Mean and 95% t interval """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    m, se = x.mean(), x.std(ddof=1)/np.sqrt(len(x))
    h = stats.t.ppf(0.975, len(x) - 1)*se
    return m, m - h, m + h


def scales():
    """ People per agent: EMOD′'s SCALE; Optima′'s modules, its 1990 population over the agents (as sim.pop_scale) """
    oc = swaps.load_model('optima', CONFIG['models']['optima'])
    import modules as om # noqa: E402 (Optima′'s folder is on the path)
    return dict(emod=100, optima=om.ref().raw['people'][:, :, 0].sum()/oc.N_AGENTS)


def cells(cfg, arm):
    """ One row per hybrid, cell and year of the quantities: counts in people, shares in % """
    df = swaps.load(cfg)
    sc = scales()
    rows = []
    for (name, cell), d in df.groupby(['name', 'cell']):
        y = d.set_index('year')
        s = sc[d.D.iloc[0]]
        q = pd.DataFrame(dict(new_infections=y.new_infections*s, sexual=y.tx_n*s, undiagnosed=100*y.tx_undiagnosed, diagnosed_naive=100*y.tx_diagnosed_naive,
                              on_art=100*(y.tx_art_lt6m + y.tx_art_supp + y.tx_art_nonsupp), interrupted=100*y.tx_interrupted,
                              plhiv=y.plhiv*s, art_coverage=100*y.art_coverage))
        for yr in YEARS:
            rows.append(dict(arm=arm, hybrid=LABEL[name], cell=cell, pair=d.pair.iloc[0], seed=d.seed.iloc[0], beta=d.beta.iloc[0], art_uptake=d.art_uptake.iloc[0], year=yr, **q.loc[yr]))
    return pd.DataFrame(rows)


def quality(cfg, arm):
    """ The refit's score (and its parts) of each hybrid and pair's seed mean, at its knobs, and the stopping rule's checks """
    t = refit.targets()
    df = swaps.load(cfg, targets=True)
    rows = []
    for (name, pair), d in df.groupby(['name', 'pair']):
        v = d.reindex(columns=t.index).mean()
        parts = refit.score(dict(v), t, by_part=True)
        a, m, p = (t[t.part == k] for k in ('art_unaids', 'mphia', 'plhiv'))
        rows.append(dict(arm=arm, hybrid=LABEL[name], pair=pair, beta=d.beta.iloc[0], art_uptake=d.art_uptake.iloc[0], seeds=len(d),
                         score=float(np.mean(list(parts.values()))), **{f'score_{k}': x for k, x in parts.items()},
                         art_unaids_within_10pts=bool(((v[a.index] - a.value).abs() <= 0.1).all()),
                         mphia_within_ci=int(((v[m.index] >= m.lower) & (v[m.index] <= m.upper)).sum()),
                         plhiv_within_1_5=bool(((v[p.index] >= p.value/1.5) & (v[p.index] <= p.value*1.5)).all())))
    return pd.DataFrame(rows)


def paired(c, a, b, label):
    """ Paired Δ (a − b) by cell, per year and quantity, for each arm; and compensated − uncalibrated """
    rows = []
    for yr in YEARS:
        x = {}
        for arm in c.arm.unique():
            g = c[(c.arm == arm) & (c.year == yr)].set_index(['cell', 'hybrid'])
            x[arm] = g.xs(a, level='hybrid')[Q] - g.xs(b, level='hybrid')[Q]
        for arm in [k for k in x if k.startswith('compensated')]:
            x[arm.replace('compensated', 'absorbed')] = x[arm] - x['uncalibrated']
        for arm, d in x.items():
            for q in Q:
                m, lo, hi = ci(d[q])
                rows.append(dict(comparison=label, year=yr, arm=arm, quantity=q, delta=m, lo=lo, hi=hi, cells=int(d[q].notna().sum())))
    return pd.DataFrame(rows)


def tables():
    c = pd.concat([cells(cfg, arm) for arm, cfg in arms()], ignore_index=True)
    c.to_csv(OUT / 'cells.csv', index=False)
    qual = pd.concat([quality(cfg, arm) for arm, cfg in arms()], ignore_index=True)
    qual.to_csv(OUT / 'quality.csv', index=False)
    levels = c.groupby(['arm', 'hybrid', 'year'])[Q].mean().reset_index()
    levels.to_csv(OUT / 'levels.csv', index=False)
    d = pd.concat([paired(c, 'emod_optC', 'emod', "Optima's C into EMOD′"), paired(c, 'optima_emodC', 'optima', "EMOD's C into Optima′"),
                   paired(c, 'optima', 'emod', 'Gap: Optima′ − EMOD′')], ignore_index=True)
    # Each endpoint's refit against itself (calibration choices)
    for h in ('emod', 'optima'):
        for yr in YEARS:
            g = c[(c.year == yr) & (c.hybrid == h)].set_index(['cell', 'arm'])
            x = g.xs('compensated', level='arm')[Q] - g.xs('uncalibrated', level='arm')[Q]
            for q in Q:
                m, lo, hi = ci(x[q])
                d = pd.concat([d, pd.DataFrame([dict(comparison=f'Refit of {h}', year=yr, arm='refit', quantity=q, delta=m, lo=lo, hi=hi, cells=len(x))])], ignore_index=True)
    d.to_csv(OUT / 'deltas.csv', index=False)
    f = fits()
    with open(OUT / 'report.txt', 'w') as fh:
        def w(s=''):
            print(s)
            fh.write(s + '\n')
        w('Fitted knobs (refit: emulated score at the fit)')
        w(f.drop(columns=['history', 'name', 'key']).round(3).to_string())
        w('\nFit quality (16-seed means at the knobs)')
        w(qual.round(3).to_string())
        w('\nLevels (means over cells)')
        w(levels.round(1).to_string())
        w('\nPaired deltas')
        w(d.round(2).to_string())


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'fit':
        fit(int(sys.argv[2]) if len(sys.argv) > 2 else 60)
    elif cmd == 'runs':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 60)
    elif cmd == 'tables':
        tables()

"""
Analysis 40: newborns' common random numbers. See README.md.

    python repro.py [fetal]   # minimal reproduction (ss.Pregnancy + ss.Deaths, one arm with extra deaths)
    python run.py arms        # analysis 14's swap (C = hivsim vs hivsim_cx), SEEDS seeds, with whichever Starsim is imported:
                              #   the installed 4.0.1 -> outputs/*_before.csv.gz; PYTHONPATH=<starsim with the fix> -> *_after.csv.gz
    python run.py net         # the network figures' two hybrids (RN = hivsim vs emod, D = hivsim, V = C = emod), 4 seeds: newborns' pairing only
    python run.py analyse     # outputs/vrf.csv, outputs/newborns.csv

The sims are built with the runner's build() but run here, not through swaps.run(): the runner's hybrid IDs don't hash
Starsim's code, so runs with the patched Starsim must not go into raw_results/swaps/.
"""
import sys
from pathlib import Path
from multiprocessing import Pool
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
repo = here.parents[1]
sys.path.insert(0, str(repo))

OUT = here / 'outputs'
SEEDS = 60
CORES = 8
YEARS = [2000, 2010, 2020, 2024]
MEASURES = ['pop', 'plhiv', 'new_infections', 'hiv_deaths', 'art_coverage', 'share_deaths_on_art', 'incidence_15_49_f', 'incidence_15_49_m',
            'tx_undiagnosed', 'tx_diagnosed_naive', 'tx_art_supp', 'tx_art_nonsupp', 'tx_interrupted']


def tag():
    import starsim as ss
    return 'before' if 'site-packages' in ss.__file__ else 'after'


def newborn_recorder():
    """ An analyzer: every agent made after the start (newborns, or fetuses at conception), when made: mother, step, sex, slot. Draws nothing """
    import starsim as ss
    class Newborns(ss.Analyzer):
        def init_post(a):
            super().init_post()
            a.seen, a.rows = a.sim.people.uid.len_used, []
        def step(a):
            ppl = a.sim.people
            n = ppl.uid.len_used
            new = np.arange(a.seen, n)
            a.seen = n
            slots = ppl.slot_raw()
            a.rows.append(pd.DataFrame(dict(ti=a.ti, mother=ppl.parent.raw[new], female=ppl.female.raw[new],
                                            slot=new if slots is None else slots[new])))
    return Newborns(name='newborns')


def one(seed):
    import importlib.util
    spec = importlib.util.spec_from_file_location('a14', repo / 'analyses' / '14_crn_check' / 'run.py') # Analysis 14's config and hybrids
    a14 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(a14)
    from common import swaps, outputs
    cell = next(c for c in swaps.cells(a14.CONFIG) if c['seed'] == seed)
    yearly, born = [], {}
    for arm in ('base', 'swap'):
        sim = swaps.build(a14.HYBRIDS[arm], cell, a14.CONFIG)
        sim.pars.analyzers = list(sim.pars.analyzers) + [newborn_recorder()]
        sim.run()
        yearly.append(outputs.yearly(sim.analyzers.outputs).assign(arm=arm, seed=seed))
        b = pd.concat(sim.analyzers.newborns.rows)
        b = b[b.mother >= 0]
        b['k'] = b.groupby(['ti', 'mother']).cumcount()
        born[arm] = b
    m = born['base'].merge(born['swap'], on=['ti', 'mother', 'k'], suffixes=('_a', '_b'))
    m['decade'] = ((1985 + m.ti/12)//10*10).astype(int) # Monthly steps from 1985
    nb = m.groupby('decade').apply(lambda d: pd.Series(dict(matched=len(d), same_sex=(d.female_a == d.female_b).mean(), same_slot=(d.slot_a == d.slot_b).mean())), include_groups=False)
    nb = nb.reset_index().assign(seed=seed, births_base=len(born['base']), births_swap=len(born['swap']))
    return pd.concat(yearly), nb


NET = [dict(D='hivsim', RN='hivsim', V='emod', C='emod'), dict(D='hivsim', RN='emod', V='emod', C='emod')] # The network figures' two arms (docs/interim/networks)
NET_CONFIG = dict(hybrids=NET, pairs=dict(hivsim=[0], emod=[0]), seeds=4, stop=2015)


def net_one(seed):
    """ The network figures' two hybrids: newborns matched by (mother, step), as in one() """
    from common import swaps
    cell = next(c for c in swaps.cells(NET_CONFIG) if c['seed'] == seed)
    born = []
    for choice in NET:
        sim = swaps.build(choice, cell, NET_CONFIG)
        sim.pars.analyzers = list(sim.pars.analyzers) + [newborn_recorder()]
        sim.run()
        b = pd.concat(sim.analyzers.newborns.rows)
        b = b[b.mother >= 0]
        b['k'] = b.groupby(['ti', 'mother']).cumcount()
        born.append(b)
    m = born[0].merge(born[1], on=['ti', 'mother', 'k'], suffixes=('_a', '_b'))
    return dict(seed=seed, births_a=len(born[0]), births_b=len(born[1]), matched=len(m), same_sex=(m.female_a == m.female_b).mean(), same_slot=(m.slot_a == m.slot_b).mean())


def net():
    with Pool(4, maxtasksperchild=1) as pool:
        res = pool.map(net_one, range(1, NET_CONFIG['seeds'] + 1))
    df = pd.DataFrame(res).assign(starsim=tag())
    df.to_csv(OUT / f'net_newborns_{tag()}.csv', index=False)
    print(df.to_string())


def arms():
    k = tag()
    with Pool(CORES, maxtasksperchild=1) as pool:
        res = pool.map(one, range(1, SEEDS + 1))
    OUT.mkdir(exist_ok=True)
    pd.concat([r[0] for r in res]).to_csv(OUT / f'yearly_{k}.csv.gz', index=False)
    pd.concat([r[1] for r in res]).to_csv(OUT / f'newborns_{k}.csv', index=False)
    print(k, 'done')


def vrf(base, swap, rng, n_boot=2000):
    """ var(unpaired Δ) / var(paired Δ), with a 95% bootstrap interval over seeds """
    d = swap - base
    def f(i):
        vp = np.var(d[i], ddof=1)
        return (np.var(base[i], ddof=1) + np.var(swap[i], ddof=1))/vp if vp > 0 else np.inf
    boots = [f(rng.integers(len(d), size=len(d))) for _ in range(n_boot)]
    return f(np.arange(len(d))), *np.percentile(boots, [2.5, 97.5]), np.var(d, ddof=1)


def analyse():
    rng = np.random.default_rng(0)
    rows = []
    for k in ('before', 'after'):
        y = pd.read_csv(OUT / f'yearly_{k}.csv.gz')
        for year in YEARS:
            w = y[y.year == year].pivot(index='seed', columns='arm')
            for m in MEASURES:
                if m not in y.columns:
                    continue
                b, s = w[m]['base'].to_numpy(float), w[m]['swap'].to_numpy(float)
                ok = np.isfinite(b) & np.isfinite(s)
                if ok.sum() < 5:
                    continue
                v, lo, hi, vp = vrf(b[ok], s[ok], rng)
                rows.append(dict(starsim=k, year=year, measure=m, vrf=v, lo=lo, hi=hi, var_paired=vp, mean_delta=np.mean(s[ok] - b[ok]), n=ok.sum()))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / 'vrf.csv', index=False)
    wide = df.pivot_table(index=['measure', 'year'], columns='starsim', values=['vrf', 'var_paired'])
    wide[('ratio', 'var_paired before/after')] = wide[('var_paired', 'before')]/wide[('var_paired', 'after')]
    print(wide.round(2).to_string())
    nb = pd.concat([pd.read_csv(OUT / f'newborns_{k}.csv').assign(starsim=k) for k in ('before', 'after')])
    s = nb.groupby(['starsim', 'decade']).apply(lambda d: pd.Series(dict(matched=d.matched.sum(), same_sex=np.average(d.same_sex, weights=d.matched),
                                                                        same_slot=np.average(d.same_slot, weights=d.matched))), include_groups=False)
    s.to_csv(OUT / 'newborns.csv')
    print(s.round(3).to_string())


if __name__ == '__main__':
    dict(arms=arms, net=net, analyse=analyse)[sys.argv[1]]()

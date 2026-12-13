"""
Analysis 34: Optima′ level 2 (its acts as a network of one-off contacts) against level 1 (Optima's average force of
infection), both from components.make_sim(); see README.md.

    python run.py one ARM SEED [N]      # One run: ARM 'level1' or 'level2'
    python run.py sweep CORES SEEDS N   # Every run not yet stored, both arms, seeds 1..SEEDS, in a pool
    python run.py tables N              # Level 2 against level 1, by year: outputs/compare_N.txt, outputs/by_year_N.csv
"""
import os
for k in ('RAYON_NUM_THREADS', 'NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import sys
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import sciris as sc

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
OPT = REPO / 'models' / 'optima' / 'v4'
sys.path[:0] = [str(REPO), str(OPT)]
import starsim as ss # noqa: E402

OUT, LOGS, RUNS = HERE / 'outputs', HERE / 'logs', HERE / 'outputs' / 'runs'
STOP = 2021
COUNTS = ['pop', 'plhiv', 'diagnosed', 'on_art', 'suppressed', 'new_infections', 'hiv_deaths', 'sexual']
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art_tx', 'interrupted'] # Figure 3A (D8): sexual transmissions by the source's status, %
GROUPS = dict(FSW=['FSW'], clients=['Clients'], MSM=['MSM'], F15_24=['F15-19', 'F20-24'], M15_24=['M15-19', 'M20-24'],
              F25_49=[f'F{a}-{a+4}' for a in range(25, 50, 5)], M25_49=[f'M{a}-{a+4}' for a in range(25, 50, 5)])
PREV = [f'prev_{g}' for g in GROUPS]


class Prevalence(ss.Analyzer):
    """ HIV prevalence (%) by group of Optima populations, at the step nearest each whole year """
    def __init__(self, name='prevalence', **kwargs):
        super().__init__(name=name, **kwargs)
        self.rows = {}
        return

    def init_post(self):
        super().init_post()
        import poplabel as pl
        self.group = np.full(len(pl.POPS), -1)
        for i, pops in enumerate(GROUPS.values()):
            self.group[[pl.POPS.index(p) for p in pops]] = i
        return

    def step(self):
        year = self.t.now('year')
        y = int(np.round(year))
        if abs(year - y) < 0.5*self.t.dt_year - 1e-9 and y not in self.rows:
            ppl = self.sim.people
            au = ppl.auids
            au = au[(ppl.ti_dead.raw[au] != self.ti) & (ppl.ti_removed.raw[au] != self.ti)]
            g = self.group[ppl.optima_pop.raw[au]]
            inf = self.sim.diseases.hiv.infected.raw[au]
            m = g >= 0
            n = np.bincount(g[m], minlength=len(GROUPS))
            self.rows[y] = 100*np.bincount(g[m], weights=inf[m], minlength=len(GROUPS))/np.maximum(n, 1)
        return


def make(arm, seed, n):
    import components as oc
    return oc.make_sim(seed=seed, stop=STOP, n_agents=n, network=arm == 'level2', analyzers=[Prevalence()])


def extract(sim):
    from common.outputs import yearly
    o = sim.analyzers.outputs
    y = yearly(o).set_index('year')
    out = pd.DataFrame(index=y.index)
    for c in COUNTS[:-1]:
        out[c] = y[c]*o.scale
    out['sexual'] = y.tx_n*o.scale
    out['undiagnosed'] = 100*y.tx_undiagnosed
    out['diagnosed_naive'] = 100*y.tx_diagnosed_naive
    out['on_art_tx'] = 100*(y.tx_art_lt6m + y.tx_art_supp + y.tx_art_nonsupp)
    out['interrupted'] = 100*y.tx_interrupted
    pr = pd.DataFrame(sim.analyzers.prevalence.rows, index=PREV).T # The step nearest 1 Jan of each year: the end of the year before
    pr.index = pr.index - 1
    return out.join(pr)


def run_one(arm, seed, n):
    RUNS.mkdir(parents=True, exist_ok=True)
    T = sc.timer()
    sim = make(arm, seed, n)
    sim.run()
    out = sc.objdict(yearly=extract(sim), arm=arm, seed=seed, n_agents=n, time=T.toc(output=True), final_agents=len(sim.people.auids))
    sc.save(RUNS / f'{arm}_{n}_{seed}.obj', out)
    print(f'{arm} seed {seed}, {n} agents: {out.time:.0f} s', flush=True)
    return out


def _job(job):
    arm, seed, n = job
    if (RUNS / f'{arm}_{n}_{seed}.obj').exists():
        return arm, seed, 'stored'
    LOGS.mkdir(exist_ok=True)
    with open(LOGS / f'{arm}_{n}_{seed}.log', 'w') as f:
        r = subprocess.run([sys.executable, __file__, 'one', arm, str(seed), str(n)], stdout=f, stderr=subprocess.STDOUT)
    return arm, seed, r.returncode


def sweep(cores, seeds, n):
    from multiprocessing import Pool
    jobs = [(a, s, n) for s in range(1, seeds + 1) for a in ('level1', 'level2')]
    with Pool(cores) as pool:
        for arm, seed, rc in pool.imap_unordered(_job, jobs):
            print(arm, seed, rc, flush=True)


def welch(a, b):
    """ a − b, its SE, z, two-sided p (Welch), and the ratio of SDs with the F test's p """
    from scipy import stats
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1), b.var(ddof=1)
    se = np.sqrt(va/len(a) + vb/len(b))
    d = a.mean() - b.mean()
    t = d/se if se > 0 else 0.0
    df = (va/len(a) + vb/len(b))**2/((va/len(a))**2/(len(a) - 1) + (vb/len(b))**2/(len(b) - 1)) if se > 0 else 1
    p = 2*stats.t.sf(abs(t), df)
    f = va/vb if vb > 0 else np.nan
    pf = 2*min(stats.f.sf(f, len(a) - 1, len(b) - 1), stats.f.cdf(f, len(a) - 1, len(b) - 1)) if np.isfinite(f) else np.nan
    return d, se, t, p, np.sqrt(f), pf


def tables(n, start=2000, end=2020):
    load = lambda arm: [sc.load(f) for f in sorted(RUNS.glob(f'{arm}_{n}_*.obj'), key=lambda f: int(f.stem.split('_')[-1]))]
    l1, l2 = load('level1'), load('level2')
    years = [y for y in l1[0].yearly.index if start <= y <= end]
    lines = [f'Level 2 ({len(l2)} seeds) against level 1 ({len(l1)} seeds), {n:,} agents in 1990; years {years[0]}-{years[-1]}',
             f'Run time: level 1 {np.mean([r.time for r in l1]):.0f} s, level 2 {np.mean([r.time for r in l2]):.0f} s (mean per run)', '',
             'Per output: mean over years of (level 2 mean / level 1 mean − 1) in % (shares and prevalence: difference in points), its largest |value|,',
             'mean z (Welch), years with z > 0, years with p < 0.05 (about 5% expected by chance) and the smallest p; SD ratio (level 2/level 1), mean, and years with F-test p < 0.05; SE of the difference', '',
             f'{"output":16s}{"mean Δ":>9s}{"max |Δ|":>9s}{"mean z":>8s}{"z>0":>6s}{"p<.05":>7s}{"min p":>8s}{"SD ratio":>9s}{"F p<.05":>8s}{"SE":>7s}']
    rows = []
    for q in COUNTS + SHARES + PREV:
        A = np.array([r.yearly.loc[years, q] for r in l2])
        B = np.array([r.yearly.loc[years, q] for r in l1])
        st = np.array([welch(A[:, i], B[:, i]) for i in range(len(years))])
        pts = q in SHARES or q in PREV
        rel = st[:, 0] if pts else 100*st[:, 0]/B.mean(0)
        se = st[:, 1] if pts else 100*st[:, 1]/B.mean(0)
        for i, y in enumerate(years):
            rows.append(dict(output=q, year=y, level2=A[:, i].mean(), level1=B[:, i].mean(), diff=st[i, 0], rel=rel[i], z=st[i, 2], p=st[i, 3], sd_ratio=st[i, 4], p_sd=st[i, 5]))
        lines.append(f'{q:16s}{rel.mean():9.2f}{np.abs(rel).max():9.2f}{st[:, 2].mean():8.2f}{(st[:, 2] > 0).sum():3d}/{len(years):<2d}{(st[:, 3] < 0.05).sum():4d}/{len(years):<2d}{st[:, 3].min():8.3f}{np.nanmean(st[:, 4]):9.2f}{(st[:, 5] < 0.05).sum():5d}/{len(years):<2d}{se.mean():7.2f}')
    lines += ['', '(counts: % of level 1; shares and prevalence: points)', '', 'Selected years: level 1 mean ± SE | level 2 mean ± SE']
    for q in COUNTS + SHARES + PREV:
        s = []
        for y in [2000, 2005, 2010, 2015, 2020]:
            a = np.array([r.yearly.loc[y, q] for r in l2]); b = np.array([r.yearly.loc[y, q] for r in l1])
            fmt = (lambda v: f'{v:.2f}') if (q in SHARES or q in PREV) else (lambda v: f'{v:,.0f}')
            s.append(f'{y}: {fmt(b.mean())}±{fmt(b.std(ddof=1)/np.sqrt(len(b)))} | {fmt(a.mean())}±{fmt(a.std(ddof=1)/np.sqrt(len(a)))}')
        lines.append(f'  {q:15s} ' + '  '.join(s))
    text = '\n'.join(lines)
    print(text)
    OUT.mkdir(exist_ok=True)
    (OUT / f'compare_{n}.txt').write_text(text + '\n')
    pd.DataFrame(rows).to_csv(OUT / f'by_year_{n}.csv', index=False)


if __name__ == '__main__':
    cmd, a = sys.argv[1], sys.argv[2:]
    if cmd == 'one':
        run_one(a[0], int(a[1]), int(a[2]))
    elif cmd == 'sweep':
        sweep(int(a[0]), int(a[1]), int(a[2]))
    elif cmd == 'tables':
        tables(int(a[0]))

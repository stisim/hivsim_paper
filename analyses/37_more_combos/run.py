"""
Analysis 37: more of the swap lattice between EMOD′ and Optima′: seeding (S) and transmission (T) both ways, with C+H
and (into Optima′) N, at analysis 33/36's cells. See README.md. Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python.

    python run.py measure CORES         # EMOD′'s own runs to 1990 (analysis 33's cells) with measured_state.State: raw_results/a37_state
    python run.py state                 # models/optima/v4/emod_state_1990.csv, and outputs/state_checks.txt
    python run.py smoke DIR ARM STOP    # one arm (DIR emod or optima), cell p0_s1, to STOP
    python run.py runs DIR CORES [ARMS] # a direction's arms (comma-separated; default all), uncalibrated: raw_results/swaps_a37
    python run.py refit DIR CORES [ARMS [SEEDS]] # their knobs refitted by pair (SEEDS per design point, default 3): outputs/fits_DIR.json (merged)
    python run.py comp DIR CORES [ARMS] # the arms at their fitted knobs (compensated)
    python run.py pilot CORES           # every arm both ways, first seed of each pair (3 cells)
    python run.py check                 # arms already run in analyses 33 and 36: identical here (outputs/prior_check.txt)
    python run.py tables                # outputs/cells.csv, shapley.csv, report.txt
"""
import os
for k in ('NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'RAYON_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import sys
import time
import json
import itertools
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
EMOD, OPT = REPO / 'models' / 'emod' / 'v4', REPO / 'models' / 'optima' / 'v4'
sys.path.insert(0, str(REPO))
OUT = HERE / 'outputs'
STATE = REPO / 'raw_results' / 'a37_state'
STORE = REPO / 'raw_results' / 'swaps_a37'
PIDS, SEEDS, END = [0, 25, 50], 16, 2025 # Analysis 33's cells: EMOD′ sets × seeds, to 2025
MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py')
DIRECTIONS = ['emod', 'optima']


def cells(seeds=SEEDS):
    from common import swaps
    return swaps.cells(dict(pairs={'emod': PIDS}, seeds=seeds))


# %% 1. EMOD′'s 1990 state on Optima's populations (EMOD′'s S into Optima′)

def measure_one(cell):
    sys.path.insert(0, str(EMOD))
    sys.path.append(str(OPT)) # After EMOD′'s folder (both have an extract_cascade)
    import components as ec
    import measured_state as ms
    f = STATE / f'{cell["cell"]}.npz'
    if f.exists():
        return cell['cell'], 'stored'
    T = time.time()
    sim = ec.make_sim(ec.pars(cell['pids']['emod']), seed=cell['seed'], stop=1990.5, analyzers=[ms.State()])
    sim.run()
    a = sim.analyzers.state
    np.savez_compressed(STATE / f'{cell["cell"]}.tmp.npz', pid=cell['pids']['emod'], seed=cell['seed'], counts=a.counts, sti=a.sti, n=a.n, at=a.measured_at)
    os.replace(STATE / f'{cell["cell"]}.tmp.npz', f)
    return cell['cell'], f'{time.time() - T:.0f} s'


def measure(cores):
    import multiprocessing
    STATE.mkdir(parents=True, exist_ok=True)
    with multiprocessing.get_context('forkserver').Pool(cores) as pool:
        for c, msg in pool.imap_unordered(measure_one, cells()):
            print(c, msg, flush=True)


def state_table():
    sys.path.append(str(OPT))
    import measured_state as ms
    import poplabel as pl
    import modules as om
    runs = {}
    for f in sorted(STATE.glob('*.npz')):
        z = dict(np.load(f))
        runs.setdefault(int(z['pid']), []).append((z['counts'], z['sti'], z['n']))
    df = ms.table(runs)
    df.to_csv(ms.TABLE, index=False, float_format='%.6g')
    r = om.ref()
    assert [s for s in r.settings['statelabels']] == ms.STATES, 'Optima\'s state labels differ from measured_state.STATES'
    p0 = r.raw['people'][:, :, 0]
    L = [f'EMOD′\'s state at the end of 1989 (measured at {float(np.load(sorted(STATE.glob("*.npz"))[0])["at"]):.3f}) on Optima\'s populations: {sum(len(v) for v in runs.values())} runs; table {ms.TABLE.relative_to(REPO)}, {len(df)} rows', '']
    L.append('Prevalence (all ages, %) and share of PLHIV by place, EMOD′ by set and pooled, and Optima\'s own 1990 state')
    places = ['undx', 'dx', 'care', 'lost', 'usvl', 'svl']
    def summary(shares, n):
        cnt = shares*n[None, :]
        inf = cnt[2:].sum()
        by = {p: sum(cnt[ms.STATES.index(f'{p}-{b}')].sum() for b in ms.CD4)/inf for p in places}
        return 100*inf/n.sum(), by, cnt
    adult = [pl.POPS.index(q) for q in ['FSW', 'Clients'] + [f'{x}{a}-{a+4}' for a in range(15, 50, 5) for x in 'FM']]
    for s in [str(p) for p in PIDS] + ['all']:
        sh, sti = ms.load(s)
        n = df[(df.set == s)].groupby('pop').n.first().reindex(pl.POPS).fillna(0).to_numpy()
        prev, by, cnt = summary(sh, n)
        fsw = 100*cnt[2:, pl.FSW].sum()/max(n[pl.FSW], 1)
        L.append(f'  EMOD′ set {s:>3s}: prevalence {prev:5.2f}%, FSW {fsw:5.1f}%; ' + ', '.join(f'{p} {100*v:.1f}%' for p, v in by.items()) + f'; STI flag among 15-49 {100*np.average(sti[adult], weights=n[adult]):.1f}%')
    n0 = p0.sum(axis=0)
    prev, by, cnt = summary(p0/n0, n0)
    L.append(f'  Optima\'s own:    prevalence {prev:5.2f}%, FSW {100*cnt[2:, pl.FSW].sum()/n0[pl.FSW]:5.1f}%; ' + ', '.join(f'{p} {100*v:.1f}%' for p, v in by.items()))
    L += ['', 'Prevalence by population (%), EMOD′ pooled | Optima; STI flag share (EMOD′ pooled, %)']
    sh, sti = ms.load('all')
    for i, p in enumerate(pl.POPS):
        L.append(f'  {p:8s} {100*(1 - sh[:2, i].sum()):6.2f} | {100*p0[2:, i].sum()/max(n0[i], 1e-300):6.2f}   STI {100*sti[i]:5.1f}')
    OUT.mkdir(exist_ok=True)
    (OUT / 'state_checks.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


# %% 2. The arms

E = dict(D='emod', RN='emod', S='emod', T='emod', H='emod', C='emod')
O = dict(D='optima', N='optima', S='optima', T='optima', H='optima', C='optima', network=True) # Level 2 (analysis 34, 36)
UNITS = dict(emod=['CH', 'S', 'T'], optima=['CH', 'N', 'S', 'T'])


def arm_choice(direction, arm):
    """ The hybrid of an arm: `own`, or the units swapped (CH: C and H; N: EMOD′'s measured mixing; S; T), e.g. `CHST` """
    base, other = (E, 'optima') if direction == 'emod' else (O, 'emod')
    c = dict(base)
    for u in parse(direction, arm):
        if u == 'N':
            c['mixing'] = 'emod'
        else:
            for s in ('C', 'H') if u == 'CH' else (u,):
                c[s] = other
    return c


def parse(direction, arm):
    if arm == 'own':
        return []
    units, rest = [], arm
    for u in UNITS[direction]:
        if rest.startswith(u):
            units.append(u)
            rest = rest[len(u):]
    assert not rest, f'Unknown arm {arm!r} for {direction}'
    return units


def arms(direction):
    """ Every subset of the direction's units, in lattice order (own first) """
    u = UNITS[direction]
    return [''.join(s) or 'own' for k in range(len(u) + 1) for s in itertools.combinations(u, k)]


def config(direction, arm_list=None, seeds=SEEDS):
    a = arm_list or arms(direction)
    return dict(hybrids=[arm_choice(direction, x) for x in a], arms=list(a), pairs={'emod': PIDS}, seeds=seeds, stop=END, models=MODELS, burnin=False)


def fits_file(direction):
    return OUT / f'fits_{direction}.json'


def calibrated(direction, arm_list=None, calibration='uncalibrated'):
    c = config(direction, arm_list)
    if calibration == 'compensated':
        from common.swaps import refit
        f = pd.DataFrame(json.loads(fits_file(direction).read_text()))
        names = [swaps_name(h) for h in c['hybrids']]
        keep = [i for i, n in enumerate(names) if n in set(f.name)] # Arms with a fit
        c = dict(c, hybrids=[c['hybrids'][i] for i in keep], arms=[c['arms'][i] for i in keep])
        c = refit.compensated(c, f)
    return c


def swaps_name(choice):
    from common import swaps
    return swaps.name(choice)


def smoke(direction, arm, stop):
    from common import swaps
    from common.outputs import yearly
    c = config(direction, [arm])
    T = time.time()
    sim = swaps.build(c['hybrids'][0], swaps.cells(c)[0], dict(c, stop=stop)).run()
    y = yearly(sim.analyzers.outputs)
    print(y[[k for k in ['year', 'pop', 'plhiv', 'new_infections', 'tx_n', 'tx_undiagnosed', 'tx_diagnosed_naive', 'tx_interrupted'] if k in y]].to_string())
    print(swaps_name(c['hybrids'][0]), [type(d).__name__ for d in sim.diseases.values()], [type(i).__name__ for i in sim.interventions.values()], f'{time.time() - T:.0f} s')


def runs(direction, cores, arm_list=None, calibration='uncalibrated'):
    from common import swaps
    import starsim, stisim
    print(starsim.__version__, stisim.__version__, direction, calibration, arm_list, flush=True)
    T = time.time()
    rows = swaps.runner.run(calibrated(direction, arm_list, calibration), out=STORE, cores=cores)
    print(len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)
    for r in rows:
        if r['error']:
            print('  ', r['name'], r['cell'], r['error'], flush=True)


PRIOR = dict(emod=('33_release_furthest', dict(own='own', CH='CH')), optima=('36_network_swap', dict(own='own', N='N', CH='CH', CHN='CHN'))) # Arms already run: analysis, {our arm: its arm}


def pilot(cores):
    """ Every arm of both directions in the first seed of each pair (3 cells); their stored runs count for the full set """
    from common import swaps
    for d in DIRECTIONS:
        T = time.time()
        rows = swaps.runner.run(config(d, seeds=1), out=STORE, cores=cores)
        print(d, len(rows), 'runs,', sum(bool(r['error']) for r in rows), f'errors, {time.time() - T:.0f} s', flush=True)
        for r in rows:
            if r['error']:
                print('  ', r['name'], r['cell'], r['error'], flush=True)


def check():
    """ Arms already run in analyses 33 (into EMOD′) and 36 (into Optima′), rerun here on this code: identical, cell by
    cell, in 2020 and 2024 (catches the S and T swap's changes leaking into hybrids without them): outputs/prior_check.txt """
    L = []
    for d in DIRECTIONS:
        an, m = PRIOR[d]
        prior = pd.read_csv(REPO / 'analyses' / an / 'outputs' / 'cells.csv')
        prior = prior[(prior.calibration == 'uncalibrated') & prior.arm.isin(m.values())]
        if 'direction' in prior:
            prior = prior[prior.direction == d]
        ours = cells_of(d, 'uncalibrated')
        ours = ours[ours.year.isin(YEARS)]
        cols = ['new_infections', 'plhiv', 'on_art_n', 'hiv_deaths', 'diagnosed'] + SHARES
        for a, pa in m.items():
            x = ours[ours.arm == a].set_index(['cell', 'year'])[cols]
            y = prior[prior.arm == pa].set_index(['cell', 'year'])[cols].reindex(x.index)
            same = np.isclose(x.to_numpy(float), y.to_numpy(float), rtol=1e-12, atol=0, equal_nan=True).all(axis=1)
            L.append(f'{d} {a}: {int(same.sum())} of {len(same)} cell-years identical to analysis {an[:2]} ({x.index.get_level_values(0).nunique()} cells)')
    OUT.mkdir(exist_ok=True)
    (OUT / 'prior_check.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


def refit_arms(direction, cores, arm_list=None, seeds=3):
    """ Tier 2's refit (beta, art_uptake; common/swaps/refit.py) of the arms, by pair: merged into outputs/fits_<direction>.json """
    from common.swaps import refit
    T = time.time()
    fits = refit.refit(config(direction, arm_list), out=STORE, cores=cores, seeds=seeds)
    OUT.mkdir(exist_ok=True)
    f = fits_file(direction)
    old = pd.DataFrame(json.loads(f.read_text())) if f.exists() else pd.DataFrame()
    new = fits.drop(columns='history')
    if len(old):
        old = old[~old.name.isin(new.name)]
    allf = pd.concat([old, new], ignore_index=True)
    f.write_text(allf.to_json(orient='records', indent=1))
    print(new.to_string(), f'\n{time.time() - T:.0f} s', flush=True)


# %% 3. Tables

YEARS = [2020, 2024]
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']
Q = ['new_infections', 'plhiv', 'on_art_n', 'hiv_deaths'] + SHARES
NAMES = dict(new_infections='new infections', plhiv='PLHIV', on_art_n='on ART (n)', hiv_deaths='HIV deaths', undiagnosed='undiagnosed', diagnosed_naive='diagnosed never treated', on_art='on ART', interrupted='interrupted')


def t27():
    import importlib.util
    spec = importlib.util.spec_from_file_location('tables27', REPO / 'analyses' / '27_h_swap' / 'tables.py')
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.COUNTS = mod.COUNTS + ['on_art_n', 'hiv_deaths']
    return mod


def prior_cells(direction, calibration, have):
    """ Arms run before (PRIOR) from their analysis's cells.csv, where this store hasn't all 48 cells of them (`have`: {arm: cells}) """
    an, m = PRIOR[direction]
    p = pd.read_csv(REPO / 'analyses' / an / 'outputs' / 'cells.csv')
    p = p[(p.calibration == calibration) & p.arm.isin(m.values())]
    if 'direction' in p:
        p = p[p.direction == direction]
    inv = {v: k for k, v in m.items()}
    p = p.assign(arm=p.arm.map(inv))
    p = p[p.arm.map(lambda a: have.get(a, 0) < len(PIDS)*SEEDS)]
    return p.assign(direction=direction, prior=an[:2])


def cells_of(direction, calibration, prior=False):
    """ Every arm's runs in this store, per cell and year (t27.quantities); with `prior`, arms run before (PRIOR) from their tables where not all here """
    from common import swaps
    t = t27()
    cfg = calibrated(direction, None, calibration)
    df = swaps.runner.load(cfg, out=STORE) if cfg['hybrids'] else pd.DataFrame()
    if df.empty and not prior:
        return pd.DataFrame()
    names = {swaps.name(h): a for h, a in zip(cfg['hybrids'], cfg['arms'])}
    df['arm'] = df.name.map(names)
    scale = 100 if direction == 'emod' else t.optima_scale()
    rows = []
    for (arm, cell), d in (df.groupby(['arm', 'cell']) if len(df) else []):
        q = t.quantities(d[[c for c in d.columns if c not in ('arm', 'cell', 'name', 'hybrid', 'mixing', 'network') + tuple('DRNSTHCV') + ('RN',)]], scale)
        rows.append(q.reset_index().assign(arm=arm, cell=cell))
    c = pd.concat(rows, ignore_index=True).assign(direction=direction, calibration=calibration) if rows else pd.DataFrame()
    if prior and direction == 'optima': # Into EMOD′ every arm is run here (its compensated arms refitted here too)
        have = c.groupby('arm').cell.nunique().to_dict() if len(c) else {}
        p = prior_cells(direction, calibration, have)
        c = pd.concat([c[~c.arm.isin(p.arm.unique())] if len(c) else c, p.drop(columns=[k for k in ('took_off',) if k in p])], ignore_index=True)
    if calibration == 'compensated' and len(c): # A fit whose design runs all died out has no score (NaN targets): its pair is dropped from the direction, so the lattice stays paired
        f = pd.DataFrame(json.loads(fits_file(direction).read_text()))
        bad = sorted({p for _, r in f[f.score.isna()].iterrows() for p in r.pairs})
        if bad:
            print(f'{direction} compensated: pairs {bad} dropped (a fit failed: {sorted(set(f[f.score.isna()].name))})')
            c = c[~c.cell.str.match('|'.join(f'p{p}_' for p in bad))]
    took = c[c.year == 2020].set_index(['arm', 'cell']).prev.ge(t.TAKEOFF).rename('took_off')
    return c.join(took, on=['arm', 'cell'])


def shapley(w, units, q):
    """ Shapley values of each unit for quantity q, paired by cell: w is cells × arms (columns: arm names) """
    from math import factorial
    n = len(units)
    name = lambda s: ''.join(u for u in units if u in s) or 'own'
    out = {}
    for u in units:
        others = [x for x in units if x != u]
        tot = 0
        for k in range(n):
            for s in itertools.combinations(others, k):
                wgt = factorial(k)*factorial(n - k - 1)/factorial(n)
                tot = tot + wgt*(w[(q, name(set(s) | {u}))] - w[(q, name(set(s)))])
        out[u] = tot
    return out


def tables():
    t = t27()
    allc, shp, L = [], [], ['Analysis 37: more of the swap lattice between EMOD′ and Optima′ (S, T, with C+H, and N into Optima′)', '']
    for d in DIRECTIONS:
        for cal in ('uncalibrated', 'compensated'):
            if cal == 'compensated' and not fits_file(d).exists():
                continue
            c = cells_of(d, cal, prior=True)
            if c.empty:
                continue
            allc.append(c)
            L += [f'=== into {"EMOD′" if d == "emod" else "Optima′ (level 2)"}, {cal}: {c.cell.nunique()} cells ===']
            for y in YEARS:
                w = c[c.year == y].pivot_table(index='cell', columns='arm', values=Q, aggfunc='first')
                present = sorted(set(c.arm), key=arms(d).index)
                L.append(f'{y}: mean (95% t interval) over cells; arm − own paired' + ''.join(f'{NAMES[q]:>24s}' for q in Q))
                for a in present:
                    L.append(f'  {a:6s} {int(c[(c.arm == a) & (c.year == 2020)].took_off.sum()):2d}/{c[(c.arm == a) & (c.year == 2020)].cell.nunique():2d} took off' + ''.join(f'{t.level(w[(q, a)].mean(), q):>24s}' for q in Q))
                    if a != 'own':
                        L.append(f'  {"":6s} {"Δ":>16s}' + ''.join(f'{t.fmt(*t.ci(w[(q, a)] - w[(q, "own")])[:3], q):>24s}' for q in Q))
                if set(arms(d)) <= set(present):
                    sv = {q: shapley(w, UNITS[d], q) for q in Q}
                    L.append(f'  Shapley over {", ".join(UNITS[d])} (full lattice, paired): mean (95%)')
                    for u in UNITS[d]:
                        L.append(f'  {u:6s} {"":>16s}' + ''.join(f'{t.fmt(*t.ci(sv[q][u])[:3], q):>24s}' for q in Q))
                        for q in Q:
                            m, lo, hi, n = t.ci(sv[q][u])
                            shp.append(dict(direction=d, calibration=cal, year=y, unit=u, quantity=q, delta=m, lo=lo, hi=hi, n=n))
                L.append('')
    OUT.mkdir(exist_ok=True)
    cells = pd.concat(allc, ignore_index=True)
    cells[cells.year.isin(YEARS)].to_csv(OUT / 'cells.csv', index=False)
    pd.DataFrame(shp).to_csv(OUT / 'shapley.csv', index=False)
    (OUT / 'report.txt').write_text('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    cmd, a = sys.argv[1], sys.argv[2:]
    if cmd == 'measure':
        measure(int(a[0]))
    elif cmd == 'state':
        state_table()
    elif cmd == 'smoke':
        smoke(a[0], a[1], float(a[2]))
    elif cmd in ('runs', 'comp'):
        runs(a[0], int(a[1]), a[2].split(',') if len(a) > 2 else None, 'compensated' if cmd == 'comp' else 'uncalibrated')
    elif cmd == 'refit':
        refit_arms(a[0], int(a[1]), a[2].split(',') if len(a) > 2 else None, int(a[3]) if len(a) > 3 else 3)
    elif cmd == 'pilot':
        pilot(int(a[0]))
    elif cmd == 'check':
        check()
    elif cmd == 'tables':
        tables()

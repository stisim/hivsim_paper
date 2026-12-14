"""
Build the swap explorer's data and embed it in index.html (between the <script id="data"> tags).

    python tools/swap_explorer/build_data.py                 # from the committed tables
    python tools/swap_explorer/build_data.py --trajectories  # first refresh data/trajectories.csv from raw_results

Inputs (committed per-cell or per-hybrid tables; a missing file is skipped with a note):
- analyses/33_release_furthest/outputs/cells.csv: EMOD′ ↔ Optima′, arms own, C, H, C+H, both directions, uncalibrated and compensated.
- analyses/36_network_swap/outputs/cells.csv: into Optima′ (level 2 network), arms own, N, C+H, C+H+N and EMOD′'s own runs.
  Not on this branch yet; it is picked up as soon as the file exists.
- analyses/37_more_combos/outputs/cells.csv: S and T both ways, with C+H, and N into Optima′ (level 2); uncalibrated and compensated.
- analyses/16_hivsim_to_emod/outputs/means_fixed.csv: HIVsim → EMOD′ (fixed) path, means and 95% CIs per hybrid (no per-cell table).
- tools/swap_explorer/data/trajectories.csv: yearly series where stored runs exist (written by --trajectories).

To add a source: give its file and a function from (direction, arm) to the slot choice in SOURCES below.
Needs only pandas and numpy (any environment).
"""
import sys
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
HTML = HERE / 'index.html'
TRAJ = HERE / 'data' / 'trajectories.csv'
RAW = REPO.parent.parent.parent / 'raw_results' if '.claude' in REPO.parts else REPO / 'raw_results' # A worktree reads the main checkout's raw_results

SLOTS = ['D', 'RN', 'S', 'T', 'H', 'C']
E, O, HV = 'emod', 'optima', 'hivsim'
COUNTS = ['new_infections', 'plhiv', 'on_art_n', 'hiv_deaths']
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']
OTHER = ['art_coverage']
YEARS = [2020, 2024]


def full(m, **swapped):
    """ Every slot from model m, except those given """
    return {s: swapped.get(s, m) for s in SLOTS}


def other(m):
    return O if m == E else E


def a33_choice(direction, arm):
    b, x = direction, other(direction)
    return {'own': full(b), 'C': full(b, C=x), 'H': full(b, H=x), 'CH': full(b, C=x, H=x)}[arm]


def a36_choice(direction, arm):
    return {'own': full(O), 'N': full(O, RN=E), 'CH': full(O, C=E, H=E), 'CHN': full(O, RN=E, C=E, H=E), 'emod': full(E)}[arm]


def a37_choice(direction, arm):
    """ Analysis 37's arms: `own`, or units swapped from the other model in the order CH (C and H), N (EMOD′'s measured
    mixing, into Optima′ only), S, T, e.g. `CHNST` """
    x = other(direction)
    sw, rest = {}, '' if arm == 'own' else arm
    for u, slots in (('CH', ('C', 'H')), ('N', ('RN',)), ('S', ('S',)), ('T', ('T',))):
        if rest.startswith(u):
            sw.update({s: x for s in slots})
            rest = rest[len(u):]
    if rest:
        raise KeyError(arm)
    return full(direction, **sw)


def a16_choice(direction, short):
    """ Analysis 16's hybrids are named D, RN, V, C (H = HIVsim, E = EMOD′); V is S, T and H together """
    m = {'H': HV, 'E': E}
    d, rn, v, c = (m[ch] for ch in short)
    return dict(D=d, RN=rn, S=v, T=v, H=v, C=c)


SOURCES = [
    dict(id='a33', path='analyses/33_release_furthest/outputs/cells.csv', kind='cells', choice=a33_choice, priority=1,
         label='Analysis 33: EMOD′ ↔ Optima′, C and H',
         note='EMOD′ sets 0, 25, 50 × 16 seeds (48 cells, paired); Optima′ as agent modules (level 1, Optima\'s average force of infection), 100,000 agents. Starsim 4.0.1 / STIsim 2.0.0. Compensated = the same hybrids at analysis 29\'s fitted knobs (transmission scale and ART uptake).',
         # Each direction's ends: base = this direction's own arm, other = the other direction's own arm (same cells)
         ends=lambda direction: ((direction, 'own'), (other(direction), 'own'))),
    dict(id='a36', path='analyses/36_network_swap/outputs/cells.csv', kind='cells', choice=a36_choice, priority=2, direction='optima',
         label='Analysis 36: EMOD′\'s mixing into Optima′ (network swap)',
         note='Optima′ with a network (level 2, one-off contacts). "RN from EMOD′" here is EMOD′\'s measured mixing (acts and condom use by Optima population pair) as one-off contacts: the middle step, not EMOD′\'s partnership network. 48 cells as analysis 33.',
         ends=lambda direction: (('optima', 'own'), ('optima', 'emod'))),
    dict(id='a37', path='analyses/37_more_combos/outputs/cells.csv', kind='cells', choice=a37_choice, priority=3,
         label='Analysis 37: seeding and transmission both ways, with C+H and N',
         note='Subsets of C+H, S and T into EMOD′, and of C+H, N, S and T into Optima′ (level 2, one-off contacts; N is EMOD′\'s measured mixing). S is the epidemic\'s state in 1990: Optima\'s placed on EMOD′\'s people; EMOD′\'s measured on its own runs and placed on Optima′\'s. T into Optima′ is EMOD\'s per-act transmission over the one-off contacts. Into Optima′, own, N, C+H and C+H+N are analysis 36\'s runs (rerun on 3 cells here, identical). 48 cells as analysis 33; both ends are this table\'s own arms (Optima′ on level 2). Compensated: every arm refitted by pair.',
         ends=lambda direction: ((direction, 'own'), (other(direction), 'own'))),
    dict(id='a16', path='analyses/16_hivsim_to_emod/outputs/means_fixed.csv', kind='means', choice=a16_choice, priority=4, direction='hivsim',
         label='Analysis 16: HIVsim → EMOD′ path (fixed EMOD′)',
         note='One path, swapping EMOD′\'s parts into HIVsim in the order C, then S+T+H together (EMOD′\'s disease), then RN, then D. 200 seeds, one parameter set each (HIVsim provisional, uncalibrated; EMOD′ set 0 with the two fixes of analysis 17). Older pins (Starsim 4.0.0rc3). Means over all cells, including runs whose epidemic did not take off.',
         ends=lambda direction: ((direction, 'HHHH'), (direction, 'EEEE'))),
]


def key(choice):
    return ','.join(f'{s}={choice[s]}' for s in SLOTS)


def ci(x):
    """ Mean, 95% t interval of the mean, and the 2.5-97.5% range across cells """
    from scipy import stats
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n == 0:
        return None
    m = x.mean()
    h = stats.t.ppf(0.975, n - 1)*x.std(ddof=1)/np.sqrt(n) if n > 1 else 0
    return dict(mean=m, lo=m - h, hi=m + h, q_lo=np.percentile(x, 2.5), q_hi=np.percentile(x, 97.5), n=n)


def closure(run, base, oth):
    """ Share of the gap closed, (run − base)/(other − base), paired by cell, with the t interval of the paired Δ over the gap """
    from scipy import stats
    out = {}
    j = run.join(base.add_suffix('_b'), how='inner').join(oth.add_suffix('_o'), how='left')
    for q in COUNTS + SHARES:
        d = (j[q] - j[q + '_b']).dropna()
        gap = j[q + '_o'].mean() - j[q + '_b'].mean()
        if len(d) < 2 or not np.isfinite(gap):
            continue
        h = stats.t.ppf(0.975, len(d) - 1)*d.std(ddof=1)/np.sqrt(len(d))
        out[q] = dict(gap=gap, delta=d.mean(), delta_lo=d.mean() - h, delta_hi=d.mean() + h,
                      share=d.mean()/gap if gap else None, lo=(d.mean() - h)/gap if gap else None, hi=(d.mean() + h)/gap if gap else None)
        if gap < 0 and out[q]['lo'] is not None:
            out[q]['lo'], out[q]['hi'] = out[q]['hi'], out[q]['lo']
    return out


def from_cells(src, df):
    """ Records from a per-cell table (one row per cell and year, as analysis 27's tables.quantities) """
    df = df.copy()
    if 'direction' not in df:
        df['direction'] = src['direction']
    if 'calibration' not in df:
        df['calibration'] = 'uncalibrated'
    if 'on_art_n' not in df and 'on_art_count' in df:
        df['on_art_n'] = df['on_art_count']
    recs = []
    for (direction, cal, arm), d in df.groupby(['direction', 'calibration', 'arm']):
        try:
            choice = src['choice'](direction, arm)
        except KeyError:
            print(f'  {src["id"]}: arm {arm!r} ({direction}) has no slot choice in SOURCES; skipped')
            continue
        (bd, ba), (od, oa) = src['ends'](direction)
        years = {}
        for y in YEARS:
            dy = d[d.year == y].set_index('cell')
            if dy.empty:
                continue
            base = df[(df.direction == bd) & (df.calibration == cal) & (df.arm == ba) & (df.year == y)].set_index('cell')
            oth = df[(df.direction == od) & (df.calibration == cal) & (df.arm == oa) & (df.year == y)].set_index('cell')
            m = {q: ci(dy[q]) for q in COUNTS + SHARES + OTHER if q in dy}
            years[y] = dict(metrics=m, closure=closure(dy[COUNTS + SHARES], base[COUNTS + SHARES], oth[COUNTS + SHARES]) if len(base) and len(oth) else {},
                            took_off=int(dy.took_off.sum()) if 'took_off' in dy else None)
        recs.append(dict(source=src['id'], direction=direction, arm=arm, calibration=cal, choice=choice, key=key(choice),
                         base=f'{src["id"]}|{bd}|{cal}|{ba}', other=f'{src["id"]}|{od}|{cal}|{oa}', years=years))
    return recs


def from_means(src, df):
    """ Records from analysis 16's means table (hybrid, year, output, n, mean, lo, hi): shares as fractions, counts in people """
    names = {'tx_undiagnosed': 'undiagnosed', 'tx_diagnosed_naive': 'diagnosed_naive', 'tx_on_art': 'on_art', 'tx_interrupted': 'interrupted'}
    to = pd.read_csv(REPO / Path(src['path']).parent / 'takeoff_fixed.csv').set_index('hybrid')
    recs, by = [], {}
    for (h, y), d in df[df.year.isin(YEARS)].groupby(['hybrid', 'year']):
        d = d.set_index('output')
        m = {}
        for q in d.index:
            k, f = names.get(q, q), 100 if q in names or q == 'art_coverage' else 1
            if k in COUNTS + SHARES + OTHER:
                m[k] = dict(mean=d.at[q, 'mean']*f, lo=d.at[q, 'lo']*f, hi=d.at[q, 'hi']*f, n=int(d.at[q, 'n']))
        if 'art_coverage' in m and 'plhiv' in m: # Not stored: the product of the means (no interval)
            m['on_art_n'] = dict(mean=m['art_coverage']['mean']/100*m['plhiv']['mean'], n=m['plhiv']['n'], derived=True)
        by.setdefault(h, {})[int(y)] = dict(metrics=m, took_off=int(to.at[h, 'took_off']), cells=int(to.at[h, 'cells']))
    (bd, ba), (od, oa) = src['ends'](src['direction'])
    for h, years in by.items():
        for y, v in years.items(): # Share of the gap from the means (no per-cell pairing stored)
            v['closure'] = {}
            for q in COUNTS + SHARES:
                if q in v['metrics'] and q in by[ba][y]['metrics'] and q in by[oa][y]['metrics']:
                    b, o, r = (by[x][y]['metrics'][q]['mean'] for x in (ba, oa, h))
                    if o != b:
                        v['closure'][q] = dict(gap=o - b, delta=r - b, share=(r - b)/(o - b))
        choice = src['choice'](src['direction'], h)
        recs.append(dict(source=src['id'], direction=src['direction'], arm=h, calibration='uncalibrated', choice=choice, key=key(choice),
                         base=f'{src["id"]}|{bd}|uncalibrated|{ba}', other=f'{src["id"]}|{od}|uncalibrated|{oa}', years=years))
    return recs


def trajectories():
    """ Yearly series (mean and 2.5-97.5% across cells) for the hybrids stored in raw_results/swaps_a31 and swaps_a32 (uncalibrated; Starsim 4.0.0rc4).
    Optima′'s people per agent is taken from analysis 33's cells, which are bit-identical to these runs (analysis 33 (a)) """
    import gzip
    rows = []
    a33 = pd.read_csv(REPO / SOURCES[0]['path'])
    for store in ['swaps_a31', 'swaps_a32']:
        for h in sorted((RAW / store).glob('*/hybrid.json')):
            j = json.loads(h.read_text())
            choice = j['choice']
            if any(m not in (E, O) for m in choice.values()) or any(v != 1 for v in j['knobs'].values()):
                continue # The levers of analysis 32 and compensated runs are not shown
            host = choice['D']
            full_choice = {s: choice.get(s, choice['D']) for s in SLOTS} # Optima′'s RN is in its D
            k = key(full_choice)
            if any(r['key'] == k for r in rows):
                continue
            runs = [pd.read_csv(f).assign(cell=f.name.split('.')[0]) for f in sorted(h.parent.glob('*.csv.gz'))]
            d = pd.concat(runs)
            d = d[(d.year >= 1990) & (d.year <= 2024)]
            ref = a33[(a33.direction == host) & (a33.arm == 'own') & (a33.calibration == 'uncalibrated') & (a33.year == 2020)].set_index('cell')
            raw20 = d[d.year == 2020].set_index('cell')
            scale = 100.0 if host == E else float((ref['pop']/raw20['pop']).median()) # EMOD′: 100 people per agent; Optima′: from the matching cells
            q = pd.DataFrame({'year': d.year, 'cell': d.cell,
                              'new_infections': d.new_infections*scale, 'plhiv': d.plhiv*scale, 'on_art_n': d.on_art*scale, 'hiv_deaths': d.hiv_deaths*scale,
                              'undiagnosed': 100*d.tx_undiagnosed, 'diagnosed_naive': 100*d.tx_diagnosed_naive,
                              'on_art': 100*(d.tx_art_lt6m + d.tx_art_supp + d.tx_art_nonsupp), 'interrupted': 100*d.tx_interrupted})
            for metric in COUNTS + SHARES:
                g = q.groupby('year')[metric]
                for y, mean, lo, hi in zip(g.mean().index, g.mean(), g.quantile(0.025), g.quantile(0.975)):
                    rows.append(dict(key=k, store=store, metric=metric, year=int(y), mean=round(mean, 2), lo=round(lo, 2), hi=round(hi, 2), n=len(runs)))
            print(f'  trajectories: {k} from {store} ({len(runs)} runs, {scale:.1f} people per agent)')
    TRAJ.parent.mkdir(exist_ok=True)
    pd.DataFrame(rows).to_csv(TRAJ, index=False)
    print(f'Wrote {TRAJ.relative_to(REPO)}')


def fig3a():
    f = pd.read_csv(REPO / 'common' / 'fig3a_malawi.csv', comment='#')
    f = f[f.year.isin(YEARS)]
    cat = {'undiagnosed': 'undiagnosed', 'diagnosed_never_treated': 'diagnosed_naive', 'on_art': 'on_art', 'interrupted_art': 'interrupted'}
    out = {}
    for (model, y), d in f.groupby(['model', 'year']):
        out.setdefault(model, {})[int(y)] = {cat[c]: s for c, s in zip(d.category, d.share)}
    return dict(shares=out, totals_2024={'EMOD': 30582, 'Optima HIV': 8459})


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, list):
        return [rounded(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(f'{x:.4g}')
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def build():
    recs, sources = [], []
    for src in SOURCES:
        p = REPO / src['path']
        if not p.exists():
            print(f'{src["id"]}: {src["path"]} not found; skipped')
            continue
        df = pd.read_csv(p)
        r = from_cells(src, df) if src['kind'] == 'cells' else from_means(src, df)
        print(f'{src["id"]}: {len(r)} records from {src["path"]}')
        recs += r
        sources.append({k: src[k] for k in ('id', 'label', 'note', 'priority', 'path')})
    traj = {}
    if TRAJ.exists():
        t = pd.read_csv(TRAJ)
        for (k, metric), d in t.groupby(['key', 'metric']):
            traj.setdefault(k, {'store': d.store.iloc[0], 'n': int(d.n.iloc[0])})[metric] = d[['year', 'mean', 'lo', 'hi']].values.tolist()
    data = rounded(dict(slots=SLOTS, years=YEARS, sources=sources, records=recs, fig3a=fig3a(), trajectories=traj,
                        built=pd.Timestamp.now().strftime('%Y-%m-%d')))
    js = json.dumps(data, separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')
    html = HTML.read_text()
    html, n = re.subn(r'(<script id="data" type="application/json">).*?(</script>)', lambda m: m.group(1) + js + m.group(2), html, count=1, flags=re.S)
    assert n == 1, 'index.html has no <script id="data" type="application/json"> block'
    HTML.write_text(html)
    print(f'Wrote {HTML.relative_to(REPO)}: {len(recs)} records, {len(set(r["key"] for r in recs))} slot combinations, {len(js)/1e3:.0f} kB of data, {len(html)/1e3:.0f} kB in all')


if __name__ == '__main__':
    if '--trajectories' in sys.argv:
        trajectories()
    build()

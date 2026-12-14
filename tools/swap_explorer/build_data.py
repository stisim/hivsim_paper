"""
Build the swap explorer's data and embed it in index.html (between the <script id="data"> tags).

    python tools/swap_explorer/build_data.py                 # from the committed tables
    python tools/swap_explorer/build_data.py --trajectories  # first refresh data/trajectories.csv from raw_results

Inputs (committed per-cell or per-hybrid tables; a missing file is skipped with a note):
- analyses/33_release_furthest/outputs/cells.csv: EMOD′ ↔ Optima′, arms own, C, H, C+H, both directions, uncalibrated and compensated.
- analyses/36_network_swap/outputs/cells.csv: into Optima′ (level 2 network), arms own, N, C+H, C+H+N and EMOD′'s own runs.
  Not on this branch yet; it is picked up as soon as the file exists.
- analyses/38_hivsim_bridges/outputs/cells.csv: HIVsim ↔ EMOD′, every subset of D, RN, V, C (16 hybrids), uncalibrated, 48 cells.
- analyses/38_hivsim_bridges/outputs/cells_optima.csv: HIVsim ↔ Optima′, both ends and the cascade each way (HHHO, OOOH), 16 cells.
- analyses/37_more_combos/outputs/cells.csv: S and T both ways, with C+H, and N into Optima′ (level 2); uncalibrated and compensated.
- analyses/16_hivsim_to_emod/outputs/means_fixed.csv: HIVsim → EMOD′ (fixed) path, means and 95% CIs per hybrid (no per-cell table).
Complete lattices of hybrids (every subset of some parts) are found in each per-cell source, and each part's Shapley value is computed per cell.
- tools/swap_explorer/data/trajectories.csv: yearly series where stored runs exist (written by --trajectories).

To add a source: give its file and a function from (direction, arm) to the slot choice in SOURCES below.
Only the data block is rewritten; the page's text, including the About tab (the intent, then the technical notes, with
a link to the docs site in site/), is edited in index.html itself.
Needs only pandas and numpy (any environment).
"""
import os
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
OTHER = ['art_coverage', 'share_deaths_on_art']
DEATHS_BY = ['hiv_deaths_15plus', 'd_undiagnosed', 'd_diagnosed_naive', 'd_on_art', 'd_interrupted'] # HIV deaths by status at death, where a table has them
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


def a39_choice(direction, arm):
    """ Analysis 39's own arms (its cells.csv also has analysis 36's, shown from analysis 36) """
    return {'own': full(O), 'N3': full(O, RN=E), 'CHN3': full(O, RN=E, C=E, H=E), 'emod': full(E)}[arm]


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


def a38_choice(direction, short):
    """ Analysis 38's hybrids are named as analysis 16's (D, RN, V, C; H = HIVsim, E = EMOD′), every subset """
    return a16_choice(direction, short)


def a38o_choice(direction, short):
    """ Analysis 38's HIVsim ↔ Optima′ arms, named D, RN, V, C (H = HIVsim, O = Optima′); Optima′'s D, RN and V go together """
    m = {'H': HV, 'O': O}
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
    dict(id='a38', path='analyses/38_hivsim_bridges/outputs/cells.csv', kind='cells', choice=a38_choice, priority=3, direction='hivsim',
         label='Analysis 38: HIVsim ↔ EMOD′, every subset of D, RN, V, C',
         note='All 16 hybrids of D, RN, V (S+T+H together) and C between HIVsim and EMOD′, with the bridges of analysis 38 (HIVsim\'s disease seeded in 1985 on EMOD′\'s network or population, mother-to-child transmission at birth on EMOD′\'s population, HIVsim\'s care on EMOD′\'s disease). EMOD′ sets 0, 25, 50 × 16 seeds (48 cells, paired); HIVsim provisional, uncalibrated. Starsim 4.0.1 / STIsim 2.0.0. Means over all cells, including runs whose epidemic did not take off.',
         ends=lambda direction: ((direction, 'HHHH'), (direction, 'EEEE'))),
    dict(id='a38o', path='analyses/38_hivsim_bridges/outputs/cells_optima.csv', kind='cells', choice=a38o_choice, priority=5, direction='hivsim_optima',
         label='Analysis 38: HIVsim ↔ Optima′, the cascade both ways',
         note='HIVsim and Optima′ (level 1) own, Optima′\'s cascade in HIVsim (HHHO) and HIVsim\'s cascade in Optima′ (OOOH; HIVsim\'s care as one intervention on Optima′\'s people). 16 seeds, each model\'s own parameter set 0 (16 cells, paired by seed); HIVsim provisional, uncalibrated. Starsim 4.0.1 / STIsim 2.0.0. The share of the gap closed is against HIVsim own (0) and Optima′ own (1), also for OOOH.',
         ends=lambda direction: ((direction, 'HHHH'), (direction, 'OOOO'))),
    dict(id='a39', path='analyses/39_step3_network/outputs/cells.csv', kind='cells', choice=a39_choice, priority=1.5, direction='optima',
         label='Analysis 39: EMOD′\'s network into Optima′ (network swap, step 3)',
         note='Optima′ with EMOD′\'s actual partnership network (N=emod on Optima′\'s people: EMOD′\'s pair formation, types, durations, concurrency, regions, coital acts and condoms; Risk HIGH = Optima\'s FSW and clients), Optima\'s transmission per act. "RN from EMOD′" here is that network, not analysis 36\'s measured mixing. 48 cells as analysis 36, paired.',
         arms=['own', 'N3', 'CHN3', 'emod'], ends=lambda direction: (('optima', 'own'), ('optima', 'emod'))),
    dict(id='a37', path='analyses/37_more_combos/outputs/cells.csv', kind='cells', choice=a37_choice, priority=3,
         label='Analysis 37: seeding and transmission both ways, with C+H and N',
         note='Subsets of C+H, S and T into EMOD′, and of C+H, N, S and T into Optima′ (level 2, one-off contacts; N is EMOD′\'s measured mixing). S is the epidemic\'s state in 1990: Optima\'s placed on EMOD′\'s people; EMOD′\'s measured on its own runs and placed on Optima′\'s. T into Optima′ is EMOD\'s per-act transmission over the one-off contacts. Into Optima′, own, N, C+H and C+H+N are analysis 36\'s runs (rerun on 3 cells here, identical). 48 cells as analysis 33; both ends are this table\'s own arms (Optima′ on level 2). Compensated: every arm refitted by pair.',
         ends=lambda direction: ((direction, 'own'), (other(direction), 'own'))),
    dict(id='a16', path='analyses/16_hivsim_to_emod/outputs/means_fixed.csv', kind='means', choice=a16_choice, priority=4, direction='hivsim',
         label='Analysis 16: HIVsim → EMOD′ path (fixed EMOD′)',
         note='One path, swapping EMOD′\'s parts into HIVsim in the order C, then S+T+H together (EMOD′\'s disease), then RN, then D. 200 seeds, one parameter set each (HIVsim provisional, uncalibrated; EMOD′ set 0 with the two fixes of analysis 17). Older pins (Starsim 4.0.0rc3). Means over all cells, including runs whose epidemic did not take off.',
         ends=lambda direction: ((direction, 'HHHH'), (direction, 'EEEE'))),
]


# ---------- Whole models with no swaps built yet (their own runs only) ----------
# Kept apart from SOURCES: these give one record each (every slot from the model), and a yearly series per run in
# data/model_runs.csv (refreshed from raw runs with --models). Swaps involving them show as "not built yet".
SY, TL = 'synthesis', 'tlo'
MODEL_RUNS = [
    dict(id='syn', model=SY, priority=10,
         label='Synthesis′: first-draft Starsim translation of HIV Synthesis, its own runs',
         note='Synthesis′ is our first-draft translation of UCL\'s HIV Synthesis (MLW21Jan25 with the Malawi parameters) into Starsim parts, not yet checked against Synthesis runs. '
              'The runs shown are the 66 of 600 runs (200 parameter draws × 3 seeds, 100,000 cohort, proportional mode) that pass Synthesis\'s own Malawi rejection windows, with SAS 3321-3323 read as executed (per-person, per-quarter redraws of ych_risk_beh_newp and ych2_risk_beh_newp; a point to clarify with UCL; analysis 43, docs/synthesis/first_run.md). '
              'Scaled to Malawi as Synthesis scales: × 11.85M / modelled 15+ in mid-2022. PLHIV and on ART are ages 15+ (the cohort has no children), at mid-year. The runs end on 1 Jan 2025, so 2024 is the latest year.',
         path='raw_results/synthesis/draws200_quarter (accepted runs)'),
    dict(id='tlo', model=TL, priority=11,
         label='TLO (Starsim port): Cliff Kerr\'s port of Thanzi La Onse, its own runs',
         note='TLO (Starsim port) is Cliff Kerr\'s Starsim port of Thanzi La Onse (starsimhub/TLOmodel, branch starsim-version), run unmodified at TLO\'s MIHPSA module set: neither the original TLO nor our rebuild, and checked against TLO only through published numbers (analysis 35). '
              '5 seeds, 150,000 agents, 2010-2025, scaled by TLO\'s factor. PLHIV and on ART on 1 Jan of the year. '
              'TLO has no sources of infection: its force of infection is mean-field, so the source shares are proportional (each unsuppressed infected adult of the other sex counted equally), not traced.',
         path='analyses/35_tlo_port (runs of config mihpsa)'),
]
SYN_RAW = 'synthesis/draws200_quarter' # models/synthesis/v4/run_malawi.py draws200_quarter --draws 0-199 --seeds 1-3 --pars ych_reading=quarter
TLO_RAW = Path(os.environ.get('TLO_RUNS', REPO / 'analyses' / '35_tlo_port' / 'outputs' / 'runs')) # Or wherever analysis 35 was run
MODEL_RUNS_CSV = HERE / 'data' / 'model_runs.csv'
PMED = REPO / 'common' / 'pmed2026_deaths_malawi.csv'
DEATH_STATUS = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']


def model_runs():
    """ Yearly series per run for Synthesis′ (accepted draws) and TLO (Starsim port) -> data/model_runs.csv.
    Counts national; shares in % (Figure 3A's categories); d_<status> = HIV deaths 15+ by status at death """
    rows = []
    # Synthesis′: raw_results/synthesis/draws200, accepted runs only (windows.csv)
    folder = next((p for p in [RAW / SYN_RAW, REPO / 'raw_results' / SYN_RAW] if (p / 'windows.csv').exists()), None)
    if folder is None:
        print(f'  model runs: {SYN_RAW} not found; Synthesis′ skipped')
    else:
        w = pd.read_csv(folder / 'windows.csv')
        cats = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted'] # SynthT's categories 0-3
        for _, r in w[w['all']].iterrows():
            k = f'd{int(r.draw):04d}_s{int(r.seed):03d}'
            d = pd.read_csv(folder / f'{k}.csv.gz')
            scale = 11.85e6 / float(d.loc[np.isclose(d.year, 2022.5), 'alive15'].iloc[0])
            d['cal'] = np.floor(d.year + 1e-9).astype(int)
            dcols = ['hiv_deaths_undiagnosed', 'hiv_deaths_diagnosed_never_treated', 'hiv_deaths_on_art', 'hiv_deaths_interrupted_art'] # By status at death
            flows = d.groupby('cal')[['new_infections', 'hiv_deaths'] + [c for c in dcols if c in d]].sum()
            mid = d[np.isclose(d.year % 1, 0.5)].set_index('cal')
            log = pd.read_csv(folder / f'{k}_log.csv.gz')
            log = log[log.category >= 0]
            sh = pd.crosstab(np.floor(log.year + 1e-9).astype(int), log.category, normalize='index').reindex(columns=range(4), fill_value=0) * 100
            for y in range(1990, 2025):
                rows.append(dict(model=SY, run=k, year=y, new_infections=flows.at[y, 'new_infections'] * scale, plhiv=mid.at[y, 'hiv15'] * scale,
                                 on_art_n=mid.at[y, 'onart'] * scale, hiv_deaths=flows.at[y, 'hiv_deaths'] * scale, hiv_deaths_15plus=flows.at[y, 'hiv_deaths'] * scale,
                                 **{f'd_{st}': flows.at[y, c] * scale for st, c in zip(DEATH_STATUS, dcols) if c in flows},
                                 **{c: (sh.at[y, i] if y in sh.index else np.nan) for i, c in enumerate(cats)}))
        print(f'  model runs: Synthesis′, {w["all"].sum()} accepted runs from {folder}')
    # TLO (Starsim port): analysis 35's pickles, config mihpsa, through its tables.one
    runs = sorted(TLO_RAW.glob('mihpsa_n*_s*.pkl'))
    if not runs and MODEL_RUNS_CSV.exists(): # Keep the committed TLO rows
        old = pd.read_csv(MODEL_RUNS_CSV)
        rows += old[old.model == TL].to_dict('records')
        print(f'  model runs: analysis 35 runs not found; TLO rows kept from {MODEL_RUNS_CSV.name}')
    elif not runs:
        print('  model runs: analysis 35 runs not found; TLO skipped')
    else:
        import pickle
        sys.path.insert(0, str(REPO / 'analyses' / '35_tlo_port'))
        import tables as tlo_tables
        for f in runs:
            t = tlo_tables.one(pickle.load(open(f, 'rb')))
            src = t[[f'src_{s}' for s in tlo_tables.STATUS]]
            src = src.div(src.sum(axis=1), axis=0) * 100
            for y, r in t.iterrows():
                rows.append(dict(model=TL, run=f.stem, year=int(y), new_infections=r.new_inf, plhiv=r.plhiv, on_art_n=r.on_art, hiv_deaths=r.hiv_deaths,
                                 hiv_deaths_15plus=r.hiv_deaths_15plus, undiagnosed=src.at[y, 'src_undiagnosed'], diagnosed_naive=src.at[y, 'src_diagnosed_never_art'],
                                 on_art=src.at[y, 'src_on_art_supp'] + src.at[y, 'src_on_art_unsupp'], interrupted=src.at[y, 'src_interrupted'],
                                 d_undiagnosed=r.deaths15_undiagnosed, d_diagnosed_naive=r.deaths15_diagnosed_never_art,
                                 d_on_art=r.deaths15_on_art_supp + r.deaths15_on_art_unsupp, d_interrupted=r.deaths15_interrupted))
        print(f'  model runs: TLO (Starsim port), {len(runs)} runs')
    MODEL_RUNS_CSV.parent.mkdir(exist_ok=True)
    pd.DataFrame(rows).round(3).to_csv(MODEL_RUNS_CSV, index=False)
    print(f'Wrote {MODEL_RUNS_CSV.relative_to(REPO)}')


def model_records():
    """ One record per whole model in MODEL_RUNS (all slots its own) from data/model_runs.csv, plus its yearly series """
    if not MODEL_RUNS_CSV.exists():
        print(f'{MODEL_RUNS_CSV.relative_to(REPO)} not found; Synthesis′ and TLO skipped (run with --models)')
        return [], [], {}
    t = pd.read_csv(MODEL_RUNS_CSV)
    recs, sources, series = [], [], {}
    for m in MODEL_RUNS:
        d = t[t.model == m['model']]
        if d.empty:
            continue
        choice = full(m['model'])
        rid = f'{m["id"]}|{m["model"]}|uncalibrated|own'
        cols = [c for c in COUNTS + SHARES + ['hiv_deaths_15plus'] + [f'd_{s}' for s in DEATH_STATUS] if c in d and d[c].notna().any()]
        years = {}
        for y in sorted(set(YEARS + [2025])):
            dy = d[d.year == y]
            if len(dy):
                years[y] = dict(metrics={q: ci(dy[q]) for q in cols}, closure={}, took_off=None)
        recs.append(dict(source=m['id'], direction=m['model'], arm='own', calibration='uncalibrated', choice=choice, key=key(choice),
                         base=rid, other=rid, whole=True, years=years))
        g = d[(d.year >= 1990)].groupby('year')
        series[key(choice)] = {'n': int(d.run.nunique()), 'store': m['path'],
                               **{q: [[int(y), g[q].mean()[y], g[q].quantile(0.025)[y], g[q].quantile(0.975)[y]] for y in g[q].mean().index if np.isfinite(g[q].mean()[y])]
                                  for q in COUNTS + SHARES if q in d}}
        sources.append({k: m[k] for k in ('id', 'label', 'note', 'priority', 'path')})
        print(f'{m["id"]}: whole-model record from {MODEL_RUNS_CSV.relative_to(REPO)} ({d.run.nunique()} runs)')
    return recs, sources, series


def published_deaths():
    if not PMED.exists():
        return {}
    p = pd.read_csv(PMED, comment='#')
    return {r.model: dict(total=r.total, total_source=r.total_source, shares={s: getattr(r, s) for s in DEATH_STATUS}) for r in p.itertuples()}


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
        if 'arms' in src and arm not in src['arms']:
            continue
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
            m = {q: ci(dy[q]) for q in COUNTS + SHARES + OTHER + DEATHS_BY if q in dy}
            years[y] = dict(metrics=m, closure=closure(dy[COUNTS + SHARES], base[COUNTS + SHARES], oth[COUNTS + SHARES]) if len(base) and len(oth) else {},
                            took_off=int(dy.took_off.sum()) if 'took_off' in dy else None)
        recs.append(dict(source=src['id'], direction=direction, arm=arm, calibration=cal, choice=choice, key=key(choice),
                         base=f'{src["id"]}|{bd}|{cal}|{ba}', other=f'{src["id"]}|{od}|{cal}|{oa}', years=years))
    return recs


def part_name(slots):
    """ D, RN, V (= S+T+H), C or their union, e.g. 'D+RN+V' """
    names = [s for s in slots if s not in ('S', 'T', 'H')] if {'S', 'T', 'H'} <= set(slots) else list(slots)
    if {'S', 'T', 'H'} <= set(slots):
        names.insert(names.index('C') if 'C' in names else len(names), 'V')
    return '+'.join(names)


def lattices(src, df, recs):
    """ Every complete lattice of hybrids in a per-cell source, with the Shapley value of each part per output and year.
    Anchored at each end model of the source, a record's swap set is the (slot, model) pairs where it differs from the anchor.
    The parts are the minimal non-empty swap sets; the lattice is complete when they are disjoint, there are at least two,
    and every union of them is a record. Shapley values are computed per cell and given with the 95% t interval over cells
    (cells with any missing value dropped), as analysis 38 does """
    from math import factorial
    from itertools import product
    df = df.copy()
    if 'direction' not in df:
        df['direction'] = src['direction']
    if 'calibration' not in df:
        df['calibration'] = 'uncalibrated'
    if 'on_art_n' not in df and 'on_art_count' in df:
        df['on_art_n'] = df['on_art_count']
    qs = [q for q in COUNTS + SHARES + DEATHS_BY if q in df]
    out, seen = [], set()
    for cal in sorted({r['calibration'] for r in recs}):
        R = [r for r in recs if r['calibration'] == cal]
        rid = lambda r: f'{src["id"]}|{r["direction"]}|{cal}|{r["arm"]}'
        byid = {rid(r): r for r in R}
        anchors = []
        for d in sorted({r['direction'] for r in R}):
            for ed, ea in src['ends'](d):
                a = byid.get(f'{src["id"]}|{ed}|{cal}|{ea}')
                if a is not None and a not in anchors:
                    anchors.append(a)
        for a in anchors:
            sw = {rid(r): frozenset((s, r['choice'][s]) for s in SLOTS if r['choice'][s] != a['choice'][s]) for r in R}
            sets = {v for v in sw.values() if v}
            atoms = sorted([v for v in sets if not any(w < v for w in sets)], key=lambda v: min(SLOTS.index(s) for s, _ in v))
            slots = [s for v in atoms for s, _ in v]
            k = len(atoms)
            if k < 2 or len(slots) != len(set(slots)):
                continue
            nodes = {}
            for bits in product('01', repeat=k):
                u = frozenset().union(*[v for v, b in zip(atoms, bits) if b == '1'])
                hit = [i for i, v in sw.items() if v == u]
                if not hit:
                    break
                nodes[''.join(bits)] = hit[0]
            if len(nodes) < 2**k or frozenset(nodes.values()) in seen:
                continue
            seen.add(frozenset(nodes.values()))
            parts = [dict(name=part_name([s for s in SLOTS if s in {x for x, _ in v}]), slots=[s for s in SLOTS if s in {x for x, _ in v}],
                          frm=a['choice'][next(iter(v))[0]], to=next(iter(v))[1]) for v in atoms]
            shap, total = {}, {}
            for y in YEARS:
                sub = df[(df.calibration == cal) & (df.year == y)]
                piv = {}
                for bits, i in nodes.items():
                    r = byid[i]
                    piv[bits] = sub[(sub.direction == r['direction']) & (sub.arm == r['arm'])].set_index('cell')
                if any(v.empty for v in piv.values()):
                    continue
                shap[y], total[y] = {}, {}
                for q in qs:
                    w = pd.DataFrame({b: v[q] for b, v in piv.items()})
                    vals = []
                    for j in range(k):
                        val = pd.Series(0.0, index=w.index)
                        for bits in nodes:
                            if bits[j] == '1':
                                continue
                            n1 = bits.count('1')
                            wt = factorial(n1)*factorial(k - n1 - 1)/factorial(k)
                            val = val + wt*(w[bits[:j] + '1' + bits[j + 1:]] - w[bits])
                        vals.append(ci(val.dropna()))
                    shap[y][q] = vals
                    total[y][q] = ci((w['1'*k] - w['0'*k]).dropna())
            top = nodes['1'*k]
            out.append(dict(id=f'{rid(a)}|lattice', source=src['id'], calibration=cal, base=rid(a), top=top, parts=parts,
                            nodes=[dict(bits=b, rec=i) for b, i in nodes.items()], shapley=shap, total=total))
            print(f'  {src["id"]}: complete lattice of {k} parts ({", ".join(p["name"] for p in parts)}) from {a["arm"]} ({a["direction"]}, {cal}), {2**k} hybrids')
    return out


def from_means(src, df):
    """ Records from analysis 16's means table (hybrid, year, output, n, mean, lo, hi): shares as fractions, counts in people """
    names = {'tx_undiagnosed': 'undiagnosed', 'tx_diagnosed_naive': 'diagnosed_naive', 'tx_on_art': 'on_art', 'tx_interrupted': 'interrupted'}
    to = pd.read_csv(REPO / Path(src['path']).parent / 'takeoff_fixed.csv').set_index('hybrid')
    recs, by = [], {}
    for (h, y), d in df[df.year.isin(YEARS)].groupby(['hybrid', 'year']):
        d = d.set_index('output')
        m = {}
        for q in d.index:
            k, f = names.get(q, q), 100 if q in names or q in ('art_coverage', 'share_deaths_on_art') else 1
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
    return dict(shares=out, totals_2024={'EMOD': 30582, 'Optima HIV': 8459, 'HIV Synthesis': 22689})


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
    recs, sources, lats = [], [], []
    for src in SOURCES:
        p = REPO / src['path']
        if not p.exists():
            print(f'{src["id"]}: {src["path"]} not found; skipped')
            continue
        df = pd.read_csv(p)
        r = from_cells(src, df) if src['kind'] == 'cells' else from_means(src, df)
        print(f'{src["id"]}: {len(r)} records from {src["path"]}')
        recs += r
        if src['kind'] == 'cells':
            lats += lattices(src, df, r)
        sources.append({k: src[k] for k in ('id', 'label', 'note', 'priority', 'path')})
    mrecs, msources, mseries = model_records()
    recs += mrecs
    sources += msources
    traj = {}
    if TRAJ.exists():
        t = pd.read_csv(TRAJ)
        for (k, metric), d in t.groupby(['key', 'metric']):
            traj.setdefault(k, {'store': d.store.iloc[0], 'n': int(d.n.iloc[0])})[metric] = d[['year', 'mean', 'lo', 'hi']].values.tolist()
    traj.update(mseries)
    data = rounded(dict(slots=SLOTS, years=YEARS, sources=sources, records=recs, lattices=lats, fig3a=fig3a(), trajectories=traj, deaths_published=published_deaths(),
                        built=pd.Timestamp.now().strftime('%Y-%m-%d')))
    js = json.dumps(data, separators=(',', ':'), ensure_ascii=False).replace('</', '<\\/')
    html = HTML.read_text()
    html, n = re.subn(r'(<script id="data" type="application/json">).*?(</script>)', lambda m: m.group(1) + js + m.group(2), html, count=1, flags=re.S)
    assert n == 1, 'index.html has no <script id="data" type="application/json"> block'
    HTML.write_text(html)
    print(f'Wrote {HTML.relative_to(REPO)}: {len(recs)} records, {len(lats)} lattices, {len(set(r["key"] for r in recs))} slot combinations, {len(js)/1e3:.0f} kB of data, {len(html)/1e3:.0f} kB in all')


if __name__ == '__main__':
    if '--trajectories' in sys.argv:
        trajectories()
    if '--models' in sys.argv:
        model_runs()
    build()

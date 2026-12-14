"""
Tier 2 (docs/swap_design.md §3): refit two knobs, the transmission scale `beta` and `art_uptake` (common/knobs.py),
for each hybrid and parameter-set pair, to the P3 stopping-rule targets, so the hybrid can be run "compensated".

Method (README.md, "Refit"): in stages, a 3 × 3 design on the log knobs around a centre (stage 1: the knobs at 1,
0.5-2; then around the last stage's optimum, half as wide in log), a few seeds per point, run to a short horizon
(2022, the last target being 2021.5). Each target's value is fitted by a quadratic in the two log knobs over that
stage's runs (an emulator of the outputs, not of the score: noise averages out over the 9 × seeds runs, and the
score of the emulated outputs is exact). The knobs minimise the score of the emulated values plus a weak prior
pulling log knobs to 0 (a direction the targets don't see, such as testing in a cascade whose number on ART is a
target, stays at 1), on a fine grid inside the stage's box. A stage whose optimum is on its box's edge is followed
by another around it; at most `stages`.

Score (provisional): `targetfit.score()` (mean squared distance in units of each target's sd) for each part of the
stopping rule, then the mean over the parts, so each part weighs the same whatever its number of rows:
- `art_unaids`: UNAIDS ART coverage 2010-2021, sd from ±10 points (the rule's tolerance) as a 95% interval;
- `mphia`: MPHIA 2020-21 ART coverage and viral suppression among PLHIV by sex, sd from ±10 points as UNAIDS's (their
  own intervals, about 1 point as an sd, would let these four rows decide the fit);
- `plhiv`: UNAIDS PLHIV from 2005, sd from a factor of 1.5 (the rule's) as a 95% interval;
- `prevalence`: survey prevalence by age and sex (DHS 2004, 2010, 2015-16; MPHIA 2015-16, 2020-21), their intervals.

A fit is keyed by the hybrid and the parameter sets of the models in it, so pairs that differ only in models not in
the hybrid (Optima′'s endpoint) share one fit and their seeds. Fits are stored under `<out>/refit/<hybrid id>.json`
(the hybrid's ID at the fit's stop, without knobs), with the design runs in the runner's store and manifest.
"""
import json
import numpy as np
import pandas as pd
from common import targetfit
from common.knobs import KNOBS
from . import runner

STOP = 2022 # Short horizon for the design runs: the last target is 2021.5
HALF = np.log(2) # Half-width of stage 1's box, in log knobs (knobs 0.5-2)
BOUNDS = np.log(4) # The knobs stay within 1/4-4
PRIOR = 0.1 # Weight of the prior: PRIOR * sum((log k / log 2)^2) is added to the score
PARTS = ['art_unaids', 'mphia', 'plhiv', 'prevalence']


def targets():
    """ The stopping rule's targets (common/targets.csv rows, by tid) with a `part`, and intervals where the rule gives a tolerance """
    t = targetfit.load_targets()
    part = pd.Series('', index=t.index)
    part[(t.target == 'art_coverage') & (t.source == 'UNAIDS 2025')] = 'art_unaids'
    part[t.target.isin(['art_coverage', 'vls_among_plhiv']) & (t.source == 'MPHIA 2020-21')] = 'mphia'
    part[(t.target == 'plhiv') & (t.year >= 2005)] = 'plhiv'
    part[(t.target == 'prevalence') & (t.group == 'all')] = 'prevalence'
    t = t.assign(part=part)[part != ''].copy()
    a = t.part.isin(['art_unaids', 'mphia'])
    t.loc[a, 'lower'], t.loc[a, 'upper'] = t.value[a] - 0.1, t.value[a] + 0.1
    p = t.part == 'plhiv'
    t.loc[p, 'lower'], t.loc[p, 'upper'] = t.value[p]/1.5, t.value[p]*1.5
    return t


def sd(t):
    """ Each target's sd, as targetfit.score() takes it """
    return np.where(t.upper.notna() & t.lower.notna(), (t.upper - t.lower)/3.92, 0.2*t.value.abs())


def score(values, t=None, by_part=False):
    """ The refit's score of one run's (or a seed mean's) `{tid: value}`: targetfit.score() per part, then their mean """
    t = targets() if t is None else t
    s = {p: targetfit.score(values, t[t.part == p], roles=tuple(t.role.unique())) for p in PARTS}
    return s if by_part else float(np.mean(list(s.values())))


def scores(V, t):
    """ score() for many value vectors at once: V is (points × targets) in t's row order; returns (points × parts) """
    z2 = ((V - t.value.values)/np.maximum(sd(t), 1e-12))**2
    return np.stack([np.nanmean(z2[:, (t.part == p).values], axis=1) for p in PARTS], axis=1)


def quad(x):
    """ The quadratic's features of log knobs x (n × 2) """
    x = np.atleast_2d(x)
    return np.column_stack([np.ones(len(x)), x[:, 0], x[:, 1], x[:, 0]**2, x[:, 0]*x[:, 1], x[:, 1]**2])


def design(centre, half):
    """ 3 × 3 points on the log knobs around `centre`, inside BOUNDS """
    g = [-half, 0, half]
    pts = np.array([[centre[0] + a, centre[1] + b] for a in g for b in g])
    return np.unique(np.clip(pts, -BOUNDS, BOUNDS).round(6), axis=0)


def knobs_at(x):
    return dict(beta=round(float(np.exp(x[0])), 6), art_uptake=round(float(np.exp(x[1])), 6))


def optimum(X, V, t, centre, half, n=161):
    """ Fit each target by a quadratic in the log knobs X (runs × 2) from the runs' values V (runs × targets), and
    minimise score + prior on an n × n grid over the box `centre` ± `half` (inside BOUNDS). Returns the optimum, its
    emulated score by part, whether it is on the box's edge, and the emulator's R² by part (of its seed means) """
    coef, *_ = np.linalg.lstsq(quad(X), V, rcond=None)
    lo, hi = np.maximum(np.asarray(centre) - half, -BOUNDS), np.minimum(np.asarray(centre) + half, BOUNDS)
    a, b = np.meshgrid(np.linspace(lo[0], hi[0], n), np.linspace(lo[1], hi[1], n), indexing='ij')
    G = np.column_stack([a.ravel(), b.ravel()])
    S = scores(quad(G) @ coef, t)
    J = S.mean(axis=1) + PRIOR*((G/np.log(2))**2).sum(axis=1)
    i = int(np.argmin(J))
    x = G[i]
    tol = 1e-9 + (hi - lo)/(n - 1)/2
    edge = bool(np.any((np.abs(x - lo) < tol) & (lo > -BOUNDS + 1e-9)) or np.any((np.abs(x - hi) < tol) & (hi < BOUNDS - 1e-9)))
    # Emulator quality: R² of the seed means of each target, summarised by part
    pts, inv = np.unique(X.round(6), axis=0, return_inverse=True)
    M = np.stack([np.nanmean(V[inv == k], axis=0) for k in range(len(pts))])
    P = quad(pts) @ coef
    r2 = 1 - np.nansum((M - P)**2, axis=0)/np.maximum(np.nansum((M - M.mean(0))**2, axis=0), 1e-300)
    r2 = {p: float(np.nanmedian(r2[(t.part == p).values])) for p in PARTS}
    return dict(x=x, knobs=knobs_at(x), score=float(S[i].mean()), parts=dict(zip(PARTS, S[i].round(4).tolist())), edge=edge, r2=r2, lo=lo, hi=hi)


def fit_key(choice, cell):
    """ The parameter sets of the models in the hybrid (pairs that share them share a fit); with options
    (runner.options), every model's, since an option can read another model's set (e.g. its measured mixing) """
    models = sorted(set(runner.slots(choice).values()))
    return json.dumps({m: cell['pids'].get(m) for m in (sorted(cell['pids']) if runner.options(choice) else models)})


def groups(config, seeds):
    """ {(hybrid name, fit key): (choice, its first `seeds` cells, the pairs it covers)} """
    out = {}
    for choice in runner.hybrids(config):
        for c in runner.cells(config):
            k = (runner.name(choice), fit_key(choice, c))
            g = out.setdefault(k, (choice, [], set()))
            g[2].add(c['pair'])
            if len(g[1]) < seeds and c['cell'] not in [x['cell'] for x in g[1]]:
                g[1].append(c)
    return out


def refit(config, out=runner.OUT, cores=None, seeds=3, stages=3, stop=STOP, log=print):
    """
    Fit the knobs of every hybrid of `config` for each pair (README.md, "Refit"); the design runs go through the runner
    at `stop`. Returns one row per fit (hybrid, fit key, pairs, knobs, emulated score by part, stages, runs), each also
    stored as `<out>/refit/<hybrid id>.json` (by fit key). Runs of every fit go to the pool together, stage by stage
    """
    from pathlib import Path
    out = Path(out)
    t = targets()
    tids = list(t.index)
    cfg = dict(config, stop=stop)
    cfg.pop('knobs', None)
    cfg.pop('fits', None)
    version = dict(runner.code_version(), **runner.pins())
    todo = groups(cfg, seeds)
    state = {k: dict(centre=np.zeros(2), half=HALF, stage=0, done=False, history=[], runs=0) for k in todo}
    for stage in range(1, stages + 1):
        jobs, design_of = [], {}
        for k, (choice, cells, _) in todo.items():
            s = state[k]
            if s['done']:
                continue
            design_of[k] = design(s['centre'], s['half'])
            jobs += [(choice, c, knobs_at(x)) for x in design_of[k] for c in cells]
        if not jobs:
            break
        log(f'Refit stage {stage}: {len(design_of)} fits, {len(jobs)} runs', flush=True)
        rows = runner.run(cfg, out=out, cores=cores, runs=jobs)
        bad = [r for r in rows if r['error']]
        if bad:
            log(f'  {len(bad)} runs failed, e.g. {bad[0]["name"]} {bad[0]["cell"]}: {bad[0]["error"]}', flush=True)
        for k, X0 in design_of.items():
            choice, cells, _ = todo[k]
            runs = [(choice, c, knobs_at(x)) for x in X0 for c in cells]
            df = runner.load(cfg, out=out, runs=runs, targets=True)
            if df.empty:
                state[k]['done'] = True
                state[k]['error'] = 'no runs'
                continue
            X = np.log(df[['beta', 'art_uptake']].to_numpy(float))
            V = df.reindex(columns=tids).to_numpy(float)
            s = state[k]
            o = optimum(X, V, t, s['centre'], s['half'])
            s['history'].append(dict(stage=stage, centre=s['centre'].tolist(), half=float(s['half']), knobs=o['knobs'], score=o['score'], parts=o['parts'], edge=o['edge'], r2=o['r2'], runs=len(df)))
            s['runs'] += len(df)
            s['fit'], s['stage'] = o, stage
            log(f'  {k[0]} {k[1]}: beta {o["knobs"]["beta"]:.3f}, art_uptake {o["knobs"]["art_uptake"]:.3f}, emulated score {o["score"]:.2f}{" (edge)" if o["edge"] else ""}', flush=True)
            if o['edge']: # Move the box to the optimum, as wide
                s['centre'] = o['x']
            elif stage == 1: # Then once more, around it and half as wide
                s['centre'], s['half'] = o['x'], s['half']/2
            else:
                s['done'] = True
    rows = []
    for k, (choice, cells, pairs) in todo.items():
        s = state[k]
        if 'fit' not in s:
            continue
        o = s['fit']
        row = dict(name=k[0], key=k[1], pairs=sorted(pairs), **o['knobs'], score=o['score'], **{f'score_{p}': v for p, v in o['parts'].items()},
                   edge=o['edge'], stages=s['stage'], runs=s['runs'], seeds=len(cells), stop=stop, history=s['history'])
        rows.append(row)
        hid = runner.hybrid_id(choice, cfg, version)
        f = out / 'refit' / f'{hid}.json'
        f.parent.mkdir(parents=True, exist_ok=True)
        stored = json.loads(f.read_text()) if f.exists() else {}
        stored[k[1]] = row
        f.write_text(json.dumps(stored, indent=1, default=float))
    return pd.DataFrame(rows)


def compensated(config, fits):
    """ `config` with each hybrid's fitted knobs by pair (`config['knobs']`, runner.knobs_of) and the fits (`config['fits']`) """
    knobs, info = {}, {}
    for r in fits.to_dict('records'):
        for p in r['pairs']:
            knobs.setdefault(r['name'], {})[p] = {k: r[k] for k in KNOBS}
            info.setdefault(r['name'], {})[p] = {k: v for k, v in r.items() if k != 'history'}
    return dict(config, knobs=knobs, fits=info)

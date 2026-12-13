"""
The swap runner (docs/swap_design.md 4): hybrids built from each model's slot factories, run in cells (parameter-set
pair x seed) in a process pool, stored with a manifest, and skipped when already run. See README.md.
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1') # One thread per process (before EmodNetwork imports Numba)
import sys
import json
import time
import hashlib
import itertools
import subprocess
import traceback
import importlib.util
from types import SimpleNamespace
from pathlib import Path
import contextlib
import multiprocessing
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
ORDER = ['D', 'R', 'N', 'RN', 'V', 'S', 'T', 'H', 'C', 'M'] # The canonical order of slots (modules are added in it; S before T and H, as seeding steps before them)
LISTS = ['demographics', 'networks', 'diseases', 'interventions', 'connectors', 'analyzers'] # Sim keywords whose lists are joined
MODELS = dict(emod='models/emod/v4/components.py', hivsim='models/hivsim/components.py') # Default factory files, from the repo
OUT = REPO / 'raw_results' / 'swaps'
_loaded = {}


def load_model(name, path=None):
    """ The slot-factory module of model `name` (its file, from the repo; its folder goes on the path for its own imports) """
    path = REPO / (path or MODELS[name])
    key = (name, str(path))
    if key not in _loaded:
        sys.path.insert(0, str(path.parent))
        spec = importlib.util.spec_from_file_location(f'components_{name}', path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _loaded[key] = mod
    return _loaded[key]


def name(choice):
    """ A hybrid's name (2.4): `D=hivsim,RN=hivsim,V=emod,C=emod`, slots in the canonical order, then any options (`options()`) by name """
    keys = sorted((k for k in choice if k in ORDER), key=ORDER.index) + sorted(k for k in choice if k not in ORDER)
    return ','.join(f'{k}={choice[k]}' for k in keys)


def slots(choice):
    """ A choice's slots ({slot: model}) """
    return {k: v for k, v in choice.items() if k in ORDER}


def options(choice):
    """ A choice's options: its keys that aren't slots (e.g. Optima′'s `network=True`, `mixing='emod'`), given to the
    factories as attributes of `ctx`; part of the hybrid's name, so of its ID """
    return {k: v for k, v in choice.items() if k not in ORDER}


def hybrids(config):
    """ The hybrids of a path: the sequential path (`slots` swapped from `from` to `to` in that order), or with
    `lattice`, every subset; or `hybrids`, a list of choices given outright """
    if 'hybrids' in config:
        return [dict(h) for h in config['hybrids']]
    slots, a, b = config['slots'], config['from'], config['to']
    subsets = [set(c) for k in range(len(slots) + 1) for c in itertools.combinations(slots, k)] if config.get('lattice') else [set(slots[:k]) for k in range(len(slots) + 1)]
    return [{s: b if s in sub else a for s in slots} for sub in subsets]


def cells(config):
    """ The cells: pair i of `pairs` (a parameter-set ID per model) x seeds 1..`seeds`; the cell's seed is 100*i + s """
    pairs = config.get('pairs', {})
    n = len(next(iter(pairs.values()))) if pairs else 1
    assert all(len(v) == n for v in pairs.values()), 'every model needs one parameter set per pair'
    return [dict(cell=f'p{i}_s{s}', pair=i, pids={m: v[i] for m, v in pairs.items()}, seed=100*i + s)
            for i in range(n) for s in range(1, config.get('seeds', 1) + 1)]


def build(choice, cell, config, outputs=True, knobs=None):
    """
    The sim for hybrid `choice` ({slot: model}, and any options, `options()`) in `cell`: each slot's factory, in the canonical order, called as
    `make_<slot>(pars, ctx)` with its model's parameter set for the cell; their sim keywords merged (module lists
    joined, other keywords must agree); `rand_seed` the cell's; `stop` the config's; and with `outputs`, the
    `common.outputs.Outputs` analyzer last, on the host of the model of V (or H): its `host_for(ctx)` if it has one
    (the host can depend on the hybrid, e.g. on whose D it is), else its `HOST`. `knobs`: tier 2's
    (common/knobs.py), as `ctx.knobs` for the factories (default: every knob 1, which changes nothing)
    """
    import starsim as ss
    from common.knobs import full
    paths = config.get('models', {})
    opts, choice = options(choice), slots(choice)
    models = {m: load_model(m, paths.get(m)) for m in sorted(set(choice.values()))} # Sorted: set order varies between processes, and the load order sets sys.path
    pars = {m: models[m].pars(cell['pids'].get(m)) for m in models}
    ctx = SimpleNamespace(**opts, choice=choice, models=models, pars=pars, seed=cell['seed'], stop=config.get('stop'), cell=cell, knobs=full(knobs))
    kw = dict(rand_seed=cell['seed'], verbose=0)
    if ctx.stop is not None:
        kw['stop'] = ctx.stop
    for slot in sorted(choice, key=ORDER.index):
        m = choice[slot]
        for k, v in getattr(models[m], f'make_{slot}')(pars[m], ctx).items():
            if k in LISTS:
                kw[k] = kw.get(k, []) + list(v if isinstance(v, (list, tuple)) else [v])
            elif k in kw and kw[k] != v:
                raise ValueError(f'slot {slot} ({m}) sets {k}={v!r}, but it is already {kw[k]!r}')
            else:
                kw[k] = v
    hm = models[choice.get('V', choice.get('H'))]
    host = (hm.host_for(ctx) if hasattr(hm, 'host_for') else getattr(hm, 'HOST', None)) if outputs else None
    if host is not None:
        from common.outputs import Outputs
        kw['analyzers'] = kw.get('analyzers', []) + [Outputs(host, scale=getattr(models[choice['D']], 'SCALE', None))]
    sim = getattr(models[choice['D']], 'SIM', ss.Sim) if 'D' in choice else ss.Sim # A model can need its own sim class for its D (HIVsim: sti.Sim, which builds the location's demography)
    return sim(**kw)


def differences(a, b):
    """ The results (and analyzers' `df` and `strata` tables) that differ between two run sims: [] if identical """
    ra, rb = a.results.flatten(), b.results.flatten()
    out = sorted(set(ra.keys()) ^ set(rb.keys()))
    out += [k for k in ra.keys() if k in rb and not np.array_equal(np.asarray(ra[k]), np.asarray(rb[k]), equal_nan=True)]
    for k, an in a.analyzers.items():
        bn = b.analyzers.get(k)
        for attr in ('df', 'strata'):
            x, y = getattr(an, attr, None), getattr(bn, attr, None)
            if isinstance(x, pd.DataFrame) and not (isinstance(y, pd.DataFrame) and x.equals(y)):
                out.append(f'{k}.{attr}')
    return out


def git(*args):
    return subprocess.run(['git', '-C', str(REPO), *args], capture_output=True, text=True).stdout.strip()


def code_version():
    """ The code the hybrids run: git tree IDs of models/ and common/, and a hash of their uncommitted changes """
    dirty = git('diff', 'HEAD', '--', 'models', 'common') + ''.join(
        f'\n{f}\n' + (REPO / f).read_text(errors='replace') for f in git('ls-files', '-o', '--exclude-standard', '--', 'models', 'common').splitlines())
    return dict(tree_models=git('rev-parse', 'HEAD:models'), tree_common=git('rev-parse', 'HEAD:common'),
                dirty=hashlib.sha1(dirty.encode()).hexdigest()[:12] if dirty else '')


def pins():
    """ Version and (for a git checkout) commit of Starsim and STIsim """
    out = {}
    for lib in ('starsim', 'stisim'):
        try:
            mod = __import__(lib)
        except Exception: # Not installed, or not importable with this Starsim
            out[lib] = None
            continue
        d = Path(mod.__file__).parent
        commit = subprocess.run(['git', '-C', str(d), 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
        out[lib] = f'{mod.__version__}' + (f'@{commit}' if commit else '')
    return out


def hybrid_id(choice, config, version, knobs=None):
    """ A hybrid's ID: a hash of its choice, the stop year, the model files (by contents, since one can be outside models/),
    the code and the pins, and its tier-2 knobs unless they are all 1 (so uncompensated IDs are as before) """
    from common.knobs import full, is_default
    files = {m: hashlib.sha1((REPO / f).read_bytes()).hexdigest() for m, f in config.get('models', {}).items()}
    key = dict(choice=name(choice), stop=config.get('stop'), models=files, **version)
    if not is_default(knobs):
        key['knobs'] = full(knobs)
    return hashlib.sha1(json.dumps(key, sort_keys=True).encode()).hexdigest()[:12]


def save(sim, folder, cell):
    """ The run's tables: with Outputs, `<cell>.csv.gz` one row per year (common.outputs.yearly) and `<cell>.targets.json`
    (common.outputs.measure); without, the sim's results. Written to temporary names, then renamed """
    from common import outputs, targetfit
    o = sim.analyzers.get('outputs')
    df = outputs.yearly(o) if o is not None else sim.to_df()
    if o is not None:
        t = folder / f'{cell}.targets.json.tmp'
        t.write_text(json.dumps(outputs.measure(o.strata, targetfit.load_targets(), o.scale)))
        os.replace(t, folder / f'{cell}.targets.json')
    t = folder / f'{cell}.csv.gz.tmp'
    df.to_csv(t, index=False, compression='gzip')
    os.replace(t, folder / f'{cell}.csv.gz') # Last: its existence marks the run done


def start(choice, cell, config, folder, knobs=None):
    """ The sim of a run, ready to run. If D's model has `BURNIN` (a year after the sim's start), the run is resumed from
    its burn-in to then, `<folder>/<cell>.burnin.sim`, which is run and saved the first time (swap_design D1). Resumed
    equals continuous exactly (tests/test_resume.py), so this changes no result """
    sim = build(choice, cell, config, knobs=knobs)
    year = getattr(load_model(choice['D'], config.get('models', {}).get(choice['D'])), 'BURNIN', None) if 'D' in choice and config.get('burnin', True) else None # config['burnin'] False: no burn-in saved (disk)
    if year is None:
        return sim
    import starsim as ss
    f = Path(folder) / f'{cell["cell"]}.burnin.sim'
    if f.exists():
        return ss.load(f)
    sim.init()
    years = np.asarray(sim.t.yearvec, dtype=float)
    k = int(np.argmin(np.abs(years - year)))
    if k > 0 and k < len(years) - 1:
        sim.run(until=float(years[k - 1])) # Its last step is the one before `year`'s
        t = f.parent / f'{f.name}.tmp'
        sim.save(t)
        os.replace(t, f)
    return sim


def run_one(job):
    """ One run in a worker: build (or resume from the burn-in), run, save; returns its manifest row """
    config, choice, cell, hid, out, meta, knobs = job
    from common.knobs import full
    t0 = time.time()
    row = dict(hybrid=hid, name=name(choice), cell=cell['cell'], pids=json.dumps(cell['pids']), seed=cell['seed'], **meta, **full(knobs))
    try:
        sim = start(choice, cell, config, out / hid, knobs)
        sim.run()
        save(sim, out / hid, cell['cell'])
        row['error'] = ''
    except Exception:
        row['error'] = traceback.format_exc().strip().splitlines()[-1]
        print(f'{name(choice)} {cell["cell"]}:\n{traceback.format_exc()}', file=sys.stderr)
    row['seconds'] = round(time.time() - t0, 1)
    return row


def knobs_of(config, choice, cell):
    """ Tier 2's knobs of a hybrid in a cell: `config['knobs'][name(choice)][cell's pair]` (e.g. its fit, common/swaps/refit.py), else none (all 1) """
    return config.get('knobs', {}).get(name(choice), {}).get(cell['pair'], {})


def plan(config):
    """ The runs of a config: (choice, cell, knobs) for every hybrid and cell """
    return [(choice, c, knobs_of(config, choice, c)) for choice in hybrids(config) for c in cells(config)]


def append(manifest, row):
    """ One row onto the manifest; rewritten with the union of the columns if the row has new ones (the knobs, since tier 2) """
    if manifest.exists():
        cols = pd.read_csv(manifest, nrows=0).columns
        if set(row) - set(cols):
            pd.concat([pd.read_csv(manifest), pd.DataFrame([row])], ignore_index=True).to_csv(manifest, index=False)
            return
        pd.DataFrame([row]).reindex(columns=cols).to_csv(manifest, mode='a', header=False, index=False)
        return
    pd.DataFrame([row]).to_csv(manifest, index=False)


def run(config, out=OUT, cores=None, runs=None):
    """ Run every hybrid in every cell (or the given `runs`, (choice, cell, knobs)) not already stored under `out`, each
    at its tier-2 knobs (`knobs_of`); each finished run adds a row to `out/manifest.csv`. Returns the manifest rows of this call """
    from common.knobs import full
    out = Path(out)
    version = dict(code_version(), **pins())
    meta = dict(commit=git('rev-parse', '--short', 'HEAD'), dirty=version['dirty'], starsim=version['starsim'], stisim=version['stisim'])
    jobs, seen = [], set()
    stored = pd.read_csv(out / 'manifest.csv', usecols=['hybrid', 'cell', 'pids']) if (out / 'manifest.csv').exists() else None
    for choice, c, knobs in (plan(config) if runs is None else runs):
        hid = hybrid_id(choice, config, version, knobs)
        (out / hid).mkdir(parents=True, exist_ok=True)
        fit = config.get('fits', {}).get(name(choice), {}).get(c['pair']) # The knobs' fit (refit.compensated), stored with the hybrid
        (out / hid / 'hybrid.json').write_text(json.dumps(dict(name=name(choice), choice=choice, stop=config.get('stop'), models=config.get('models', {}), knobs=full(knobs), **version, **(dict(fit=fit) if fit else {})), indent=1, default=str))
        done = (out / hid / f'{c["cell"]}.csv.gz').exists()
        if done and stored is not None: # A stored run is reused only if it ran this cell's parameter sets (a cell is named by pair and seed, not by its sets)
            pids = stored.pids[(stored.hybrid == hid) & (stored.cell == c['cell'])]
            assert all(json.loads(p) == c['pids'] for p in pids), f'{name(choice)} {c["cell"]}: stored under {out / hid} with other parameter sets ({pids.iloc[0]}, not {c["pids"]}); use another output folder'
        if not done and (hid, c['cell']) not in seen:
            seen.add((hid, c['cell']))
            jobs.append((config, choice, c, hid, out, meta, knobs))
    rows = []
    manifest = out / 'manifest.csv'
    if not jobs:
        return rows
    cores = cores or min(len(jobs), os.cpu_count())
    # One core: in this process. More: forkserver, not fork, since a forked worker inherits the parent's threads (Numba's
    # OpenMP, if Starsim falls back to it) and can hang
    with contextlib.nullcontext() if cores == 1 else multiprocessing.get_context('forkserver').Pool(cores) as pool:
        for row in map(run_one, jobs) if cores == 1 else pool.imap_unordered(run_one, jobs):
            append(manifest, row)
            rows.append(row)
    return rows


def load(config, out=OUT, runs=None, targets=False):
    """ The stored yearly tables of a config's hybrids and cells (or of `runs`), as one DataFrame with `hybrid`, `name`,
    the cell's columns and the knobs; with `targets`, their `{tid: value}` instead, one row per run (tid columns) """
    from common.knobs import full
    out, version = Path(out), dict(code_version(), **pins())
    dfs = []
    for choice, c, knobs in (plan(config) if runs is None else runs):
        hid = hybrid_id(choice, config, version, knobs)
        f = out / hid / f'{c["cell"]}.csv.gz'
        if f.exists():
            df = pd.DataFrame([{int(k): v for k, v in json.loads((out / hid / f'{c["cell"]}.targets.json').read_text()).items()}]) if targets else pd.read_csv(f)
            dfs.append(df.assign(hybrid=hid, name=name(choice), cell=c['cell'], pair=c['pair'], seed=c['seed'], **full(knobs), **{k: choice[k] for k in choice}))
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()

"""
Synthesis′ end to end at Malawi settings, 1984-2025, proportional mode: runs of (parameter draw, seed) pairs in
parallel, each saved as its step outputs (synth_outputs.SynthOutputs), its infection log (SynthT) and its draw.
Outputs go to raw_results/synthesis/<name>/ (gitignored).

    python run_malawi.py <name> --draws 0-19 --seeds 1 [--n 100000] [--workers 20] [--mode proportional] [--pars ych_reading=quarter]
    python run_malawi.py <name> --summary          # tables from a finished set
"""
import sys
import json
import argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
OUT = REPO / 'raw_results' / 'synthesis'


def rng_list(s):
    out = []
    for part in s.split(','):
        a, _, b = part.partition('-')
        out += list(range(int(a), int(b or a) + 1))
    return out


def one(args):
    """ One run; returns its key """
    draw, seed, n, mode, folder, over = args
    import components
    key = f'd{draw:04d}_s{seed:03d}'
    f = folder / f'{key}.csv.gz'
    if f.exists():
        return key
    sim = components.make_sim(n=n, seed=seed, par_seed=draw, mode=mode, pars=over, verbose=0)
    sim.run()
    sim.analyzers.synth_outputs.df().assign(draw=draw, seed=seed).to_csv(f, index=False)
    sim.diseases.synth_t.log().assign(draw=draw, seed=seed).to_csv(folder / f"{key}_log.csv.gz", index=False)
    pars = {k: (float(v) if isinstance(v, (int, float, np.integer, np.floating)) else str(v)) for k, v in sim.synth_pars.items()}
    (folder / f'{key}_pars.json').write_text(json.dumps(pars))
    return key


def summary(folder):
    import synth_outputs as so
    runs = sorted(p for p in folder.glob('d*_s*.csv.gz') if not p.name.endswith('_log.csv.gz'))
    rows, ann, src = [], [], []
    for p in runs:
        d = pd.read_csv(p)
        draw, seed = int(d.draw[0]), int(d.seed[0])
        ok = so.passes(d)
        rows.append(dict(draw=draw, seed=seed, **ok, **{f'v_{q}@{y}': float(d.loc[np.isclose(d.year, y), q].iloc[0]) for y, q, _, _ in so.MALAWI_WINDOWS}))
        a = so.annual(d).assign(draw=draw, seed=seed)
        ann.append(a)
        log = pd.read_csv(folder / p.name.replace('.csv.gz', '_log.csv.gz'))
        s = so.source_shares(log, [2020, 2024]).assign(draw=draw, seed=seed)
        src.append(s)
    w = pd.DataFrame(rows)
    ann = pd.concat(ann)
    src = pd.concat(src)
    w.to_csv(folder / 'windows.csv', index=False)
    ann.to_csv(folder / 'annual.csv')
    src.to_csv(folder / 'sources.csv')
    return w, ann, src


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('name')
    ap.add_argument('--draws', default='0')
    ap.add_argument('--seeds', default='1')
    ap.add_argument('--n', type=int, default=100_000)
    ap.add_argument('--workers', type=int, default=20)
    ap.add_argument('--mode', default='proportional')
    ap.add_argument('--summary', action='store_true')
    ap.add_argument('--pars', nargs='*', default=[], help='overrides by name, key=value (numbers parsed)')
    a = ap.parse_args()
    folder = OUT / a.name
    folder.mkdir(parents=True, exist_ok=True)
    if not a.summary:
        num = lambda v: float(v) if v.replace('.', '', 1).replace('-', '', 1).isdigit() else v
        over = {k: num(v) for k, v in (p.split('=', 1) for p in a.pars)}
        jobs = [(d, s, a.n, a.mode, folder, over) for d in rng_list(a.draws) for s in rng_list(a.seeds)]
        with Pool(min(a.workers, len(jobs))) as pool:
            for i, key in enumerate(pool.imap_unordered(one, jobs)):
                print(f'{i + 1}/{len(jobs)} {key}', flush=True)
    w, ann, src = summary(folder)
    print(f'{w["all"].sum()} of {len(w)} runs pass all the Malawi windows')
    print(w.drop(columns=['draw', 'seed']).mean(numeric_only=True).round(3).to_string())


if __name__ == '__main__':
    main()

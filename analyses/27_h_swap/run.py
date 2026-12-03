"""
Analysis 27: the H step between EMOD′ and Optima′, both ways, with the C+H hybrids (see README.md); and D15's check
(EMOD′ with one random stream per HIV module against one shared stream). Run with Starsim and STIsim on PYTHONPATH:
PYTHONNOUSERSITE=1 PYTHONPATH=/tmp/ss-nov16:/tmp/sti-pr ~/miniconda/envs/hp_rc3/bin/python run.py ...

    python run.py emod [CORES]      # 1. EMOD′: own, Optima's C, Optima's H, both (sets 0/25/50 x 16 seeds, paired)
    python run.py optima [CORES]    # 2. Optima′ as modules: own, EMOD's C, EMOD's H, both (the same cells)
    python run.py d15 [CORES]       # D15: EMOD′ on one shared stream, the same cells as `emod`'s own
    python run.py smoke CHOICE STOP # one hybrid of either direction to STOP, cell p0_s1 (e.g. D=emod,RN=emod,S=emod,T=emod,H=optima,C=emod)
    python run.py tables            # outputs/*.csv and outputs/report.txt (tables.py)
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import time
from pathlib import Path
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
END = 2025
PIDS, SEEDS = [0, 25, 50], 16 # EMOD′'s parameter sets (as analysis 24), seeds per set
MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py',
              emod_shared='analyses/27_h_swap/variants/emod_shared_stream.py')
ARMS = dict(own={}, C=dict(C=1), H=dict(H=1), CH=dict(C=1, H=1)) # Which of C and H come from the other model


def choices(base, other, slots):
    """ The four hybrids of a direction: `base` everywhere, with C, H or both from `other` """
    return {arm: {s: other if s in sw else base for s in slots} for arm, sw in ARMS.items()}


def config(direction):
    """ The runner's config for a direction: `emod` (EMOD′ with Optima's C and H), `optima` (Optima′ as modules with
    EMOD's C and H), or `d15` (EMOD′ on the shared stream, own only) """
    if direction == 'emod':
        hyb = choices('emod', 'optima', ['D', 'RN', 'S', 'T', 'H', 'C'])
    elif direction == 'optima':
        hyb = choices('optima', 'emod', ['D', 'S', 'T', 'H', 'C'])
    elif direction == 'd15':
        hyb = dict(own={s: 'emod_shared' for s in ['D', 'RN', 'S', 'T', 'H', 'C']})
    else:
        raise ValueError(direction)
    return dict(hybrids=list(hyb.values()), arms=list(hyb), pairs={'emod_shared' if direction == 'd15' else 'emod': PIDS}, seeds=SEEDS, stop=END, models=MODELS)


def arm_of(config, df):
    """ The arm (own, C, H, CH) of each row of `swaps.load(config)` """
    from common import swaps
    names = {swaps.name(h): a for h, a in zip(config['hybrids'], config['arms'])}
    return df.name.map(names)


def run(direction, cores):
    from common import swaps
    import starsim, stisim
    print(starsim.__file__, stisim.__file__, flush=True)
    T = time.time()
    rows = swaps.run(config(direction), cores=cores)
    print(f'{len(rows)} runs in {time.time() - T:.0f} s', flush=True)
    if rows:
        print(pd.DataFrame(rows).groupby('name').agg(n=('cell', 'size'), errors=('error', lambda e: (e.fillna('') != '').sum()), seconds=('seconds', 'mean')).to_string(), flush=True)


def smoke(choice, stop):
    """ One hybrid, built by the runner, run to `stop`: its yearly outputs """
    from common import swaps
    from common.outputs import yearly
    choice = dict(kv.split('=') for kv in choice.split(','))
    cfg = dict(pairs={'emod': PIDS}, stop=stop, models=MODELS)
    T = time.time()
    sim = swaps.build(choice, swaps.cells(cfg)[0], cfg).run()
    y = yearly(sim.analyzers.outputs)
    cols = [c for c in ['year', 'pop', 'plhiv', 'diagnosed', 'on_art', 'new_infections', 'hiv_deaths', 'tx_n', 'tx_undiagnosed', 'tx_diagnosed_naive', 'tx_interrupted'] if c in y]
    print(y[cols].to_string(), flush=True)
    print(f'{swaps.name(choice)}: {time.time() - T:.0f} s', flush=True)
    return sim


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd in ('emod', 'optima', 'd15'):
        run(cmd, int(sys.argv[2]) if len(sys.argv) > 2 else 48)
    elif cmd == 'smoke':
        smoke(sys.argv[2], float(sys.argv[3]))
    elif cmd == 'tables':
        import tables
        tables.main()

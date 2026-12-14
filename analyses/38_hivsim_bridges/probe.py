"""
Analysis 38: build and run each HIVsim ↔ EMOD′ subset of D, RN, V, C briefly, and report which run (seed 1).

    python probe.py [STOP] [HYBRIDS]     # e.g. probe.py 1990 HHEH,EEHH (D, RN, V, C; H = HIVsim, E = EMOD′)
"""
import sys
import time
import itertools
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from common import swaps # noqa: E402
from common import outputs as co # noqa: E402

stop = float(sys.argv[1]) if len(sys.argv) > 1 else 1988
only = sys.argv[2].split(',') if len(sys.argv) > 2 else None
other = sys.argv[3] if len(sys.argv) > 3 else 'emod'
cfg = {'pairs': {'hivsim': [0], other: [0]}, 'seeds': 1, 'stop': stop}
if other == 'optima':
    cfg['models'] = {'optima': 'models/optima/v4/components.py'}
cell = swaps.cells(cfg)[0]
for bits in itertools.product('HE', repeat=4):
    s = ''.join(bits)
    if only and s not in only:
        continue
    choice = {k: ('hivsim' if b == 'H' else other) for k, b in zip(['D', 'RN', 'V', 'C'], bits)}
    t = time.time()
    try:
        sim = swaps.build(choice, cell, cfg)
        sim.run()
        y = co.yearly(sim.analyzers.outputs).set_index('year')
        y['prev'] = y.plhiv/y['pop']
        cols = [c for c in ['pop', 'plhiv', 'prev', 'new_infections', 'on_art', 'art_coverage', 'tx_undiagnosed', 'tx_diagnosed_naive', 'tx_interrupted'] if c in y]
        print(s, 'OK', round(time.time() - t), y.loc[[yr for yr in (2000, 2010, 2020) if yr in y.index] or y.index[-1:], cols].round(3).to_dict('index'), flush=True)
    except Exception as e:
        tb = traceback.extract_tb(e.__traceback__)[-1]
        print(s, 'FAIL', type(e).__name__, str(e)[:300], f'{Path(tb.filename).name}:{tb.lineno}', flush=True)

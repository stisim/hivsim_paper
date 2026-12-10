"""
Analysis 32: the infectiousness-on-ART lever between EMOD′ and Optima′, both ways (parameters only). See README.md.

    python run.py emod|optima [CORES]       # the runs of a direction (own and lever), store raw_results/swaps_a32
    python run.py smoke emod|optima STOP    # the lever hybrid to STOP, with its multipliers
    python run.py tables                    # outputs/cells.csv, steps.csv, report.txt
"""
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO), str(REPO / 'analyses' / '27_h_swap')]
STORE = REPO / 'raw_results' / 'swaps_a32'
END = 2025
PIDS, SEEDS = [0, 25, 50], 16 # As analysis 27
MODELS = dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py',
              emod_artinf='analyses/32_art_infectiousness/variants/emod_optima_artinf.py',
              optima_artinf='analyses/32_art_infectiousness/variants/optima_emod_artinf.py')
SLOTS = dict(emod=['D', 'RN', 'S', 'T', 'H', 'C'], optima=['D', 'S', 'T', 'H', 'C'])
OUT = HERE / 'outputs'
YEARS = [2020, 2024]
Q = ['new_infections', 'sexual', 'undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted', 'plhiv', 'on_art_n', 'hiv_deaths']


def config(direction):
    """ Own (the model's files) and lever (its variant), every slot from one file, as analysis 27's d15 """
    hyb = dict(own={s: direction for s in SLOTS[direction]}, lever={s: f'{direction}_artinf' for s in SLOTS[direction]})
    return dict(hybrids=list(hyb.values()), arms=list(hyb), pairs={'emod': PIDS, 'emod_artinf': PIDS}, seeds=SEEDS, stop=END, models=MODELS)


def run(direction, cores):
    from common import swaps
    T = time.time()
    rows = swaps.runner.run(config(direction), out=STORE, cores=cores)
    print(f'{len(rows)} runs in {time.time() - T:.0f} s', flush=True)
    if rows:
        print(pd.DataFrame(rows).groupby('name').agg(n=('cell', 'size'), errors=('error', lambda e: (e.fillna('') != '').sum()), seconds=('seconds', 'mean')).to_string(), flush=True)


def smoke(direction, stop):
    from common import swaps
    from common.outputs import yearly
    cfg = dict(config(direction), stop=stop)
    sim = swaps.build(cfg['hybrids'][1], swaps.cells(cfg)[0], cfg)
    sim.init()
    h = sim.diseases.hiv
    print('txfactor', getattr(h, 'txfactor', None), 'emod tables', {k: v['ART_Multiplier_On_Transmission_Prob_Per_Act'] for k, v in getattr(getattr(sim.interventions, 'cascade', None), 'host', None).tables.items()} if direction == 'emod' and hasattr(getattr(sim.interventions, 'cascade', None), 'host') else '')
    sim.run()
    print(yearly(sim.analyzers.outputs)[['year', 'plhiv', 'on_art', 'new_infections']].tail(4).to_string(), flush=True)


def load(direction):
    import tables as t27 # analysis 27's
    from common import swaps
    cfg = config(direction)
    df = swaps.runner.load(cfg, out=STORE)
    names = {swaps.name(h): a for h, a in zip(cfg['hybrids'], cfg['arms'])}
    df['arm'] = df.name.map(names)
    scale = 100 if direction == 'emod' else t27.optima_scale()
    rows = []
    for (arm, cell), d in df.groupby(['arm', 'cell']):
        q = t27.quantities(d.drop(columns=['arm', 'cell', 'name', 'hybrid']), scale)
        q['arm'], q['cell'] = arm, cell
        rows.append(q.reset_index())
    return pd.concat(rows, ignore_index=True).assign(direction=direction)


def tables():
    import tables as t27
    cells = pd.concat([load('emod'), load('optima')], ignore_index=True)
    cells = cells[cells.year.isin(YEARS)]
    OUT.mkdir(exist_ok=True)
    cells.to_csv(OUT / 'cells.csv', index=False)
    own = cells[cells.arm == 'own'].groupby(['direction', 'year'])[Q].mean()
    gap = own.loc['optima'] - own.loc['emod'] # Optima′ − EMOD′, by year
    rows = []
    for direction in ('emod', 'optima'):
        c = cells[cells.direction == direction].pivot_table(index=['year', 'cell'], columns='arm', values=Q)
        for y in YEARS:
            for q in Q:
                d = (c.loc[y][(q, 'lever')] - c.loc[y][(q, 'own')]).to_numpy()
                m, lo, hi, n = t27.ci(d)
                g = gap.loc[y, q] * (1 if direction == 'emod' else -1) # The step's direction: towards the other model
                rows.append(dict(direction=direction, year=y, q=q, own=c.loc[y][(q, 'own')].mean(), lever=c.loc[y][(q, 'lever')].mean(), delta=m, lo=lo, hi=hi, n=n,
                                 gap=g, share_of_gap=m/g if g else np.nan))
    st = pd.DataFrame(rows)
    st.to_csv(OUT / 'steps.csv', index=False)
    pd.set_option('display.width', 220)
    lines = ['Own arms (mean over cells):', own.round(1).to_string(), '',
             'Lever − own, paired by cell (95% t interval); share_of_gap = delta / (other model − this model), own arms:',
             st.to_string(index=False, float_format=lambda x: f'{x:.3g}')]
    (OUT / 'report.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd in ('emod', 'optima'):
        run(cmd, int(sys.argv[2]) if len(sys.argv) > 2 else 8)
    elif cmd == 'smoke':
        smoke(sys.argv[2], float(sys.argv[3]))
    elif cmd == 'tables':
        tables()

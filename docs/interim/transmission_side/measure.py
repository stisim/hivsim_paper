"""
Transmission, seeding and population measured the same way in EMOD′, Optima′ (levels 1 and 2) and HIVsim
(docs/interim/transmission_side/transmission.md): each model as the swap runner builds it (all slots its own), with
`TxTrack` watching every person each step, after the model's own log of the step's sexual transmissions (common/outputs.py).

    python measure.py runs [CORES]   # small runs, one pickle each in raw_results/transmission_side/ (gitignored)
    python measure.py summary        # stage.csv, age_sex.csv, pyramid.csv, growth.csv (and printed)
    python measure.py others         # other_models.csv: Synthesis′ and the TLO port, from their stored runs (paths below)

Measured, by calendar year (Malawi):
- person-years of people with HIV, and the sexual transmissions they cause, by the source's stage at the end of the
  step (both read at the same moment): acute (each model's own acute stage, untreated); untreated by CD4 (≥ 350,
  200-350, < 200); on ART on the suppressive arm; on ART not on it. For EMOD′, also its AIDS stage (the last 9 months
  of the prognosis, ×10 per act), a subset of the untreated;
- transmissions by the source's sex and 5-year age band and the recipient's band (the heatmap);
- the population by sex and 5-year band, averaged over the year's steps, times the agents' scale (the pyramid and growth).
The source is whoever the model names: a partner traced over an edge (EMOD′, HIVsim, Optima′ level 2), or an agent
drawn by the shares of Optima's force of infection (Optima′ level 1). Only sexual transmissions (not from mother to child).
Env: PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python
"""
import os
os.environ.setdefault('NUMBA_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import sys
import pickle
import time
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
STORE = REPO / 'raw_results' / 'transmission_side'
Y0, Y1 = 1960, 2026 # Accumulator years
STOP = 2025
RUNS = { # run label: (model, factory file, slots and options, parameter sets, seeds)
    'emod': ('emod', 'models/emod/v4/components.py', dict(D='emod', RN='emod', S='emod', T='emod', H='emod', C='emod'), [0, 25, 50], 2),
    'optima': ('optima', 'models/optima/v4/components.py', dict(D='optima', S='optima', T='optima', H='optima', C='optima'), [0], 4),
    'optima_l2': ('optima', 'models/optima/v4/components.py', dict(D='optima', N='optima', S='optima', T='optima', H='optima', C='optima', network=True), [0], 2),
    'hivsim': ('hivsim', 'models/hivsim/components.py', dict(D='hivsim', RN='hivsim', V='hivsim', C='hivsim'), [0], 8),
}
STAGES = ['acute', 'cd4_350plus', 'cd4_200_350', 'cd4_lt200', 'art_supp', 'art_nonsupp']
NA = 20 # 5-year age bands, 0 to 95+
# Other models' stored runs (not in this repo; read by `others`)
SYNTH_RUNS = Path(os.environ.get('SYNTH_RUNS', 'raw_results/synthesis/draws200')) # Synthesis′ draws (set SYNTH_RUNS to elsewhere)
TLO_RUNS = Path(os.environ.get('TLO_RUNS', 'raw_results/tlo_runs')) # TLO (Starsim port) runs from analysis 35


def stage_of(sim, host, uids):
    """ Each one's stage (an index into STAGES), from the model's own disease; and for EMOD′, whether in its AIDS stage """
    hiv = sim.diseases.hiv
    st = host.cascade_stage(uids)
    on, sup = np.asarray(st['on_art'], bool), np.asarray(st['suppressive'], bool)
    cd4 = np.asarray(host.cd4(uids), float)
    aids = np.zeros(len(uids), bool)
    if hasattr(hiv, 'stage') and hasattr(hiv, 'art'): # EmodH
        from models.emod.v4.hiv import ACUTE, AIDS
        acute = hiv.stage.raw[uids] == ACUTE
        aids = (hiv.stage.raw[uids] == AIDS) & ~on
    elif hasattr(hiv, 'band'): # OptimaH: band 0 is acute
        acute = hiv.band.raw[uids] == 0
    else: # sti.HIV
        acute = hiv.acute.raw[uids]
    s = np.select([on & sup, on, acute, cd4 >= 350, cd4 >= 200], [4, 5, 0, 1, 2], 3)
    return s, aids


def make_track():
    import starsim as ss

    class TxTrack(ss.Analyzer):
        """ Person-years with HIV and transmissions by the source's stage; transmissions by source and recipient age and sex; the population by age and sex """
        def __init__(self, **kwargs):
            super().__init__(name='txtrack', **kwargs)
            n = Y1 - Y0
            self.py = np.zeros((n, len(STAGES), 2)) # Year × stage × sex
            self.tx = np.zeros((n, len(STAGES), 2)) # Year × source stage × source sex
            self.aids = np.zeros((n, 2)) # EMOD′'s AIDS stage: person-years, transmissions
            self.age = np.zeros((n, 2, NA, NA)) # Year × source sex × source band × recipient band
            self.pop = np.zeros((n, 2, NA)) # Year × sex × band, person-years
            self.unknown = 0 # Transmissions with no source
            return

        def step(self):
            out = self.sim.analyzers.outputs
            host = out.host
            ppl, now, dt = self.sim.people, self.t.now('year'), self.t.dt_year
            yi = int(np.floor(now + 1e-9)) - Y0
            if not 0 <= yi < Y1 - Y0:
                return
            au = ppl.auids
            au = au[(ppl.ti_dead.raw[au] != self.ti)]
            age = np.asarray(host.age_years(au), float)
            au, age = au[age >= 0], age[age >= 0]
            fem = np.asarray(host.female(au), bool).astype(int)
            band = np.clip((age//5).astype(int), 0, NA - 1)
            np.add.at(self.pop[yi], (fem, band), dt)
            inf = np.asarray(host.infected(au), bool)
            u = au[inf]
            s, aids = stage_of(self.sim, host, u)
            np.add.at(self.py[yi], (s, fem[inf]), dt)
            self.aids[yi, 0] += aids.sum()*dt
            dst, src = out.pairs(self.sim)
            dst, src = np.asarray(dst, int), np.asarray(src, int)
            self.unknown += int((src < 0).sum())
            keep = src >= 0
            dst, src = ss.uids(dst[keep]), ss.uids(src[keep])
            if len(src):
                ss_, sa = stage_of(self.sim, host, src)
                sf = np.asarray(host.female(src), bool).astype(int)
                np.add.at(self.tx[yi], (ss_, sf), 1)
                self.aids[yi, 1] += sa.sum()
                ab = lambda x: np.clip((np.maximum(np.asarray(host.age_years(x), float), 0)//5).astype(int), 0, NA - 1)
                np.add.at(self.age[yi], (sf, ab(src), ab(dst)), 1)
            return

    return TxTrack


def run_one(args):
    label, pid, seed = args
    out = STORE / f'{label}_p{pid}_s{seed}.pkl'
    if out.exists():
        return label, pid, seed, 0.0, ''
    try:
        from common import swaps
        model, path, choice, pids, seeds = RUNS[label]
        cfg = dict(pairs={model: [pid]}, seeds=1, stop=STOP, models={model: path})
        cell = dict(swaps.cells(cfg)[0], seed=seed, cell=f'p{pid}_s{seed}')
        sim = swaps.build(dict(choice), cell, cfg)
        sim.pars['analyzers'] = list(sim.pars['analyzers']) + [make_track()()]
        T = time.time()
        sim.run()
        tr = sim.analyzers.txtrack # Scale: EMOD′'s SCALE (people per agent, models/emod/v4/components.py) isn't the sim's pop_scale
        res = dict(py=tr.py, tx=tr.tx, aids=tr.aids, age=tr.age, pop=tr.pop, unknown=tr.unknown, scale=100.0 if model == 'emod' else float(sim.pop_scale or 1), dt=tr.t.dt_year)
        STORE.mkdir(parents=True, exist_ok=True)
        out.write_bytes(pickle.dumps(res))
        return label, pid, seed, time.time() - T, ''
    except Exception:
        import traceback
        return label, pid, seed, 0.0, traceback.format_exc()


def runs(cores):
    from concurrent.futures import ProcessPoolExecutor
    jobs = [(m, p, 100*i + s) for m, (_, _, _, pids, seeds) in RUNS.items() for i, p in enumerate(pids) for s in range(1, seeds + 1)]
    jobs.sort(key=lambda j: j[0] != 'optima_l2') # The slowest first
    with ProcessPoolExecutor(cores) as ex:
        for r in ex.map(run_one, jobs):
            print(*r[:4], r[4][-2000:], flush=True)


PERIODS = [(1990, 2000), (2000, 2010), (2010, 2015), (2015, 2020), (2020, 2025)]


def wpp():
    """ UN WPP Malawi, people by year × sex (0 male, 1 female) × 5-year band (models/hivsim/malawi/data/malawi_population.csv) """
    d = pd.read_csv(REPO / 'models/hivsim/malawi/data/malawi_population.csv')
    d = d.assign(band=np.clip(d.AgeStart//5, 0, NA - 1), sex=(d.Sex == 'Female').astype(int))
    return d.groupby(['Time', 'sex', 'band']).Value.sum()


def summary():
    stage_rows, age_rows, pyr_rows, growth_rows = [], [], [], []
    w = wpp()
    for label in RUNS:
        files = sorted(STORE.glob(f'{label}_p*.pkl'))
        if not files:
            continue
        rs = [pickle.loads(f.read_bytes()) for f in files]
        S = {k: sum(r[k] for r in rs) for k in ('py', 'tx', 'aids', 'age')}
        print(label, len(rs), 'runs; transmissions with no source:', sum(r['unknown'] for r in rs))
        for a, b in PERIODS:
            sl = slice(a - Y0, b - Y0)
            py, tx = S['py'][sl].sum(0), S['tx'][sl].sum(0) # stage × sex
            if py.sum() == 0:
                continue
            row = dict(model=label, period=f'{a}-{b - 1}', runs=len(rs), tx_n=tx.sum(), py_n=py.sum(), tx_per_py=tx.sum()/py.sum())
            for i, s in enumerate(STAGES):
                row[f'share_{s}'] = tx[i].sum()/tx.sum() if tx.sum() else np.nan
                row[f'rate_{s}'] = tx[i].sum()/py[i].sum() if py[i].sum() else np.nan
                row[f'pyshare_{s}'] = py[i].sum()/py.sum()
            untreated = slice(0, 4)
            row['rate_untreated'] = tx[untreated].sum()/py[untreated].sum()
            row['rate_m'], row['rate_f'] = tx[:, 0].sum()/py[:, 0].sum(), tx[:, 1].sum()/py[:, 1].sum()
            row['share_src_female'] = tx[:, 1].sum()/tx.sum() if tx.sum() else np.nan
            ai = S['aids'][sl].sum(0)
            row['share_emod_aids'] = ai[1]/tx.sum() if label == 'emod' else np.nan
            row['rate_emod_aids'] = ai[1]/ai[0] if label == 'emod' and ai[0] else np.nan
            stage_rows.append(row)
        # Age and sex of source and recipient, 2015-2024
        A = S['age'][2015 - Y0:2025 - Y0].sum(0)
        for sf in (0, 1):
            for i in range(NA):
                for j in range(NA):
                    if A[sf, i, j]:
                        age_rows.append(dict(model=label, period='2015-2024', src_female=sf, src_age=5*i, dst_age=5*j, n=A[sf, i, j], share=A[sf, i, j]/A.sum()))
        # Population: pyramid in 2020 and growth, scaled
        P = np.mean([r['pop']*r['scale'] for r in rs], axis=0) # Person-years in a year = mean population
        for sex in (0, 1):
            for i in range(NA):
                pyr_rows.append(dict(model=label, year=2020, female=sex, age=5*i, pop=P[2020 - Y0, sex, i], share=P[2020 - Y0, sex, i]/P[2020 - Y0].sum(),
                                     wpp=w.get((2020, sex, i), np.nan), wpp_share=w.get((2020, sex, i), np.nan)/w.loc[2020].sum()))
        for y in range(Y0, STOP):
            if P[y - Y0].sum() > 0:
                growth_rows.append(dict(model=label, year=y, pop=P[y - Y0].sum(), pop_15_49=P[y - Y0, :, 3:10].sum(), wpp=w.loc[y].sum() if y in w.index.get_level_values(0) else np.nan))
    for sex in (0, 1): # WPP alone, for the figures
        for i in range(NA):
            pyr_rows.append(dict(model='wpp', year=2020, female=sex, age=5*i, pop=w.get((2020, sex, i)), share=w.get((2020, sex, i))/w.loc[2020].sum()))
    pd.DataFrame(stage_rows).round(5).to_csv(HERE / 'stage.csv', index=False)
    pd.DataFrame(age_rows).round(6).to_csv(HERE / 'age_sex.csv', index=False)
    pd.DataFrame(pyr_rows).round(5).to_csv(HERE / 'pyramid.csv', index=False)
    g = pd.DataFrame(growth_rows)
    g['growth'] = g.groupby('model')['pop'].pct_change()
    g.round(5).to_csv(HERE / 'growth.csv', index=False)
    with pd.option_context('display.width', 250, 'display.max_columns', 40):
        print(pd.DataFrame(stage_rows).round(3).to_string())


def others():
    """ other_models.csv: Synthesis′ (18 accepted draws of draws200: sources by VL band, recipients by age and sex) and
    the TLO port (analysis 35's mihpsa runs: infections per infectious person-year by source sex, recipients by age and
    sex, population growth), from their stored runs """
    rows = []
    win = SYNTH_RUNS / 'windows.csv'
    if win.exists():
        acc = pd.read_csv(win)
        acc = acc[acc['all'].astype(bool)] # The draws that pass the Malawi rejection windows
        runs = [f'd{d:04d}_s{s:03d}' for d, s in zip(acc.draw, acc.seed)]
        log = pd.concat([pd.read_csv(SYNTH_RUNS / f'{r}_log.csv.gz').assign(run=r) for r in runs])
        out = pd.concat([pd.read_csv(SYNTH_RUNS / f'{r}.csv.gz').assign(run=r) for r in runs])
        log = log[log.route.isin([0, 1])] # Sexual: new partners (0), the long-term partner (1); not seeds (2)
        basis = f'measured: {len(runs)} accepted draws x 1 seed, 100k agents (synth-explore draws200)'
        for a, b in PERIODS:
            m = (log.year >= a) & (log.year < b)
            n = m.sum()
            for band in range(1, 7):
                rows.append(dict(model='synthesis', period=f'{a}-{b - 1}', metric=f'share_vl{band}', value=((log.vl_source == band) & m).sum()/n, basis=basis + '; sources by VL band (6 = primary)'))
            for r in (0, 1):
                mm = m & (log.route == r)
                rows.append(dict(model='synthesis', period=f'{a}-{b - 1}', metric=f'share_primary_route{r}', value=((log.vl_source == 6) & mm).sum()/mm.sum(), basis=basis + '; route 0 new partners, 1 long-term partner'))
            rows.append(dict(model='synthesis', period=f'{a}-{b - 1}', metric='share_route1', value=(m & (log.route == 1)).sum()/n, basis=basis))
            o = out[(out.year >= a) & (out.year < b)]
            rows.append(dict(model='synthesis', period=f'{a}-{b - 1}', metric='tx_per_py', value=n/(o.hiv15.sum()*0.25), basis=basis + '; sexual transmissions per person-year with HIV, 15+'))
        m = (log.year >= 2015) & (log.year < 2025)
        for fem in (0, 1):
            for lo in range(15, 65, 5):
                rows.append(dict(model='synthesis', period='2015-2024', metric=f'dst_{"f" if fem else "m"}_{lo}', value=((log.female == bool(fem)) & (log.age >= lo) & (log.age < lo + 5) & m).sum()/m.sum(), basis=basis + '; recipients (sources have no age or sex in proportional mode)'))
        g = out.groupby('year').alive15.mean()
        ref = g[(g.index >= 2022.5) & (g.index < 2022.75)].mean()
        for y in range(1985, 2025):
            rows.append(dict(model='synthesis', period=str(y), metric='pop15', value=g[(g.index >= y) & (g.index < y + 1)].mean()/ref*11.85e6, basis=basis + '; 15+, scaled to 11.85M in 2022.5'))
    files = sorted(TLO_RUNS.glob('mihpsa_n150000_s*.pkl'))
    if files:
        rs = [pickle.loads(f.read_bytes()) for f in files]
        for r in rs:
            r['polls'] = pd.DataFrame(r['polls'])
        P = pd.concat([r['polls'] for r in rs]).groupby('year').mean(numeric_only=True)
        for y, p in P.iterrows():
            im = sum(v for k, v in p.items() if k.startswith('src_m_'))
            ifm = sum(v for k, v in p.items() if k.startswith('src_f_'))
            rows.append(dict(model='tlo', period=str(int(y)), metric='inf_per_infectious_m', value=p.scheduled_inf_f/im if im else np.nan, basis='analysis 35 mihpsa runs: infections of women per unsuppressed man 15-80, same for every stage'))
            rows.append(dict(model='tlo', period=str(int(y)), metric='inf_per_infectious_f', value=p.scheduled_inf_m/ifm if ifm else np.nan, basis='same, men per unsuppressed woman'))
        inf = pd.concat([pd.DataFrame(r['infections']) for r in rs])
        inf = inf[inf.day >= 0]
        inf['age'] = (inf.day - inf.dob)/365.25
        inf['year'] = 2010 + inf.day/365.25
        m = (inf.year >= 2015) & (inf.year < 2025) & (inf.age >= 15)
        for fem in (0, 1):
            for lo in range(15, 65, 5):
                rows.append(dict(model='tlo', period='2015-2024', metric=f'dst_{"f" if fem else "m"}_{lo}', value=((inf.female == bool(fem)) & (inf.age >= lo) & (inf.age < lo + 5) & m).sum()/m.sum(), basis='analysis 35 mihpsa runs: recipients 15+ (infections at birth excluded); sources have no age'))
        snaps = pd.concat([pd.DataFrame(r['snaps']) for r in rs]).groupby('year').mean(numeric_only=True)
        for y, s in snaps.iterrows():
            rows.append(dict(model='tlo', period=str(int(y)), metric='pop', value=s['pop']*rs[0]['scaling_factor'] if s['pop'] < 1e6 else s['pop'], basis='analysis 35 mihpsa runs, 1 Jan, scaled'))
    pd.DataFrame(rows).to_csv(HERE / 'other_models.csv', index=False)
    print(pd.DataFrame(rows).to_string())


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'summary'
    if what == 'runs':
        runs(int(sys.argv[2]) if len(sys.argv) > 2 else 12)
    elif what == 'one': # A quick check: one run, short, kept apart from the store
        STOP = int(sys.argv[3]) if len(sys.argv) > 3 else 1995
        STORE = STORE.parent / 'transmission_side_check'
        print(run_one((sys.argv[2], RUNS[sys.argv[2]][3][0], 1)))
    elif what == 'others':
        others()
    else:
        summary()

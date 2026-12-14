"""Slide figures for the 15 Dec 2026 review: what swapping EMOD′'s network for HIVsim's means, on the same people.

Runs three small simulations and records their sexual networks (`run`), then draws the figures from the records (`figures`).

- HIVsim's network: hybrid D=hivsim, RN=hivsim, V=emod, C=emod (HHEE of analysis 16), built by the swap runner.
- EMOD′'s network: hybrid D=hivsim, RN=emod, V=emod, C=emod (HEEE), the same hybrid with only RN (risk and network)
  swapped. Common random numbers: the same people (HIVsim's demography, same uids) in both arms. HIVsim's own V can't
  run on EMOD′'s network yet (sti.HIV's seeding reads StructuredSexual's risk groups), so both arms carry EMOD′'s
  disease and cascade: the step RN of analysis 16's path.
- Optima′ level 2 (one-off contacts, models/optima/v4/acts.py) on its own agents (Optima′'s demography: other people).

All at 10,000 agents (Optima′ 20,000), one seed, to 2016. Records go to raw_results/networks/ (gitignored).

Run from the repo root:
    python docs/interim/networks/make_network_figures.py run       # about 1 min, 3 processes
    python docs/interim/networks/make_network_figures.py figures
Writes PNG + SVG (and a GIF) to docs/interim/networks/. Notes: docs/interim/networks/figures_networks.md.
"""
import os
for k in ('RAYON_NUM_THREADS', 'NUMBA_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(k, '1')
import sys
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
RAW = REPO / 'raw_results' / 'networks'
sys.path.insert(0, str(REPO))

SEED = 1
STOP = 2016
REC = (2003, 2016) # Years recorded
N_HIV = 10_000
N_OPT = 20_000
OPT_SUBSET = 4000 # Optima′: own acts recorded for this many agents (drawn at the first recorded step)
ARMS = dict(
    hivsim=dict(D='hivsim', RN='hivsim', V='emod', C='emod'),
    emod=dict(D='hivsim', RN='emod', V='emod', C='emod'),
)
# Shared partnership kinds: 0 long, 1 medium, 2 short (one step or brief), 3 commercial
KIND_OF = dict(
    hivsim=np.array([0, 1, 2, 3]),  # StructuredSexual: stable, casual, onetime, sw
    emod=np.array([2, 1, 0, 3]),    # EmodNetwork: TRANSITORY, INFORMAL, MARITAL, COMMERCIAL
    optima=np.array([0, 1, 3]),     # OptimaActs: regular, casual, commercial
)


def recorder(model):
    import starsim as ss

    class EdgeRecorder(ss.Analyzer):
        """ Each step in REC: every sexual edge (both partners, shared kind, step formed, intended duration, acts and
        condom use this step); and once a year (mid-year) each person's age, sex and sex-work status """
        def __init__(self, **kwargs):
            super().__init__(name='edgerec', **kwargs)
            self.e, self.p = [], []
            self.subset = None
            return

        def net(self):
            nets = self.sim.networks
            return nets[dict(hivsim='structuredsexual', emod='emodnet', optima='optima_acts')[model]]

        def step(self):
            year = self.t.now('year')
            if not (REC[0] <= year < REC[1]):
                return
            nw, ppl, ti = self.net(), self.sim.people, self.ti
            e = nw.edges
            p1, p2 = np.asarray(e.p1, int), np.asarray(e.p2, int)
            if model == 'hivsim':
                typ, start, dur = np.asarray(e.edge_type).astype(int), np.asarray(e.ti_formed, int), np.asarray(e.dur, float)
            elif model == 'emod':
                typ, start, dur = np.asarray(e.type, int), np.asarray(e.start, int), np.asarray(e.dur, float)
            else:
                if self.subset is None:
                    au = np.asarray(ppl.auids)
                    au = au[ppl.age.raw[au] >= 10]
                    self.subset = np.zeros(ppl.uid.len_tot*3, bool)
                    self.subset[np.random.default_rng(SEED).choice(au, OPT_SUBSET, replace=False)] = True
                keep = self.subset[p2]
                p1, p2 = p1[keep], p2[keep]
                typ, start, dur = np.asarray(e.kind, int)[keep], np.full(keep.sum(), ti), np.ones(keep.sum())
            acts = np.ones(len(p1)) if model == 'optima' else np.asarray(e.acts, float)
            cond = np.asarray(e.condoms, float) if model != 'optima' else np.asarray(e.condoms, float)[keep]
            self.e.append(pd.DataFrame(dict(p1=p1, p2=p2, kind=KIND_OF[model][typ], start=start, dur=dur, acts=acts, condoms=cond, ti=ti)))
            # People, mid-year
            if abs((year % 1) - 0.5) < 0.5*self.t.dt_year - 1e-9:
                au = np.asarray(ppl.auids)
                female = ppl.female.raw[au].astype(bool)
                if model == 'hivsim':
                    fsw, client = np.asarray(nw.fsw.raw[au], bool), np.asarray(nw.client.raw[au], bool)
                    risk = np.asarray(nw.risk_group.raw[au])
                elif model == 'emod':
                    risk = np.asarray(ppl.risk.raw[au])
                    fsw, client = female & (risk == 2), ~female & (risk == 2)
                else:
                    import poplabel as pl
                    pop = ppl.optima_pop.raw[au]
                    fsw, client, risk = pop == pl.FSW, pop == pl.CLIENTS, pop
                parent = np.asarray(ppl.parent.raw[au]) # With the age, who a newborn is across arms (their UIDs shift once births differ)
                self.p.append(pd.DataFrame(dict(uid=au, parent=parent, year=int(year), age=ppl.age.raw[au], female=female, fsw=fsw, client=client, risk=risk)))
            return

        def finalize(self):
            super().finalize()
            e = pd.concat(self.e, ignore_index=True)
            self.edges = e
            self.people = pd.concat(self.p, ignore_index=True)
            return

    return EdgeRecorder()


def run_one(arm):
    import time
    t0 = time.time()
    RAW.mkdir(parents=True, exist_ok=True)
    if arm == 'optima':
        sys.path.insert(0, str(REPO / 'models' / 'optima' / 'v4'))
        import components as oc
        sim = oc.make_sim(seed=SEED, stop=STOP, n_agents=N_OPT, outputs=False, analyzers=[recorder('optima')], network=True)
    else:
        from common import swaps
        cfg = dict(pairs={'hivsim': [0], 'emod': [0]}, seeds=1, stop=STOP)
        cell = swaps.cells(cfg)[0]
        sim = swaps.build(ARMS[arm], cell, cfg, outputs=False)
        sim.pars.analyzers = list(sim.pars.analyzers or []) + [recorder(arm)]
    sim.run()
    r = sim.analyzers.edgerec
    dt, start = float(sim.t.dt_year), float(sim.t.yearvec[0])
    # One row per partnership: first and last step seen, intended duration, acts and condom use over the record
    g = r.edges.groupby(['p1', 'p2', 'kind', 'start'], sort=False)
    spans = g.agg(first=('ti', 'min'), last=('ti', 'max'), dur0=('dur', 'first'), acts=('acts', 'sum'), condoms=('condoms', 'mean')).reset_index()
    first_ti = spans['first']
    spans['dur_total'] = (first_ti - spans.start + spans.dur0)*dt # Intended length (years), at first sight
    spans['t0'] = start + spans.start*dt
    spans['t1'] = start + (spans['last'] + 1)*dt # End of the last step it was present
    spans.drop(columns=['dur0']).to_pickle(RAW / f'spans_{arm}.pkl.gz')
    yr = start + r.edges.ti*dt
    r.edges[(yr >= 2010 - 1e-9) & (yr < 2011 - 1e-9)].to_pickle(RAW / f'edges2010_{arm}.pkl.gz') # Each step's edges in 2010, for acts
    r.people.to_pickle(RAW / f'people_{arm}.pkl.gz')
    meta = dict(arm=arm, dt=dt, start=start, seconds=round(time.time() - t0, 1), edges_rows=len(r.edges), partnerships=len(spans))
    pd.Series(meta).to_json(RAW / f'meta_{arm}.json')
    print(meta)


def run():
    procs = [subprocess.Popen([sys.executable, __file__, 'run_one', a]) for a in ('hivsim', 'emod', 'optima')]
    assert all(p.wait() == 0 for p in procs)


# Figures ---------------------------------------------------------------------------------------------------------------

# Reference palette (dataviz skill, references/palette.md, light mode), as docs/interim/make_fidelity_figures.py
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2, GRID, AXIS, FAINT = '#191919', '#666666', '#e7e7e7', '#c2c2c2', '#d4d4d4'
KINDS = ['Long', 'Medium', 'Short', 'Commercial']
KIND_COLOR = [BLUE, ORANGE, AQUA, INK] # First three slots (they pass all pairs); commercial in ink, with its own line style
KIND_NAMES = dict(
    hivsim=['stable', 'casual', 'one-time (1 month)', 'sex work (1 month)'],
    emod=['marital', 'informal', 'transitory', 'commercial (1 month)'],
    optima=['regular act', 'casual act', '', 'commercial act'],
)
LABEL = dict(hivsim='HIVsim', emod='EMOD′', optima='Optima′ level 2')
SNAP = 2010
SLIDE = (13.33, 7.5)


def style():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 15,
        'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'axes.titlesize': 17, 'axes.titlecolor': INK,
        'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'axes.titlepad': 10,
        'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
        'axes.grid': False, 'grid.color': GRID, 'grid.linewidth': 1, 'axes.axisbelow': True,
        'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
        'svg.fonttype': 'none', 'figure.facecolor': 'white', 'text.color': INK,
    })
    return plt


def frame(fig, title, subtitle, note=None):
    fig.text(0.03, 0.965, title, fontsize=22, weight='bold', color=INK, va='top')
    fig.text(0.03, 0.9, subtitle, fontsize=15, color=INK2, va='top')
    if note:
        fig.text(0.03, 0.015, note, fontsize=11.5, color=INK2, va='bottom')


def save(fig, name):
    import matplotlib.pyplot as plt
    for ext in ('png', 'svg'):
        fig.savefig(HERE / f'{name}.{ext}', dpi=150)
    plt.close(fig)
    print('wrote', HERE / f'{name}.png')


def load():
    """ The records: spans, people (with `key`, who they are across arms) and 2010's edges, by arm """
    S = {a: pd.read_pickle(RAW / f'spans_{a}.pkl.gz') for a in ('hivsim', 'emod', 'optima')}
    P = {a: pd.read_pickle(RAW / f'people_{a}.pkl.gz') for a in ('hivsim', 'emod', 'optima')}
    E = {a: pd.read_pickle(RAW / f'edges2010_{a}.pkl.gz') for a in ('hivsim', 'emod', 'optima')}
    for a in ('hivsim', 'emod'):
        P[a]['key'] = person_key(P[a])
    return S, P, E


def person_key(p):
    """ Who a person is across the two arms. The 1985 population keeps its UIDs. A newborn's UID shifts as soon as the
    arms' births differ (HIV deaths differ, so mothers differ), and newborns' slots are their UIDs, so their draws
    (their sex among them) aren't paired across arms; so a newborn is the child of the same mother born in the same
    month, with the same sex. Newborns of newborns (none are adults by 2015) get no key """
    born = np.round((p.year + 0.5 - p.age)*12).astype(int)
    k = np.where(p.uid < N_HIV, 'u' + p.uid.astype(str),
                 np.where((p.parent >= 0) & (p.parent < N_HIV), 'm' + p.parent.astype(str) + '_' + born.astype(str) + np.where(p.female, 'f', 'm'), ''))
    return k


def matched(P, year):
    """ People alive mid-`year` in both arms, by key: a table with each arm's UID and the shared age and sex """
    out = []
    for a in ('hivsim', 'emod'):
        p = P[a][(P[a].year == year) & (P[a].key != '')].drop_duplicates('key', keep=False).set_index('key')
        out.append(p[['uid', 'age', 'female', 'fsw', 'client']].add_suffix('_' + a))
    m = out[0].join(out[1], how='inner')
    assert np.allclose(m.age_hivsim, m.age_emod) and (m.female_hivsim == m.female_emod).all()
    return m.rename(columns=dict(age_hivsim='age', female_hivsim='female')).drop(columns=['age_emod', 'female_emod'])


def active(s, t0, t1):
    return s[(s.t0 < t1 - 1e-9) & (s.t1 > t0 + 1e-9)]


def fig_snapshot(S, P, plt, rng):
    """ Figure 1: the same ~250 people, partnerships during 2010 in each arm; Optima′ level 2's acts for 12 of its own agents """
    m = matched(P, SNAP)
    adults = m[(m.age >= 15) & (m.age < 50)]
    egos = pd.concat([adults[adults.female].sample(40, random_state=3), adults[~adults.female].sample(40, random_state=4)])
    nodes = set(egos.index)
    keys = {a: pd.Series(m.index, index=m[f'uid_{a}'].values) for a in ('hivsim', 'emod')}
    yr = {a: active(S[a], SNAP, SNAP + 1).assign(k1=lambda d, a=a: d.p1.map(keys[a]), k2=lambda d, a=a: d.p2.map(keys[a])).dropna(subset=['k1', 'k2']) for a in ('hivsim', 'emod')}
    for a in ('hivsim', 'emod'): # Partners of the egos, by lasting partnerships, and the FSW their client egos visit
        y = yr[a]
        for k in (0, 1, 2):
            e = y[y.kind == k]
            nodes |= set(e.k2[e.k1.isin(egos.index)]) | set(e.k1[e.k2.isin(egos.index)])
        e = y[y.kind == 3]
        nodes |= set(e.k2[e.k1.isin(egos.index)])
    nodes = m.loc[sorted(nodes)]
    nodes = nodes[(nodes.age >= 15) & (nodes.age < 65)]
    jit = pd.Series(rng.random(len(nodes)), index=nodes.index)
    pos = pd.DataFrame(dict(x=nodes.age, y=np.where(nodes.female, 0.02 + 0.16*jit, 0.82 + 0.16*jit)), index=nodes.index)

    fig = plt.figure(figsize=SLIDE)
    axs = [fig.add_axes(r) for r in ([0.085, 0.29, 0.33, 0.46], [0.47, 0.29, 0.33, 0.46], [0.84, 0.29, 0.145, 0.46])]
    frame(fig, 'Same people: HIVsim\'s partnerships mostly last; EMOD′\'s turn over',
          'Each dot is one adult, placed by age (men above, women below); each line is a partnership at any time in 2010',
          f'A, B: the same {len(nodes)} people ({len(egos)} drawn at random aged 15–49, and their partners); only risk groups and network differ\n(HIVsim\'s demography, EMOD′\'s disease and cascade in both). Hollow dots: no partner in 2010. C: Optima′ level 2 on its own agents (other people): every act\nof 12 people in 2010, each act with a partner drawn afresh (one-off contacts).')
    lw = [2.0, 1.6, 1.2, 0.8]
    ls = ['-', '-', '-', (0, (2, 1.5))]
    for ax, a, lab in zip(axs[:2], ('hivsim', 'emod'), ('A', 'B')):
        e = yr[a][yr[a].k1.isin(pos.index) & yr[a].k2.isin(pos.index)]
        for k in (3, 2, 1, 0):
            ek = e[e.kind == k].drop_duplicates(['k1', 'k2'])
            for k1, k2 in zip(ek.k1, ek.k2):
                ax.plot([pos.x[k1], pos.x[k2]], [pos.y[k1], pos.y[k2]], color=KIND_COLOR[k], lw=lw[k], ls=ls[k], alpha=0.75, zorder=1, solid_capstyle='round')
        has = set(e.k1) | set(e.k2)
        draw_nodes(ax, pos, nodes, has, nodes[f'fsw_{a}'], nodes[f'client_{a}'])
        n_part = egos.index.isin(list(has)).mean()
        ax.set_title(f'{lab}  {LABEL[a]}\'s network', loc='left', pad=30)
        ax.text(0.0, 1.03, f'{n_part:.0%} of the {len(egos)} drawn have a partner in 2010', transform=ax.transAxes, fontsize=12.5, color=INK2, va='bottom')
        axes_age(ax)
    # C: Optima′ level 2
    ax = axs[2]
    po = P['optima'][P['optima'].year == SNAP].set_index('uid')
    so = active(S['optima'], SNAP, SNAP + 1)
    import poplabel as pl
    actors = po.loc[po.index.intersection(so.p2.unique())]
    actors = actors[(actors.age >= 15) & (actors.age < 50) & (actors.risk != pl.MSM)]
    egos_o = pd.concat([actors[actors.female].sample(6, random_state=5), actors[~actors.female].sample(6, random_state=6)])
    eo = so[so.p2.isin(egos_o.index) & so.p1.isin(po.index)]
    allk = pd.Index(egos_o.index.tolist() + eo.p1.unique().tolist()).unique()
    pp = po.loc[allk]
    pp = pp[(pp.age >= 15) & (pp.age < 65)]
    jo = rng.random(len(pp))
    posc = pd.DataFrame(dict(x=pp.age, y=np.where(pp.female, 0.02 + 0.16*jo, 0.82 + 0.16*jo)), index=pp.index)
    eo = eo[eo.p1.isin(posc.index) & eo.p2.isin(posc.index)]
    for k in (3, 1, 0):
        ek = eo[eo.kind == k]
        for k1, k2 in zip(ek.p1, ek.p2):
            ax.plot([posc.x[k1], posc.x[k2]], [posc.y[k1], posc.y[k2]], color=KIND_COLOR[k], lw=0.4, ls='-', alpha=0.3, zorder=1)
    partners = posc.drop(egos_o.index, errors='ignore')
    ax.scatter(partners.x, partners.y, s=6, color=FAINT, zorder=2, linewidths=0)
    ex = posc.loc[egos_o.index.intersection(posc.index)]
    ax.scatter(ex.x, ex.y, s=70, color=INK, zorder=3, edgecolors='white', linewidths=1)
    ax.set_title('C  Optima′ L2', loc='left', pad=30)
    ax.text(0.0, 1.03, f'12 people, {eo.p1.nunique():,} partners', transform=ax.transAxes, fontsize=12.5, color=INK2, va='bottom')
    axes_age(ax)
    ax.set_xticks([15, 35, 55])
    ax.set_yticklabels([])
    # Legend
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=KIND_COLOR[k], lw=lw[k] + 0.6, ls=ls[k]) for k in range(4)]
    labs = ['Long: stable / marital / regular', 'Medium: casual / informal', 'Short: one-time / transitory', 'Commercial: sex work']
    h += [Line2D([], [], marker='D', ls='', color=INK, ms=8), Line2D([], [], marker='s', ls='', color=INK, ms=7)]
    labs += ['Female sex worker (in that arm)', 'Client (in that arm)']
    fig.legend(h, labs, loc='lower left', bbox_to_anchor=(0.03, 0.115), ncol=3, fontsize=11.5, handlelength=1.8, columnspacing=1.5)
    save(fig, 'networks1_snapshot_2010')
    return nodes, pos, keys


def draw_nodes(ax, pos, nodes, has, fsw, client):
    on = pos.index.isin(list(has))
    sw = (fsw | client).reindex(pos.index).values.astype(bool)
    ax.scatter(pos.x[on & ~sw], pos.y[on & ~sw], s=26, color='#8a8a8a', zorder=2, edgecolors='white', linewidths=0.6)
    ax.scatter(pos.x[~on & ~sw], pos.y[~on & ~sw], s=22, facecolors='white', edgecolors='#8a8a8a', linewidths=1, zorder=2)
    f = fsw.reindex(pos.index).values.astype(bool)
    c = client.reindex(pos.index).values.astype(bool)
    ax.scatter(pos.x[f], pos.y[f], s=70, marker='D', color=INK, zorder=3, edgecolors='white', linewidths=1)
    ax.scatter(pos.x[c], pos.y[c], s=55, marker='s', color=INK, zorder=3, edgecolors='white', linewidths=1)


def axes_age(ax):
    ax.set_xlim(14, 66)
    ax.set_ylim(-0.02, 1.02)
    ax.set_yticks([0.1, 0.9])
    ax.set_yticklabels(['Women', 'Men'], fontsize=14, color=INK)
    ax.tick_params(axis='y', length=0)
    ax.set_xticks([15, 25, 35, 45, 55, 65])
    ax.set_xlabel('Age in 2010')
    ax.spines['left'].set_visible(False)


def pack(spans):
    """ Greedy lanes for overlapping bars: a lane index per span (sorted by start) """
    ends, lane = [], []
    for t0, t1 in zip(spans.t0, spans.t1):
        for i, e in enumerate(ends):
            if e <= t0 + 1e-9:
                ends[i] = t1
                lane.append(i)
                break
        else:
            ends.append(t1)
            lane.append(len(ends) - 1)
    return np.array(lane, int)


def fig_swimlanes(S, P, plt):
    """ Figure 2: 30 people's partnerships, 2005–2015, HIVsim vs EMOD′; 10 of Optima′'s agents' acts """
    T0, T1 = 2005, 2015
    m0, m1 = matched(P, T0), matched(P, T1 - 1)
    m = m0.loc[m0.index.intersection(m1.index)]
    m = m[(m.age >= 18) & (m.age < 36)] # 18–35 in 2005
    sw = m[(m.fsw_hivsim | m.fsw_emod | m.client_hivsim | m.client_emod)]
    rest = m.drop(sw.index)
    pick = pd.concat([sw.sample(min(5, len(sw)), random_state=7), rest[rest.female].sample(13, random_state=8), rest[~rest.female].sample(12, random_state=9)])
    # Ever FSW or client in 2005–2014, per arm, for the row labels
    ever = {}
    for a in ('hivsim', 'emod'):
        pa = P[a][(P[a].year >= T0) & (P[a].year < T1)]
        pa = pa[pa.key.isin(pick.index)]
        ever[a] = pa.groupby('key')[['fsw', 'client']].any()
    pick = pick.assign(sex=np.where(pick.female, 0, 1)).sort_values(['sex', 'age'])
    fig = plt.figure(figsize=SLIDE)
    frame(fig, 'Over ten years: one partner for life in HIVsim, a succession in EMOD′',
          'One row per person (aged 18–35 in 2005), one bar per partnership; bars stacked in a row are concurrent',
          'A, B: the same people (as Figure 1). Ticks under a row: one-month partnerships (HIVsim\'s one-time and sex work, EMOD′\'s commercial). ◆ / ■: ever a female\n'
          'sex worker / client in 2005–14, in that arm. C: Optima′ level 2, 10 of its own agents (other people, same ages); each tick is one act with a fresh partner.')
    axs = [fig.add_axes([0.08, 0.175, 0.36, 0.635]), fig.add_axes([0.47, 0.175, 0.36, 0.635]), fig.add_axes([0.86, 0.175, 0.12, 0.635])]
    n = len(pick)
    for ax, a, lab in zip(axs[:2], ('hivsim', 'emod'), ('A', 'B')):
        s = active(S[a], T0, T1)
        uid = pick[f'uid_{a}']
        for r, (key, u) in enumerate(uid.items()):
            y0 = n - 1 - r
            mine = s[(s.p1 == u) | (s.p2 == u)].sort_values('t0')
            brief = mine[(mine.t1 - mine.t0) < 0.09]
            durable = mine.drop(brief.index)
            lanes = pack(durable)
            nl = max(lanes.max() + 1, 1) if len(lanes) else 1
            h = min(0.62/nl, 0.36)
            for (t0, t1, k), l in zip(durable[['t0', 't1', 'kind']].itertuples(index=False), lanes):
                yy = y0 + 0.12 + l*(0.62/nl)
                ax.add_patch(plt.Rectangle((max(t0, T0), yy), min(t1, T1) - max(t0, T0), h*0.85, color=KIND_COLOR[k], lw=0))
            for t0, k in zip(brief.t0, brief.kind):
                if T0 <= t0 < T1:
                    ax.plot([t0, t0], [y0 - 0.12, y0 + 0.08], color=KIND_COLOR[k], lw=0.7, alpha=0.8)
            mark = ('◆' if ever[a].fsw.get(key, False) else '') + ('■' if ever[a].client.get(key, False) else '')
            if mark:
                ax.text(T1 + 0.1, y0 + 0.3, mark, fontsize=10, va='center', color=INK, clip_on=False)
        ax.set_title(f'{lab}  {LABEL[a]}\'s network', loc='left')
        lanes_axes(ax, n, T0, T1)
    labels = [f'{"W" if f else "M"} {a:.0f}' for f, a in zip(pick.female, pick.age)]
    axs[0].set_yticks(np.arange(n)[::-1] + 0.3)
    axs[0].set_yticklabels(labels, fontsize=9.5)
    axs[1].set_yticks([])
    axs[0].axhline(n - (~pick.female.values).argmax() - 0.0 if (~pick.female).any() else 0, color=AXIS, lw=1)
    # C: Optima′
    ax = axs[2]
    po = P['optima'][P['optima'].year == T0].set_index('uid')
    so = active(S['optima'], T0, T1)
    import poplabel as pl
    po1 = P['optima'][P['optima'].year == T1 - 1].set_index('uid')
    cand = po.loc[po.index.intersection(so.p2.unique()).intersection(po1.index)]
    cand = cand[(cand.age >= 18) & (cand.age < 36) & (cand.risk != pl.MSM)]
    pk = pd.concat([cand[cand.female].sample(5, random_state=10), cand[~cand.female].sample(5, random_state=11)])
    pk = pk.assign(sex=np.where(pk.female, 0, 1)).sort_values(['sex', 'age'])
    no = len(pk)
    strip = {0: 0.5, 1: 0.32, 3: 0.14}
    for r, u in enumerate(pk.index):
        y0 = no - 1 - r
        mine = so[so.p2 == u]
        for k, off in strip.items():
            t = mine.t0[mine.kind == k].values
            ax.vlines(t, y0 + off - 0.08, y0 + off + 0.08, color=KIND_COLOR[k], lw=0.3, alpha=0.9)
    ax.set_title('C  Optima′ L2', loc='left')
    lanes_axes(ax, no, T0, T1)
    ax.set_yticks(np.arange(no)[::-1] + 0.5)
    ax.set_yticklabels([f'{"W" if f else "M"} {a:.0f}' for f, a in zip(pk.female, pk.age)], fontsize=9.5)
    ax.set_xticks([2006, 2010, 2014])
    from matplotlib.patches import Patch
    h = [Patch(color=KIND_COLOR[k]) for k in range(4)]
    fig.legend(h, ['Long: stable / marital / regular', 'Medium: casual / informal', 'Short: one-time / transitory', 'Commercial: sex work'],
               loc='lower left', bbox_to_anchor=(0.07, 0.065), ncol=4, fontsize=11.5, handlelength=1.2)
    save(fig, 'networks2_swimlanes')


def lanes_axes(ax, n, T0, T1):
    ax.set_xlim(T0, T1)
    ax.set_ylim(-0.3, n)
    ax.set_xticks(range(T0 + 1, T1, 2))
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x', color=GRID, lw=1)


def stats(S, P, E):
    """ The summary statistics behind Figure 3, adults 15–49 mid-2010 (Optima′: its recorded agents) """
    out = {}
    m = matched(P, SNAP)
    for a in ('hivsim', 'emod', 'optima'):
        s = S[a]
        p = P[a][P[a].year == SNAP].set_index('uid')
        ad = p[(p.age >= 15) & (p.age < 50)]
        y = active(s, SNAP, SNAP + 1)
        if a == 'optima':
            ad = ad.loc[ad.index.intersection(pd.Index(s.p2.unique()))] # The recorded agents (their own acts)
            ad = ad[~ad.risk.isin([2])] # Not MSM
            deg = y.groupby('p2').p1.nunique().reindex(ad.index, fill_value=0)
            acts = E[a][E[a].p2.isin(ad.index)].groupby('kind').acts.sum()
            out[a] = dict(deg=deg, female=ad.female, acts=acts/len(ad))
            continue
        ad = ad[ad.index.isin(m[f'uid_{a}'])] # The same people in both arms
        deg = pd.concat([y.p1, y.p2]).value_counts().reindex(ad.index, fill_value=0)
        mid = s[(s.t0 <= SNAP + 0.5) & (s.t1 > SNAP + 0.5)]
        dm = pd.concat([mid.p1, mid.p2]).value_counts().reindex(ad.index, fill_value=0)
        e = E[a]
        acts = e.groupby('kind').acts.sum()*2/len(ad) # Each act counts for both partners; per adult (all ages' acts over adults 15–49: an approximation)
        cond = e.groupby('kind').apply(lambda d: np.average(d.condoms, weights=d.acts) if d.acts.sum() else np.nan)
        starts = s[(s.t0 >= 2005) & (s.t0 < 2011)]
        out[a] = dict(deg=deg, female=ad.female, partnered=dm.gt(0).groupby(ad.female).mean(), concurrent=dm.ge(2).groupby(ad.female).mean(),
                      acts=acts, condoms=cond, dur=starts.groupby('kind').dur_total.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).unstack())
    return out


def fig_summary(S, P, E, plt):
    """ Figure 3: how the partnerships differ, same people: in a partnership and concurrent; partners in the year; duration by type; acts by type """
    from matplotlib.patches import Patch
    st = stats(S, P, E)
    fig = plt.figure(figsize=SLIDE)
    frame(fig, 'EMOD′: fewer partnered, marriages end, casual ties last longer',
          'The same adults aged 15–49 in 2010 under each network; Optima′ level 2 (its own agents) where it applies',
          'In a partnership: on 1 July 2010. Partners: distinct partners in 2010. Duration: as drawn at formation, for partnerships formed 2005–10\n(dot median, bar 10th–90th '
          'centile; HIVsim\'s stable ones last until death, drawn as 100 years). Acts: coital acts in 2010 per adult 15–49 (Optima′: own acts, each with a fresh partner).')
    fig.texts[0].set_fontsize(22)
    gs = fig.add_gridspec(1, 4, left=0.10, right=0.975, bottom=0.25, top=0.74, wspace=0.75, width_ratios=[1, 1.1, 1.2, 1.1])
    # (1) Partnered and concurrent
    ax = fig.add_subplot(gs[0])
    ys = [4.2, 3.4, 1.6, 0.8]
    rows = [(st[a]['partnered'][sex], st[a]['concurrent'][sex], a) for sex in (True, False) for a in ('hivsim', 'emod')]
    for y, (p, c, a) in zip(ys, rows):
        ax.barh(y, p, color='#b0b0b0', height=0.62)
        ax.barh(y, c, color=INK, height=0.62)
        ax.text(p + 0.03, y + 0.1, f'{p:.0%}', va='center', fontsize=12.5)
        ax.text(p + 0.03, y - 0.25, f'{c:.0%} with 2+', va='center', fontsize=10.5, color=INK2)
    ax.set_yticks(ys)
    ax.set_yticklabels([LABEL[r[2]] for r in rows], fontsize=12, color=INK)
    ax.text(-0.04, 5.0, 'Women', fontsize=12.5, weight='bold', ha='right', va='center', transform=ax.get_yaxis_transform())
    ax.text(-0.04, 2.4, 'Men', fontsize=12.5, weight='bold', ha='right', va='center', transform=ax.get_yaxis_transform())
    ax.tick_params(axis='y', length=0)
    ax.set_ylim(0.2, 5.3)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.5, 1])
    ax.set_xticklabels(['0', '50%', '100%'])
    ax.spines['left'].set_visible(False)
    ax.set_title('In a partnership\n(dark: 2+ at once)', fontsize=14)
    # (2) Partners in the year
    ax = fig.add_subplot(gs[1])
    bins = [(0, 0, '0'), (1, 1, '1'), (2, 2, '2'), (3, 9, '3–9'), (10, 10**6, '10+')]
    x = np.arange(len(bins))
    w = 0.38
    for j, (a, col) in enumerate((('hivsim', '#9a9a9a'), ('emod', INK))):
        d = st[a]['deg']
        v = [((d >= lo) & (d <= hi)).mean() for lo, hi, _ in bins]
        ax.bar(x + (j - 0.5)*w, v, width=w - 0.04, color=col, linewidth=0)
    ax.set_xticks(x)
    ax.set_xticklabels([b[2] for b in bins])
    ax.set_xlabel('Partners in 2010')
    ax.set_ylim(0, 0.8)
    ax.set_yticks([0, 0.25, 0.5, 0.75])
    ax.set_yticklabels(['0', '25%', '50%', '75%'])
    ax.grid(axis='y')
    ax.legend([Patch(color='#9a9a9a'), Patch(color=INK)], [LABEL['hivsim'], LABEL['emod']], fontsize=11.5, loc='upper right', handlelength=1)
    od = st['optima']['deg']
    ax.set_xticklabels([b[2] for b in bins], fontsize=11.5)
    ax.text(0.98, 0.62, f'Optima′ L2:\nevery adult 10+\n(median {od.median():.0f})', transform=ax.transAxes, ha='right', va='top', fontsize=11, color=INK2)
    ax.set_title('Partners in a year\n(share of adults)', fontsize=14)
    # (3) Duration by type
    ax = fig.add_subplot(gs[2])
    yrow = {('hivsim', 0): 7, ('emod', 0): 6.3, ('hivsim', 1): 5, ('emod', 1): 4.3, ('hivsim', 2): 3, ('emod', 2): 2.3, ('hivsim', 3): 1, ('emod', 3): 0.3}
    for (a, k), y in yrow.items():
        q = st[a]['dur'].loc[k]
        lo, med, hi = max(q[0.1], 1/12), max(q[0.5], 1/12), max(q[0.9], 1/12)
        ax.plot([lo, hi], [y, y], color=KIND_COLOR[k], lw=3, solid_capstyle='round', alpha=0.95 if a == 'emod' else 0.5)
        ax.plot(med, y, marker='o', ms=9, color=KIND_COLOR[k], mfc='white' if a == 'hivsim' else KIND_COLOR[k], mew=2)
    ax.set_yticks(list(yrow.values()))
    ax.set_yticklabels([f'{LABEL[a]} {KIND_NAMES[a][k].replace(" (1 month)", "")}' for a, k in yrow], fontsize=10.5, color=INK)
    ax.tick_params(axis='y', length=0)
    ax.set_xscale('log')
    ax.set_xlim(1/12/1.3, 140)
    ax.set_xticks([1/12, 1, 10, 100])
    ax.set_xticklabels(['1 mo', '1 yr', '10', '100'])
    ax.minorticks_off()
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x')
    ax.set_xlabel('Years (log scale)')
    ax.set_title('How long\npartnerships last', fontsize=14)
    # (4) Acts by type
    ax = fig.add_subplot(gs[3])
    for j, a in enumerate(['hivsim', 'emod', 'optima']):
        acts = st[a]['acts']
        left = 0
        for k in range(4):
            v = acts.get(k, 0)
            if v <= 0:
                continue
            ax.barh(2 - j, v, left=left, color=KIND_COLOR[k], height=0.55, edgecolor='white', linewidth=1.5)
            left += v
        ax.text(left + 1.5, 2 - j, f'{left:.0f}', va='center', fontsize=12.5)
    ax.set_yticks([2, 1, 0])
    ax.set_yticklabels([LABEL['hivsim'], LABEL['emod'], 'Optima′ L2'], fontsize=12, color=INK)
    ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False)
    ax.grid(axis='x')
    ax.set_xlim(0, 90)
    ax.set_xlabel('Acts per adult in 2010')
    ax.set_title('Sex acts, by\npartnership type', fontsize=14)
    h = [Patch(color=KIND_COLOR[k]) for k in range(4)]
    fig.legend(h, ['Long: stable / marital / regular', 'Medium: casual / informal', 'Short: one-time / transitory', 'Commercial: sex work'],
               loc='lower left', bbox_to_anchor=(0.03, 0.085), ncol=4, fontsize=11.5, handlelength=1.2)
    save(fig, 'networks3_summary')
    return st


def fig_mixing(S, P, E, plt):
    """ Figure 4: age mixing of sex acts in 2010 (man's age group × woman's), the three networks """
    groups = [15, 20, 25, 30, 35, 40, 45, 50, 65]
    labs = ['15–19', '20–24', '25–29', '30–34', '35–39', '40–44', '45–49', '50–64']
    fig = plt.figure(figsize=SLIDE)
    frame(fig, 'HIVsim pairs women with older men far more often than EMOD′',
          'Share of all sex acts in 2010 (every partnership type) by the man\'s and the woman\'s age group',
          'A, B: the same population. C: Optima′ level 2 on its own agents: each person\'s own acts, partners drawn by Optima\'s acts between populations\n'
          '(sex workers and clients at their own ages). Acts with anyone under 15 or over 64 left out. Diagonal: man and woman in the same age group.')
    axs = [fig.add_axes([0.075 + i*0.29, 0.2, 0.25, 0.62]) for i in range(3)]
    mats = {}
    for ax, a, lab in zip(axs, ('hivsim', 'emod', 'optima'), 'ABC'):
        p = P[a][P[a].year == SNAP].set_index('uid')
        e = E[a]
        e = e[e.p1.isin(p.index) & e.p2.isin(p.index)]
        f1 = p.female.reindex(e.p1).values
        man = np.where(f1, e.p2, e.p1)
        wom = np.where(f1, e.p1, e.p2)
        am, aw = p.age.reindex(man).values, p.age.reindex(wom).values
        ok = (p.female.reindex(man).values == False) & (p.female.reindex(wom).values == True)
        ok &= (am >= 15) & (am < 65) & (aw >= 15) & (aw < 65)
        H, _, _ = np.histogram2d(am[ok], aw[ok], bins=[groups, groups], weights=e.acts.values[ok])
        H = H/H.sum()
        mats[a] = H
        im = ax.imshow(H, origin='lower', cmap=seq_cmap(), vmin=0, vmax=0.12, aspect='equal')
        ax.plot([-0.5, 7.5], [-0.5, 7.5], color=AXIS, lw=1)
        ax.set_xticks(range(8))
        ax.set_xticklabels(labs, rotation=45, ha='right', fontsize=10.5)
        ax.set_yticks(range(8))
        ax.set_yticklabels(labs if a == 'hivsim' else [], fontsize=10.5)
        ax.set_xlabel('Woman\'s age')
        if a == 'hivsim':
            ax.set_ylabel('Man\'s age')
        ax.set_title(f'{lab}  {LABEL[a]}', loc='left', pad=30)
        for sp in ax.spines.values():
            sp.set_visible(False)
        gap = (np.arange(8)[:, None] - np.arange(8)[None, :])
        ax.text(0, 1.02, f'{H[gap > 0].sum():.0%} of acts: man in an older age group', transform=ax.transAxes, fontsize=12.5, color=INK2, va='bottom')
    cax = fig.add_axes([0.935, 0.3, 0.012, 0.42])
    cb = fig.colorbar(im, cax=cax, ticks=[0, 0.04, 0.08, 0.12])
    cb.ax.set_yticklabels(['0', '4%', '8%', '≥12%'], fontsize=11)
    cb.outline.set_visible(False)
    save(fig, 'networks4_age_mixing')
    return mats


def seq_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    ramp = ['#ffffff', '#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e'] # palette.md's blue ramp, from white
    return LinearSegmentedColormap.from_list('blue', ramp)


def shrink_gif(path, colors=32, every=2):
    """ Rewrite a GIF with a small palette and every `every`th frame (each shown `every` times as long) """
    from PIL import Image, ImageSequence
    im = Image.open(path)
    frames = [f.convert('RGB').convert('P', palette=Image.ADAPTIVE, colors=colors) for f in ImageSequence.Iterator(im)][::every]
    frames[0].save(path, save_all=True, append_images=frames[1:], optimize=True, duration=im.info.get('duration', 167)*every, loop=0)


def fig_animation(S, nodes, pos, keys, plt, years=(2008, 2013)):
    """ Animation of Figure 1's A and B: the partnerships present each month, `years`, on the same people and layout """
    from matplotlib.collections import LineCollection
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.lines import Line2D
    sp = {}
    for a in ('hivsim', 'emod'):
        s = active(S[a], *years)
        s = s.assign(k1=s.p1.map(keys[a]), k2=s.p2.map(keys[a]))
        sp[a] = s[s.k1.isin(pos.index) & s.k2.isin(pos.index)]
    months = np.arange(years[0], years[1], 1/12) + 1/24
    fig = plt.figure(figsize=(10, 5.6))
    fig.text(0.03, 0.96, 'The same people, month by month: partnerships present under each network', fontsize=15, weight='bold', va='top')
    clock = fig.text(0.03, 0.895, '', fontsize=13, color=INK2, va='top')
    axs = [fig.add_axes([0.1, 0.2, 0.38, 0.6]), fig.add_axes([0.58, 0.2, 0.38, 0.6])]
    lw = [2.0, 1.6, 1.4, 1.0]
    colls = {}
    for ax, a, lab in zip(axs, ('hivsim', 'emod'), 'AB'):
        ax.scatter(pos.x, pos.y, s=12, color='#9a9a9a', zorder=2, linewidths=0)
        f, c = nodes[f'fsw_{a}'].values.astype(bool), nodes[f'client_{a}'].values.astype(bool)
        ax.scatter(pos.x[f], pos.y[f], s=36, marker='D', color=INK, zorder=3, edgecolors='white', linewidths=0.8)
        ax.scatter(pos.x[c], pos.y[c], s=30, marker='s', color=INK, zorder=3, edgecolors='white', linewidths=0.8)
        colls[a] = [ax.add_collection(LineCollection([], colors=KIND_COLOR[k], linewidths=lw[k], alpha=0.8, zorder=1, linestyles='solid' if k < 3 else (0, (2, 1.5)))) for k in range(4)]
        ax.set_title(f'{lab}  {LABEL[a]}\'s network', loc='left', fontsize=13, pad=18)
        axes_age(ax)
        ax.set_xlabel('Age in 2010', fontsize=11)
        ax.tick_params(labelsize=10)
        ax.set_yticklabels(['Women', 'Men'], fontsize=11)
    counts = [ax.text(0, 1.0, '', transform=ax.transAxes, fontsize=10.5, color=INK2, va='bottom') for ax in axs]
    h = [Line2D([], [], color=KIND_COLOR[k], lw=lw[k] + 0.5, ls='-' if k < 3 else (0, (2, 1.5))) for k in range(4)]
    fig.legend(h, ['Long: stable / marital', 'Medium: casual / informal', 'Short: one-time / transitory', 'Commercial (1 month)'], loc='lower left', bbox_to_anchor=(0.03, 0.01), ncol=4, fontsize=9.5, handlelength=1.6)

    def draw(i):
        t = months[i]
        clock.set_text(f'{int(t)} · month {int(round((t % 1)*12 + 0.5))}  ·  same {len(pos)} people as Figure 1; ◆ FSW, ■ client (in that arm, in 2010)')
        for j, a in enumerate(('hivsim', 'emod')):
            s = sp[a][(sp[a].t0 <= t) & (sp[a].t1 > t)]
            for k in range(4):
                e = s[s.kind == k]
                colls[a][k].set_segments(np.stack([np.c_[pos.x[e.k1].values, pos.y[e.k1].values], np.c_[pos.x[e.k2].values, pos.y[e.k2].values]], axis=1) if len(e) else [])
            counts[j].set_text(f'{len(s)} partnerships now')
        return []

    anim = FuncAnimation(fig, draw, frames=len(months))
    anim.save(HERE / 'networks_animation.gif', writer=PillowWriter(fps=6), dpi=80)
    shrink_gif(HERE / 'networks_animation.gif') # Under 2 MB, to keep large files out of git
    plt.close(fig)
    print('wrote', HERE / 'networks_animation.gif', f'{(HERE / "networks_animation.gif").stat().st_size/1e6:.1f} MB')


def figures():
    sys.path.insert(0, str(REPO / 'models' / 'optima' / 'v4')) # poplabel
    plt = style()
    S, P, E = load()
    rng = np.random.default_rng(2010)
    nodes, pos, keys = fig_snapshot(S, P, plt, rng)
    fig_animation(S, nodes, pos, keys, plt)
    fig_swimlanes(S, P, plt)
    st = fig_summary(S, P, E, plt)
    fig_mixing(S, P, E, plt)
    for a in ('hivsim', 'emod'):
        print(a, 'partnered', st[a]['partnered'].round(3).to_dict(), 'concurrent', st[a]['concurrent'].round(3).to_dict(),
              'acts', st[a]['acts'].round(1).to_dict(), 'condoms', st[a]['condoms'].round(2).to_dict())
        print(st[a]['dur'].round(2))
    print('optima acts', st['optima']['acts'].round(1).to_dict(), 'partners median', st['optima']['deg'].median())


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'run_one':
        run_one(sys.argv[2])
    elif cmd == 'run':
        run()
    elif cmd == 'figures':
        figures()

"""
Figures for docs/interim/transmission_side/transmission.md, from measure.py's tables (stage.csv, age_sex.csv,
pyramid.csv, growth.csv) and other_models.csv (Synthesis′ and the TLO port, from their stored runs). Run from the repo root:

    PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python docs/interim/transmission_side/make_figures.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
OUT = HERE / 'figures'
OUT.mkdir(exist_ok=True)

# Reference palette (dataviz skill, references/palette.md, light mode), in its fixed order: one colour per model, as art_side
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
MODELS = ['emod', 'optima', 'hivsim', 'synthesis', 'tlo']
COLOR = dict(zip(MODELS, ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']))
COLOR['optima_l2'] = COLOR['optima']
LABEL = dict(emod='EMOD′', optima='Optima′', optima_l2='Optima′ level 2', hivsim='HIVsim', synthesis='Synthesis′', tlo='TLO port')
BLUES = LinearSegmentedColormap.from_list('blues', ['#ffffff', '#cce3fd', '#84b9f3', '#338ced', '#1b64be', '#0e3d7e'])
PERIODS = ['1990-1999', '2000-2009', '2010-2014', '2015-2019', '2020-2024']
XT = ['1990s', '2000s', '2010–14', '2015–19', '2020–24']

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 15,
    'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'axes.titlesize': 16, 'axes.titlecolor': INK,
    'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'axes.titlepad': 10,
    'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 1, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'svg.fonttype': 'none', 'figure.facecolor': 'white',
})
SLIDE = (13.33, 7.5)


def frame(fig, title, subtitle, note=None):
    fig.text(0.03, 0.965, title, fontsize=21, weight='bold', color=INK, va='top')
    fig.text(0.03, 0.905, subtitle, fontsize=14, color=INK2, va='top')
    if note:
        fig.text(0.03, 0.015, note, fontsize=11.5, color=INK2, va='bottom')


def save(fig, name):
    for ext in ('png', 'svg'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=150)
    plt.close(fig)
    print('wrote', OUT / f'{name}.png')


def legend_all(fig, axes, **kw):
    h, l = [], []
    for ax in np.ravel(axes):
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, **kw)


def fig_stage():
    """ Left: transmissions per person-year by the source's stage, 2015-19. Right: the share of transmissions from acute (primary) infection, by period """
    s = pd.read_csv(HERE / 'stage.csv')
    o = pd.read_csv(HERE / 'other_models.csv')
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, gridspec_kw=dict(width_ratios=[1.35, 1]))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.68, bottom=0.2, wspace=0.22)
    ax = axes[0]
    stages = ['acute', 'cd4_350plus', 'cd4_200_350', 'cd4_lt200', 'art_nonsupp', 'art_supp']
    names = ['Acute', 'CD4 ≥ 350', 'CD4\n200–350', 'CD4 < 200', 'On ART,\nnot supp.', 'On ART,\nsuppressed']
    runs = ['emod', 'optima', 'hivsim']
    w = 0.26
    x = np.arange(len(stages))
    for k, m in enumerate(runs):
        r = s[(s.model == m) & (s.period == '2015-2019')].iloc[0]
        v = np.array([r[f'rate_{st}'] for st in stages], float)
        ax.bar(x + (k - 1)*w, np.where(v > 0, v, np.nan), w - 0.03, color=COLOR[m], label=LABEL[m])
    t = o[(o.model == 'tlo') & o.metric.str.startswith('inf_per_infectious') & o.period.astype(str).isin([str(y) for y in range(2015, 2020)])].value.mean()
    ax.axhline(t, color=COLOR['tlo'], lw=2, ls='--', label='TLO port: no stages (every unsuppressed adult alike)')
    ax.set_yscale('log')
    ax.set_ylim(0.002, 5)
    ax.text(x[-1], 0.0025, 'Optima′: 0', ha='center', va='bottom', fontsize=11, color=INK2)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
    ax.set_xticks(x, names, fontsize=12)
    ax.set_title('Transmissions per person-year with HIV,\nby the source’s stage, 2015–19 (log scale)', fontsize=14)
    ax = axes[1]
    xp = np.arange(len(PERIODS))
    for m in ['emod', 'optima', 'optima_l2', 'hivsim']:
        d = s[s.model == m].set_index('period').share_acute
        v = [d.get(p, np.nan) for p in PERIODS]
        ax.plot(xp, v, color=COLOR[m], lw=2, marker='o', ms=8, ls=':' if m == 'optima_l2' else '-', mfc='white' if m == 'optima_l2' else COLOR[m], mec=COLOR[m], mew=2, label=LABEL[m])
    d = o[(o.model == 'synthesis') & (o.metric == 'share_vl6')].set_index('period').value
    ax.plot(xp, [d.get(p, np.nan) for p in PERIODS], color=COLOR['synthesis'], lw=2, marker='o', ms=8, label='Synthesis′ (primary)')
    ax.plot(xp[2:], [0, 0, 0], color=COLOR['tlo'], lw=2, ls='--', marker='o', ms=8, mfc='white', mec=COLOR['tlo'], mew=2, label='TLO port: no stages (every unsuppressed adult alike)')
    ax.set_ylim(-0.02, 0.7)
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    ax.set_xticks(xp, XT, fontsize=12)
    ax.set_title('Share of all transmissions\nfrom acute infection', fontsize=14)
    legend_all(fig, axes, loc='upper left', bbox_to_anchor=(0.025, 0.875), ncol=3, fontsize=12, handlelength=2.2)
    frame(fig, 'Synthesis′: 57% of transmission from primary infection; the others 15–18%',
          'Malawi, sexual transmissions, each source’s stage at the time (each model’s own acute stage; CD4 by count)',
          'EMOD′ sets 0/25/50 × 2 seeds; Optima′ 100k agents × 4 seeds (level 2: × 2); HIVsim 10k × 8; Synthesis′ 18 accepted draws (sources drawn by VL band);\n'
          'TLO port: analysis 35’s runs, infections per unsuppressed adult of the other sex (one rate for every stage, men’s and women’s averaged).')
    save(fig, 'tx_stage')


def fig_age():
    """ Heatmaps: source age × recipient age, by source sex, 2015-2024, for EMOD′, Optima′ and HIVsim """
    a = pd.read_csv(HERE / 'age_sex.csv')
    runs = ['emod', 'optima', 'hivsim']
    fig, axes = plt.subplots(2, 3, figsize=SLIDE, sharex=True, sharey=True)
    fig.subplots_adjust(left=0.1, right=0.9, top=0.78, bottom=0.17, wspace=0.08, hspace=0.2)
    edges = np.arange(10, 70, 5)
    vmax = 0
    mats = {}
    for m in runs:
        for sf in (0, 1):
            d = a[(a.model == m) & (a.src_female == sf)]
            M = np.zeros((len(edges), len(edges)))
            for r in d.itertuples():
                i, j = np.searchsorted(edges, min(r.src_age, 65), side='right') - 1, np.searchsorted(edges, min(r.dst_age, 65), side='right') - 1
                if i >= 0 and j >= 0:
                    M[j, i] += r.share
            mats[m, sf] = M
            vmax = max(vmax, M.max())
    for c, m in enumerate(runs):
        for sf in (0, 1):
            ax = axes[sf, c]
            M = mats[m, sf]
            im = ax.imshow(M, origin='lower', cmap=BLUES, vmin=0, vmax=vmax, extent=[10, 70, 10, 70], aspect='auto')
            ax.plot([10, 70], [10, 70], color=AXIS, lw=1)
            ax.grid(False)
            tot = M.sum()
            ax.text(68, 12, f'{tot:.0%} of all', ha='right', va='bottom', fontsize=12, color=INK2)
            if sf == 0:
                ax.set_title(LABEL[m])
            if c == 0:
                ax.set_ylabel(('Men' if sf == 0 else 'Women') + ' → recipient age')
            if sf == 1:
                ax.set_xlabel('Source age', labelpad=2)
            ax.set_xticks([15, 25, 35, 45, 55, 65], ['15', '25', '35', '45', '55', '65+'])
            ax.set_yticks([15, 25, 35, 45, 55, 65], ['15', '25', '35', '45', '55', '65+'])
    cax = fig.add_axes([0.92, 0.17, 0.015, 0.61])
    cb = fig.colorbar(im, cax=cax, format=matplotlib.ticker.PercentFormatter(1, decimals=1))
    cb.outline.set_visible(False)
    cb.set_label('Share of all transmissions, per cell', color=INK2)
    frame(fig, 'By age: tight in HIVsim, broad in EMOD′, banded in Optima′',
          'Sexual transmissions 2015–24 by the source’s sex and age (x) and the recipient’s age (y); top row from men, bottom from women',
          'Optima′ (level 1): each source is an agent drawn by Optima’s shares of the force of infection; its ages are fixed within each person’s 5-year population.\n'
          'Synthesis′ (proportional) and the TLO port record no source, so they have only recipient ages (transmission.md, question 3).')
    save(fig, 'tx_age')


def fig_population():
    """ Left: pyramid 2020, share by 5-year band, each model against WPP. Right: population relative to WPP over time """
    p = pd.read_csv(HERE / 'pyramid.csv')
    g = pd.read_csv(HERE / 'growth.csv')
    o = pd.read_csv(HERE / 'other_models.csv')
    fig = plt.figure(figsize=SLIDE)
    gs = fig.add_gridspec(1, 4, left=0.06, right=0.98, top=0.72, bottom=0.18, wspace=0.18, width_ratios=[1, 1, 1, 1.5])
    runs = ['emod', 'optima', 'hivsim']
    wp = p[p.model == 'wpp']
    ages = np.arange(0, 80, 5)
    def side(df, fem):
        d = df[df.female == fem].set_index('age').share
        v = [d.get(a, 0) for a in ages[:-1]] + [d[d.index >= 75].sum()]
        return np.array(v)
    for c, m in enumerate(runs):
        ax = fig.add_subplot(gs[0, c])
        d = p[p.model == m]
        for fem, sgn in ((0, -1), (1, 1)):
            ax.barh(ages + 2.5, sgn*side(d, fem), height=4.2, color=COLOR[m], alpha=0.85 if fem else 0.55)
            ax.barh(ages + 2.5, sgn*side(wp, fem), height=4.2, fill=False, edgecolor=INK, lw=1.2)
        ax.set_xlim(-0.1, 0.1)
        ax.set_xticks([-0.08, 0, 0.08], ['8%', '0', '8%'])
        ax.set_ylim(0, 80)
        ax.set_yticks([0, 15, 30, 45, 60, 75], ['0', '15', '30', '45', '60', '75+'] if c == 0 else [])
        ax.set_title(LABEL[m], fontsize=14)
        ax.text(-0.095, 77, 'M', fontsize=11, color=INK2); ax.text(0.095, 77, 'F', fontsize=11, color=INK2, ha='right')
    ax = fig.add_subplot(gs[0, 3])
    w = g[g.model == runs[0]].set_index('year').wpp
    for m in runs:
        d = g[g.model == m].set_index('year')
        d = d[d.index >= 1985]
        ax.plot(d.index, d['pop']/d.wpp, color=COLOR[m], lw=2, label=LABEL[m])
    t = o[(o.model == 'tlo') & (o.metric == 'pop')]
    t = t.assign(year=t.period.astype(int))
    t = t[t.year.isin(w.index)]
    ax.plot(t.year, t.value.to_numpy()/w.loc[t.year].to_numpy(), color=COLOR['tlo'], lw=2, ls='--', label='TLO port (1 Jan)')
    raw = pd.read_csv(HERE.parents[2] / 'models/hivsim/malawi/data/malawi_population.csv')
    w15 = raw[raw.AgeStart >= 15].groupby('Time').Value.sum()
    s = o[(o.model == 'synthesis') & (o.metric == 'pop15')]
    s = s.assign(year=s.period.astype(int))
    s = s[s.year.isin(w15.index)]
    ax.plot(s.year, s.value.to_numpy()/w15.loc[s.year].to_numpy(), color=COLOR['synthesis'], lw=2, label='Synthesis′ (15+, scaled in 2022.5)')
    ax.axhline(1, color=INK, lw=1.5)
    ax.text(2024, 1.005, 'WPP', ha='right', va='bottom', fontsize=11, color=INK2)
    ax.set_ylim(0.6, 1.1)
    ax.set_xlim(1985, 2025)
    ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    ax.set_title('Population relative to WPP', fontsize=14)
    ax.legend(loc='lower right', fontsize=11.5)
    frame(fig, 'Age structures match WPP; EMOD′ runs about 8% below WPP’s total',
          'Left: 2020, share of the whole population by sex and 5-year band (bars) against UN WPP Malawi (outline).\nRight: total population relative to WPP’s (WPP’s 1987–94 bump is Mozambican refugees)',
          'Scaled populations: EMOD′ × 100 per agent (1% scale, from 1960.5); Optima′ forced to its own population sizes (from 1990); HIVsim scaled to WPP in 1985;\n'
          'TLO port scaled to its 2010 total; Synthesis′ 15+ only, scaled to 11.85M in 2022.5. WPP: models/hivsim/malawi/data/malawi_population.csv.')
    save(fig, 'tx_population')


if __name__ == '__main__':
    fig_stage()
    fig_age()
    fig_population()

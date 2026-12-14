"""
Figures for docs/interim/art_side/art_side.md, from measure.py's tables (measured.csv, km.csv, curves.csv) and
other_models.csv (Synthesis′ measured on its branch; TLO (Starsim port) from its parameters). Run from the repo root:

    PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python docs/interim/art_side/make_figures.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / 'figures'
OUT.mkdir(exist_ok=True)

# Reference palette (dataviz skill, references/palette.md, light mode), in its fixed order: one colour per model
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
MODELS = ['emod', 'optima', 'hivsim', 'synthesis', 'tlo']
COLOR = dict(zip(MODELS, ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']))
LABEL = dict(emod='EMOD′', optima='Optima′', hivsim='HIVsim', synthesis='Synthesis′', tlo='TLO port')
PERIODS = ['2005-2009', '2010-2014', '2015-2019', '2020-2024']
XT = ['2005–09', '2010–14', '2015–19', '2020–24']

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


def load():
    m = pd.read_csv(HERE / 'measured.csv')
    k = pd.read_csv(HERE / 'km.csv')
    o = pd.read_csv(HERE / 'other_models.csv')
    val = {} # (model, metric) -> list over PERIODS (NaN where none), and whether measured
    for model in ['emod', 'optima', 'hivsim']:
        mm = m[m.model == model].set_index('period')
        kk = k[(k.model == model) & (k.sex == 'all')]
        dx = kk[kk.what == 'dx_to_art'].set_index('period')
        rs = kk[kk.what == 'stop_to_restart'].set_index('period')
        val[model, 'dx_rate'] = [mm.dx_rate.get(p, np.nan) for p in PERIODS]
        val[model, 'art_by_1y'] = [dx.by_1y.get(p, np.nan) for p in PERIODS]
        val[model, 'supp_6_12m'] = [mm.supp_6_12m.get(p, np.nan) for p in PERIODS]
        val[model, 'stop_rate'] = [mm.stop_rate.get(p, np.nan) if mm.stop_rate.get(p, 0) >= 0.002 else np.nan for p in PERIODS]
    for (model, metric), g in o.groupby(['model', 'metric']):
        g = g.set_index('period').value
        val[model, metric] = [g.get(p, np.nan) for p in PERIODS]
    s = o[(o.model == 'synthesis') & o.metric.isin(['dx_rate_m', 'dx_rate_f'])].groupby('period').value.mean() # Unweighted mean of men's and women's
    val['synthesis', 'dx_rate'] = [s.get(p, np.nan) for p in PERIODS]
    return val


def fig_grid(val):
    fig, axes = plt.subplots(2, 2, figsize=SLIDE)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.74, bottom=0.14, hspace=0.6, wspace=0.2)
    panels = [
        ('dx_rate', '1. Testing: diagnoses per person-year\namong the undiagnosed', (0, 0.6), None),
        ('art_by_1y', '2. Linkage: share on ART within\n1 year of diagnosis', (0, 1.05), 'pct'),
        ('supp_6_12m', '3. Suppression: share suppressed\n6–12 months after starting ART', (0.5, 1.02), 'pct'),
        ('stop_rate', '4. Retention: interruptions per 100\nperson-years on ART (log scale)', None, 'per100'),
    ]
    x = np.arange(len(PERIODS))
    for ax, (metric, title, ylim, fmt) in zip(axes.flat, panels):
        for model in MODELS:
            v = val.get((model, metric))
            if v is None or np.all(np.isnan(v)):
                continue
            v = np.array(v, float)*(100 if fmt == 'per100' else 1)
            hollow = model == 'tlo' # From its parameters, not measured
            ax.plot(x, v, color=COLOR[model], lw=2, ls='--' if hollow else '-', marker='o', ms=8,
                    mfc='white' if hollow else COLOR[model], mec=COLOR[model], mew=2, label=LABEL[model] + (' (parameters)' if hollow else ''))
        ax.set_title(title, fontsize=14)
        ax.set_xticks(x, XT)
        if fmt == 'per100':
            ax.set_yscale('log')
            ax.set_ylim(0.5, 40)
            ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
        elif ylim:
            ax.set_ylim(*ylim)
        if fmt == 'pct':
            ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    h, l = axes[0, 0].get_legend_handles_labels()
    for ax in axes.flat:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, loc='upper left', bbox_to_anchor=(0.025, 0.87), ncol=5, fontsize=13, handlelength=2.5)
    axes[1, 1].annotate('HIVsim: none seen\n2010–19', (1.5, 0.62), color=INK2, fontsize=12, ha='center')
    frame(fig, 'Testing is broadly alike; who starts ART and who stays on it is not',
          'Malawi, measured the same way in each model (cascade state per person, each step), by calendar period',
          'EMOD′ sets 0/25/50 × 2 seeds; Optima′ 100k agents × 4 seeds; HIVsim 10k agents × 8 seeds; Synthesis′ 18 accepted draws (testing: mean of\n'
          'men and women); TLO port from its parameters, not measured. Interruption: a stop not followed by a restart in the same step.')
    save(fig, 'art_side_grid')


def fig_curves(val):
    c = pd.read_csv(HERE / 'curves.csv')
    o = pd.read_csv(HERE / 'other_models.csv')
    fig, axes = plt.subplots(1, 2, figsize=SLIDE)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.74, bottom=0.2, wspace=0.18)
    spec = [('dx_to_art', '2015-2019', 'Diagnosed 2015–19: share started ART', 'art_by_1y', 'art_by_5y'),
            ('stop_to_restart', '2005-2024', 'Interrupted 2005–24: share restarted', 'restart_1y', None)]
    for ax, (what, period, title, k1, k5) in zip(axes, spec):
        for model in ['emod', 'optima', 'hivsim']:
            d = c[(c.model == model) & (c.what == what) & (c.period == period) & (c.sex == 'all')]
            if len(d):
                ax.plot(d.years, d.share, color=COLOR[model], lw=2.2, label=LABEL[model])
        s = o[(o.model == 'synthesis') & (o.period == period)].set_index('metric').value if what == 'dx_to_art' else \
            o[(o.model == 'synthesis') & (o.metric == 'restart_1y')].value
        pts = [(1, s.get(k1)), (5, s.get(k5))] if what == 'dx_to_art' else [(1, s.mean())]
        pts = [(a, b) for a, b in pts if b is not None and np.isfinite(b)]
        ax.plot([a for a, _ in pts], [b for _, b in pts], ls='none', marker='o', ms=9, color=COLOR['synthesis'], mec='white', mew=2, label='Synthesis′ (measured points)')
        if what == 'stop_to_restart':
            ax.plot([0.25], [0.99], ls='none', marker='o', ms=9, mfc='white', mec=COLOR['tlo'], mew=2, label='TLO port (parameters)')
        ax.set_title(title)
        ax.set_xlim(0, 8)
        ax.set_ylim(0, 1.02)
        ax.set_xlabel('Years since diagnosis' if what == 'dx_to_art' else 'Years since stopping ART')
        ax.yaxis.set_major_formatter(matplotlib.ticker.PercentFormatter(1, decimals=0))
    h, l = [], []
    for ax in axes:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, loc='upper left', bbox_to_anchor=(0.025, 0.87), ncol=5, fontsize=12.5, handlelength=2)
    frame(fig, 'Optima′ keeps the diagnosed waiting; EMOD′ keeps interrupters off ART',
          'Kaplan-Meier, censored at death or the end of 2024; Malawi',
          'HIVsim starts everyone it diagnoses at once (its number on ART is above the number diagnosed); it interrupts only when the number on ART\n'
          'exceeds its target (2005–09, 2020–24). Synthesis′ restarts need at least 2 quarters off ART. TLO port: 99% offered a restart 3 months after stopping.')
    save(fig, 'art_side_curves')


if __name__ == '__main__':
    v = load()
    fig_grid(v)
    fig_curves(v)

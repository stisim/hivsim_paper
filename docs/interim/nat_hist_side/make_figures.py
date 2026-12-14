"""
Figures for docs/interim/nat_hist_side/nat_hist.md, from measure.py's tables (survival.csv, curves.csv,
art_mortality.csv, infectiousness.csv, measured.csv). Run from the repo root:

    PYTHONNOUSERSITE=1 ~/miniconda/envs/hp_v4/bin/python docs/interim/nat_hist_side/make_figures.py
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

# Reference palette (dataviz skill, references/palette.md, light mode), in its fixed order, as docs/interim/art_side
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
MODELS = ['emod', 'optima', 'hivsim', 'synthesis', 'tlo']
COLOR = dict(zip(MODELS, ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']))
MARK = dict(emod='o', optima='s', hivsim='^', synthesis='D', tlo='v') # Secondary encoding, so identity isn't colour alone
LABEL = dict(emod='EMOD′', optima='Optima′', hivsim='HIVsim', synthesis='Synthesis′ (first draft)', tlo='TLO port')
SHORT = dict(emod='EMOD′', optima='Optima′', hivsim='HIVsim', synthesis='Synthesis′', tlo='TLO port')

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 15,
    'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'axes.titlesize': 15, 'axes.titlecolor': INK,
    'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'axes.titlepad': 10,
    'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 1, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'svg.fonttype': 'none', 'figure.facecolor': 'white',
})
SLIDE = (13.33, 7.5)
pct = matplotlib.ticker.PercentFormatter(1, decimals=0)


def frame(fig, title, subtitle, note=None):
    fig.text(0.03, 0.965, title, fontsize=19, weight='bold', color=INK, va='top')
    fig.text(0.03, 0.905, subtitle, fontsize=13, color=INK2, va='top')
    if note:
        fig.text(0.03, 0.015, note, fontsize=11, color=INK2, va='bottom')


def legend(fig, axes, y=0.865, ncol=5):
    h, l = [], []
    for ax in np.atleast_1d(axes).flat:
        for hh, ll in zip(*ax.get_legend_handles_labels()):
            if ll not in l:
                h.append(hh); l.append(ll)
    fig.legend(h, l, loc='upper left', bbox_to_anchor=(0.025, y), ncol=ncol, fontsize=13, handlelength=2.5)


def line(ax, x, y, model, every=None, **kw):
    ax.plot(x, y, color=COLOR[model], lw=2, label=LABEL[model], marker=MARK[model], ms=7, markevery=every, mec='white', mew=1, **kw)


def save(fig, name):
    for ext in ('png', 'svg'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=150)
    plt.close(fig)
    print('wrote', OUT / f'{name}.png')


def fig_survival():
    s = pd.read_csv(HERE / 'survival.csv')
    m = pd.read_csv(HERE / 'measured.csv')
    fig, axes = plt.subplots(1, 3, figsize=SLIDE, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.74, bottom=0.2, wspace=0.08)
    for ax, ag in zip(axes, ['20', '30', '40']):
        for model in MODELS:
            d = s[(s.model == model) & (s.age_group.astype(str) == ag) & (s.what == 'hiv_survival')]
            line(ax, d.years, d.value, model, every=16)
            med = m[(m.model == model) & (m.age_group.astype(str) == ag)].median_survival
        meds = {mm: m[(m.model == mm) & (m.age_group.astype(str) == ag)].median_survival.iloc[0] for mm in MODELS}
        txt = '\n'.join(f'{SHORT[k]} {v:.1f}' for k, v in sorted(meds.items(), key=lambda kv: kv[1]))
        ax.text(0.98, 0.97, 'Median, years\n' + txt, transform=ax.transAxes, ha='right', va='top', fontsize=11.5, color=INK2)
        ax.axhline(0.5, color=AXIS, lw=1, zorder=0)
        ax.set_title(f'Infected at {ag}–{int(ag) + 4}')
        ax.set_xlim(0, 20)
        ax.set_xticks([0, 5, 10, 15, 20])
        ax.set_ylim(0, 1.02)
        ax.yaxis.set_major_formatter(pct)
        ax.set_xlabel('Years since infection')
    axes[0].set_ylabel('Not yet dead of HIV')
    legend(fig, axes)
    frame(fig, 'Untreated survival falls with age at infection, except in Optima′ and HIVsim',
          'Kaplan-Meier survival from HIV death, cohort infected in 2000, never treated (other deaths and departures censored)',
          'Each model\'s own H driven directly (measure.py): EMOD′ sets 0/25/50; Optima′ 2 seeds; HIVsim 3; Synthesis′ 3 (no other-cause deaths);\n'
          'TLO port 2 seeds (no TB module). About 1,300–2,300 people per model and age group.')
    save(fig, 'nat_hist_survival')


def fig_infectiousness():
    c = pd.read_csv(HERE / 'curves.csv')
    inf = pd.read_csv(HERE / 'infectiousness.csv').set_index('model')
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, gridspec_kw=dict(width_ratios=[1, 1.6]))
    fig.subplots_adjust(left=0.07, right=0.98, top=0.74, bottom=0.2, wspace=0.16)
    for model in MODELS:
        d = c[(c.model == model) & (c.arm == 'untreated')].copy()
        if model == 'hivsim':
            d = d[d.years > 0] # Recorded before the first step, when acute infectiousness isn't yet set
        if model == 'synthesis': # The primary quarter isn't recorded (quarterly, from its end): tr_rate_primary/chronic
            d = pd.concat([pd.DataFrame(dict(years=[0, 0.24], relinf=[0.16/0.03]*2)), d[d.years > 0.24]])
        a = d[d.years <= 1]
        line(axes[0], a.years*12, a.relinf, model, drawstyle='steps-post' if model in ('synthesis', 'tlo') else 'default', every=3)
        line(axes[1], d.years, d.relinf, model, every=24)
    axes[0].set_yscale('log')
    axes[1].set_yscale('log')
    for ax in axes:
        ax.set_ylim(0.5, 40)
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
        ax.set_yticks([0.5, 1, 2, 5, 10, 20, 40])
    axes[0].set_xlim(0, 12)
    axes[0].set_xticks([0, 3, 6, 9, 12])
    axes[0].set_xlabel('Months since infection')
    axes[0].set_title('First year')
    axes[1].set_xlim(0, 20)
    axes[1].set_xlabel('Years since infection')
    axes[1].set_title('Whole course (those still alive)')
    axes[0].set_ylabel('Infectiousness relative to\nthe model\'s untreated chronic stage')
    txt = 'Share of an untreated infection\'s\nlifetime infectiousness in its first 6 months\n' + '\n'.join(
        f'{SHORT[m]}: {inf.loc[m, "share_first_6m"]:.0%}' for m in MODELS)
    axes[1].text(0.02, 0.97, txt, transform=axes[1].transAxes, ha='left', va='top', fontsize=12, color=INK2)
    legend(fig, axes)
    frame(fig, 'EMOD′ front-loads infectiousness: 29% in the first 6 months, against 4–9%',
          'Mean per-act infectiousness of the untreated alive, relative to each model\'s own untreated chronic stage (decision 7)',
          'Lifetime: mean relative infectiousness × survival, over 21 years. EMOD′ acute ×26 (2.9 months), AIDS ×10 (last 9 months); Optima′ acute ×5.6,\n'
          'CD4 50–200 ×3.5, < 50 ×7.2; HIVsim acute ×5.3 (1.7 months), CD4 < 200 ×8; Synthesis′ by viral load band (primary ×5.3); TLO port 1 throughout.')
    save(fig, 'nat_hist_infectiousness')


def fig_art():
    a = pd.read_csv(HERE / 'art_mortality.csv')
    fig, axes = plt.subplots(1, 3, figsize=SLIDE, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.71, bottom=0.2, wspace=0.08)
    spec = [('s5', 'on_art', 'Suppressive ART from year 5:\nby time on ART'),
            ('u5', 'on_art', 'Non-suppressive ART from year 5:\nby time on ART'),
            ('stop5_7', 'since_stop', 'Stopped after 2 years on ART:\nby time since stopping')]
    for ax, (arm, clock, title) in zip(axes, spec):
        for model in MODELS:
            d = a[(a.model == model) & (a.arm == arm) & (a.clock == clock) & (a.deaths >= 3)]
            if not len(d):
                continue
            mid = (d.lo + np.minimum(d.hi, 12))/2
            line(ax, mid, d.rate100, model)
        ax.set_yscale('log')
        ax.set_ylim(0.03, 200)
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v:g}'))
        ax.set_xlim(0, 12)
        ax.set_xticks([0, 2, 4, 6, 8, 10, 12])
        ax.set_title(title, fontsize=14)
        ax.set_xlabel('Years')
    axes[0].set_ylabel('HIV deaths per 100 person-years')
    axes[0].text(6, 0.04, 'TLO port: none on suppressive ART', ha='center', color=INK2, fontsize=11.5)
    legend(fig, axes)
    frame(fig, 'EMOD′ has 5–10× the others\' HIV deaths in the first year of ART',
          'HIV deaths per 100 person-years by interval (0–6, 6–12 months; 1–2, 2–3, 3–5, 5–10, 10+ years), ART from 5 years after infection',
          'Points at interval midpoints; intervals with fewer than 3 deaths left out. Median CD4 at start: EMOD′ 235, Optima′ 286, HIVsim 501, Synthesis′ 258.\n'
          'HIVsim\'s on-ART deaths are EMOD\'s table read at its CD4 at start (×2 non-suppressive); after a stop, CD4 falls to zero over a fixed time, then death.')
    save(fig, 'nat_hist_art')


def fig_cd4():
    c = pd.read_csv(HERE / 'curves.csv')
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.74, bottom=0.2, wspace=0.08)
    for ax, (arm, title) in zip(axes, [('untreated', 'Never treated'), ('stop5_7', 'ART from year 5, stopped at year 7')]):
        for model in ['emod', 'optima', 'hivsim', 'synthesis']:
            d = c[(c.model == model) & (c.arm == arm) & c.cd4_med.notna()]
            if model == 'hivsim':
                d = d[d.years > 0]
            line(ax, d.years, d.cd4_med, model, every=max(len(d)//10, 1))
            ax.fill_between(d.years, d.cd4_p25, d.cd4_p75, color=COLOR[model], alpha=0.12, lw=0)
        ax.axhline(200, color=AXIS, lw=1, zorder=0)
        ax.set_title(title)
        ax.set_xlim(0, 20)
        ax.set_ylim(0, 900)
        ax.set_xlabel('Years since infection')
    axes[1].axvspan(5, 7, color=GRID, alpha=0.6, lw=0, zorder=0)
    axes[1].text(6, 870, 'on ART', ha='center', va='top', color=INK2, fontsize=12)
    axes[0].set_ylabel('CD4 count (median; band: middle half)')
    legend(fig, axes, ncol=4)
    frame(fig, 'HIVsim holds CD4 at 500 for about 10 years; the others decline from infection',
          'CD4 count of people alive, by time since infection (the TLO port has no CD4)',
          'Optima′: a value inside the band, fixed per person; EMOD′: deterministic from the prognosis (√CD4 linear from 541 to 32);\n'
          'Synthesis′: falls with viral load. After a stop: EMOD′ draws a new prognosis, less the CD4 decline already done; HIVsim falls linearly to zero.')
    save(fig, 'nat_hist_cd4')


if __name__ == '__main__':
    fig_survival()
    fig_infectiousness()
    fig_art()
    fig_cd4()

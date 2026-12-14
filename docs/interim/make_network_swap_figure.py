"""Slide figure for the 15 Dec 2026 interim review: the network swap into Optima′ (analysis 36).

Run from the repo root (reads stored outputs only, runs no simulations):

    python docs/interim/make_network_swap_figure.py [YEAR] [step3]

With `step3`: analysis 39's tables (analysis 36's arms with N3 = EMOD′'s network and C+H+N3), written to
docs/interim/figures/decomp6_network_step3_YEAR.{png,svg}.

Reads analyses/36_network_swap/outputs/{cells,closure}.csv; writes
docs/interim/figures/decomp5_network_swap_YEAR.{png,svg}.

Each panel: one quantity (new infections, the four Figure 3A shares), each arm's mean over cells
with its 95% t interval, from Optima′'s own (level 2) to EMOD′'s own; one row per calibration
(uncalibrated; compensated if analysis 36's refit has run). Dashed lines: the two ends. Under each
swapped arm, the share of the gap it closes (paired by cell; 1 = all of it).
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

STEP3 = 'step3' in sys.argv[2:]
A36 = 'analyses/39_step3_network/outputs' if STEP3 else 'analyses/36_network_swap/outputs'
OUT = 'docs/interim/figures'
YEAR = int(sys.argv[1]) if len(sys.argv) > 1 else 2020
ARMS = ['own', 'N', 'N3', 'CH', 'CHN', 'CHN3', 'emod'] if STEP3 else ['own', 'N', 'CH', 'CHN', 'emod']
LABEL = dict(own='Optima′\nown', N='N', N3='N3', CH='C+H', CHN='C+H\n+N', CHN3='C+H\n+N3', emod='EMOD′\nown')
QUANTS = [  # key, title, scale
    ('new_infections', 'New infections (thousands)', 1e-3),
    ('undiagnosed', 'Undiagnosed (%)', 1),
    ('diagnosed_naive', 'Diagnosed, never treated (%)', 1),
    ('on_art', 'On ART (%)', 1),
    ('interrupted', 'Interrupted (%)', 1),
]
# Reference palette (dataviz skill, references/palette.md), as make_decomposition_figures.py:
# C+H keeps the C slot's blue; N takes aqua; both, violet; the two ends neutral ink.
COL = dict(own='#4d4d4d', N='#00b894', N3='#00785f', CH='#257de0', CHN='#6a4ce2', CHN3='#3d2496', emod='#4d4d4d')
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 13, 'axes.titlesize': 14,
                     'axes.edgecolor': AXIS, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK})


def ci(x):
    x = np.asarray(x, float)
    m, se = x.mean(), x.std(ddof=1)/np.sqrt(len(x))
    h = stats.t.ppf(0.975, len(x) - 1)*se
    return m, m - h, m + h


def panel(ax, cells, clo, q, title, sc, first_row):
    x = np.arange(len(ARMS))
    lev = {a: ci(cells[cells.arm == a][q]*sc) for a in ARMS}
    for end in ('own', 'emod'):
        ax.axhline(lev[end][0], color=COL[end], lw=1, ls=(0, (4, 3)), zorder=1)
    for i, a in enumerate(ARMS):
        m, lo, hi = lev[a]
        ax.plot([i, i], [lo, hi], color=COL[a], lw=2.5, solid_capstyle='round', zorder=2)
        ax.plot(i, m, 'o', ms=9, color=COL[a], mec='white', mew=2, zorder=3)
    top = max(v for a in ARMS for v in lev[a][1:])
    ax.set_ylim(0, top*1.08 if q == 'new_infections' else min(100, top*1.1))
    labels = []
    for a in ARMS:
        r = clo[(clo.arm == a) & (clo.quantity == q)]
        lab = LABEL[a]
        if len(r):
            r = r.iloc[0]
            clear = abs(r.gap) > 2*abs(r.gap_hi - r.gap) # Only where the gap is at least twice its 95% half-width
            lab += f'\n{r.share:.2f}' if clear else '\n–'
        labels.append(lab)
    if first_row:
        ax.set_title(title, loc='left', pad=10)
    ax.set_xticks(x, labels, fontsize=10.5, linespacing=1.15)
    ax.set_xlim(-0.5, len(ARMS) - 0.5)
    ax.grid(axis='y', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)


def main():
    cells = pd.read_csv(f'{A36}/cells.csv')
    clo = pd.read_csv(f'{A36}/closure.csv')
    cells, clo = cells[cells.year == YEAR], clo[clo.year == YEAR]
    cals = [c for c in ('uncalibrated', 'compensated') if c in set(cells.calibration)]
    n = cells.cell.nunique()
    fig, axes = plt.subplots(len(cals), len(QUANTS), figsize=(21 if STEP3 else 17, 1.3 + 4.3*len(cals)), squeeze=False)
    for row, cal in enumerate(cals):
        for ax, (q, title, sc) in zip(axes[row], QUANTS):
            panel(ax, cells[cells.calibration == cal], clo[clo.calibration == cal], q, title, sc, row == 0)
        axes[row, 0].set_ylabel('Uncalibrated' if cal == 'uncalibrated' else 'Compensated (refitted)', fontsize=13)
    if STEP3:
        u = cells[cells.calibration == 'uncalibrated'].groupby('arm').plhiv.mean()/1e6
        title = f'Into Optima′ (level 2), {YEAR}: N = EMOD′\'s mixing as one-off contacts (step 2); N3 = EMOD′\'s partnership network (step 3); C+H = EMOD′\'s interventions and natural history'
        last = (f'Uncalibrated, the N arms let Optima′\'s epidemic fade (PLHIV in {YEAR}: N {u["N"]:.2f}M, N3 {u["N3"]:.2f}M, C+H+N {u["CHN"]:.2f}M, C+H+N3 {u["CHN3"]:.2f}M, against {u["own"]:.2f}M), '
                'so their shares are of a waning epidemic. Analyses 36 and 39.')
        name = f'decomp6_network_step3_{YEAR}'
    else:
        title = f'Into Optima′ (level 2), {YEAR}: N = EMOD′\'s measured mixing as one-off contacts; C+H = EMOD′\'s interventions and natural history'
        last = 'Uncalibrated, N and C+H+N let Optima′\'s epidemic fade (PLHIV in 2020 about 0.46M and 0.21M, against 1.1M), so their shares are of a waning epidemic. Analysis 36.'
        name = f'decomp5_network_swap_{YEAR}'
    fig.suptitle(title, x=0.01, ha='left', fontsize=13.5 if STEP3 else 15, y=0.995)
    fig.text(0.01, 0.01, f'Mean over {n} cells (EMOD′ sets 0, 25, 50 × 16 seeds), 95% t intervals. Numbers under each arm: share of the gap (EMOD′ own − Optima′ own) it closes, paired by cell;\n'
             '1 = all of it, below 0 = away from EMOD′; "–" where the gap is less than twice its 95% half-width. Dashed lines: the two models\' own. EMOD′ own is the same in every row.\n' + last,
             fontsize=10.5, color=INK2, ha='left', va='bottom')
    fig.tight_layout(rect=(0, 0.13 if len(cals) == 1 else 0.07, 1, 0.965))
    for ext in ('png', 'svg'):
        fig.savefig(f'{OUT}/{name}.{ext}', dpi=200 if ext == 'png' else None)
    print(f'{OUT}/{name}.png')


if __name__ == '__main__':
    main()

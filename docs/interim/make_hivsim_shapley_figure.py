"""Slide figure for the 15 Dec 2026 interim review: Shapley values of D, RN, V and C, HIVsim → EMOD′ (analysis 38).

Run from the repo root (reads stored outputs only, runs no simulations):

    python docs/interim/make_hivsim_shapley_figure.py [YEAR]

Reads analyses/38_hivsim_bridges/outputs/shapley.csv; writes
docs/interim/figures/decomp6_hivsim_emod_shapley_YEAR.{png,svg}.

One panel per quantity (new infections, the four Figure 3A shares). Each part's Shapley value over all 16
subsets (paired by cell, 95% t interval), and their sum, EMOD′ own − HIVsim own, in the same cells.
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd

A38 = 'analyses/38_hivsim_bridges/outputs/shapley.csv'
OUT = 'docs/interim/figures'
YEAR = int(sys.argv[1]) if len(sys.argv) > 1 else 2020
SLOTS = ['D', 'RN', 'V', 'C']
LABEL = dict(D='Population (D)', RN='Risk & network (RN)', V='Disease (V = S+T+H)', C='Cascade (C)')
QUANTS = [  # key, title, scale, unit
    ('new_infections', 'New infections', 1e-3, 'k'),
    ('undiagnosed', 'Undiagnosed', 1, ''),
    ('diagnosed_naive', 'Diagnosed, never treated', 1, ''),
    ('on_art', 'On ART', 1, ''),
    ('interrupted', 'Interrupted', 1, ''),
]
# Reference palette (dataviz skill, references/palette.md), as the other decomposition figures:
# C keeps its blue, the network aqua (decomp5's N), the disease orange (decomp1's H); D yellow; total neutral ink.
COL = dict(D='#f2a600', RN='#00b894', V='#f47230', C='#257de0', total='#4d4d4d')
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 13, 'axes.titlesize': 15,
                     'axes.edgecolor': AXIS, 'axes.labelcolor': INK, 'xtick.color': INK2, 'ytick.color': INK2,
                     'text.color': INK})


def main():
    sh = pd.read_csv(A38)
    sh = sh[sh.year == YEAR]
    fig, axes = plt.subplots(1, len(QUANTS), figsize=(20, 6.2), sharey=True)
    rows = SLOTS + ['total']
    y = {r: i for i, r in enumerate(rows)}
    for ax, (q, title, sc, unit) in zip(axes, QUANTS):
        d = sh[sh.quantity == q].set_index('slot')
        vals = {s: (d.loc[s, 'value']*sc, d.loc[s, 'lo']*sc, d.loc[s, 'hi']*sc) for s in SLOTS}
        vals['total'] = (sum(v[0] for v in vals.values()), None, None)
        lim = max(max(abs(v) for v in (m, lo, hi) if v is not None) for m, lo, hi in vals.values())*1.65
        for r in rows:
            m, lo, hi = vals[r]
            ax.barh(y[r], m, height=0.6, color=COL[r], zorder=2)
            if lo is not None:
                ax.plot([lo, hi], [y[r]]*2, color=INK, lw=1.5, zorder=3)
            edge = max(m, hi) if (hi is not None and m >= 0) else (min(m, lo) if lo is not None else m)
            txt = (f'{m:+.1f}{unit}' if unit else f'{m:+.1f}').replace('-', '−')
            ax.text(edge + (0.04*lim if m >= 0 else -0.04*lim), y[r], txt, va='center',
                    ha='left' if m >= 0 else 'right', fontsize=12, color=INK,
                    weight='bold' if r == 'total' else 'normal')
        ax.axvline(0, color=AXIS, lw=1, zorder=1)
        ax.axhline(len(SLOTS) - 0.5, color=GRID, lw=1)
        ax.set_xlim(-lim, lim)
        ax.set_title(title, loc='left', weight='bold')
        ax.set_xlabel('thousands a year' if unit else 'percentage points', color=INK2)
        ax.grid(axis='x', color=GRID, lw=0.8, zorder=0)
        for sp in ('top', 'right', 'left'):
            ax.spines[sp].set_visible(False)
        ax.tick_params(axis='y', length=0)
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels([LABEL.get(r, 'Total: EMOD′ − HIVsim') for r in rows], fontsize=13, color=INK)
    axes[0].invert_yaxis()
    fig.text(0.01, 0.97, f'HIVsim → EMOD′, {YEAR}: each part\'s Shapley value over all 16 combinations of D, RN, V and C',
             fontsize=19, weight='bold', va='top')
    fig.text(0.01, 0.905, 'Uncalibrated. Shares are % of sexual transmissions by the source\'s status (Figure 3A\'s categories). '
             'The four parts add up to the total.', fontsize=13, color=INK2, va='top')
    n_cnt = int(sh[sh.quantity == 'new_infections'].n.iloc[0])
    n_sh = int(sh[sh.quantity == 'on_art'].n.iloc[0])
    fig.text(0.01, 0.015, f'Whiskers: 95% t intervals, paired by cell (new infections {n_cnt} cells: EMOD′ sets 0, 25, 50 × 16 seeds; '
             f'shares {n_sh} cells, those with shares defined in all 16 combinations). HIVsim\'s parameters provisional.\n'
             'Differences between these builds, not the published models. Hybrids are counterfactuals, not predictions. '
             'Source: analysis 38, outputs/shapley.csv.', fontsize=11, color=INK2, va='bottom')
    fig.subplots_adjust(left=0.13, right=0.99, top=0.78, bottom=0.2, wspace=0.2)
    for ext in ('png', 'svg'):
        fig.savefig(f'{OUT}/decomp6_hivsim_emod_shapley_{YEAR}.{ext}', dpi=150)
    print('wrote', f'{OUT}/decomp6_hivsim_emod_shapley_{YEAR}.png')


if __name__ == '__main__':
    main()

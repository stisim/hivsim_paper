"""Slide figures for the 15 Dec 2026 interim review: decomposing the EMOD′–Optima′ gap.

Run from the repo root (reads stored outputs only, runs no simulations):

    python docs/interim/make_decomposition_figures.py

Writes PNG + SVG to docs/interim/figures/ and prints the numbers quoted in
docs/interim/figures_decomposition.md.

Sources
- analyses/29_h_refit/outputs/{steps,cells}.csv: C, H and C+H steps both ways,
  uncalibrated and compensated (direction 1 identical to analysis 27; direction 2
  supersedes analysis 27's, which predates the pregnancy record and its fixes).
- analyses/32_art_infectiousness/outputs/steps.csv: the ART-infectiousness lever,
  run alone on each model's own (code with analysis 31's change, own cells of its own).
- analyses/33_*/outputs (optional, not yet run): C+H+lever together. See A33 below.
"""
import glob
import os
import textwrap

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

A29 = 'analyses/29_h_refit/outputs'
A32 = 'analyses/32_art_infectiousness/outputs'
OUT = 'docs/interim/figures'
YEARS = (2020, 2024)

# Analysis 33 (C+H+lever, both ways). When it lands, set the arm names to those in
# its cells.csv (same columns as analysis 29's: year, arm, cell, direction, the
# quantities, and `calibration` if present). With a C+H arm in the same cells the
# lever step after C+H is paired; without one it falls back to a33's C+H+lever − own
# minus a29's C+H − own (no interval, flagged on the figure).
A33 = dict(glob='analyses/33_*/outputs/cells.csv', own='own', ch='CH', chl='CHL')

QUANTS = [  # key, panel title, scale, unit
    ('new_infections', 'New infections', 1e-3, 'k'),
    ('undiagnosed', 'Undiagnosed', 1, ' pts'),
    ('diagnosed_naive', 'Diagnosed, never treated', 1, ' pts'),
    ('on_art', 'On ART', 1, ' pts'),
    ('interrupted', 'Interrupted', 1, ' pts'),
]
NAME = dict(emod='EMOD′', optima='Optima′')
OWNER = dict(emod="EMOD′'s", optima="Optima′'s")
OTHER = dict(emod='optima', optima='emod')

# Reference palette (dataviz skill, references/palette.md): categorical slots 1-3,
# which validate all-pairs in light mode; neutral inks for anchors and remainder.
C_COL, H_COL, LEVER_COL, A33_COL = '#257de0', '#f47230', '#00b894', '#6a4ce2'
ANCHOR_COL, REM_COL = '#4d4d4d', '#b0b0b0'
UNCAL_COL, COMP_COL = '#84b9f3', '#1757ac'  # ordinal blue pair (steps 250 / 600)
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 15, 'axes.titlesize': 17,
    'axes.titleweight': 'bold', 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
    'xtick.color': INK2, 'ytick.color': INK, 'axes.spines.top': False,
    'axes.spines.right': False, 'svg.fonttype': 'none', 'text.color': INK,
})


def fmt(v, unit, sign=False):
    s = f'{v:+.1f}' if sign else f'{v:.1f}'
    return s.replace('-', '−') + unit


def save(fig, name):
    os.makedirs(OUT, exist_ok=True)
    for ext in ('png', 'svg'):
        fig.savefig(f'{OUT}/{name}.{ext}', dpi=200 if ext == 'png' else None,
                    bbox_inches='tight', facecolor='white')
    plt.close(fig)
    print('wrote', f'{OUT}/{name}.png/.svg')


def wrap_note(t, width=190):
    return textwrap.fill(t, width)


def welch(a, b):
    """Mean of a − b with a 95% Welch interval (unpaired)."""
    d = a.mean() - b.mean()
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    h = stats.t.ppf(0.975, df) * np.sqrt(va + vb)
    return d, d - h, d + h


def paired(x):
    h = stats.t.ppf(0.975, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
    return x.mean(), x.mean() - h, x.mean() + h


# ---------------------------------------------------------------- data
steps29 = pd.read_csv(f'{A29}/steps.csv')
steps29 = steps29[~steps29.conditioned]  # every run took off; conditioning changes nothing
cells29 = pd.read_csv(f'{A29}/cells.csv')
steps32 = pd.read_csv(f'{A32}/steps.csv')


def step(d, y, cal, q, name):
    r = steps29[(steps29.direction == d) & (steps29.year == y) & (steps29.calibration == cal)
                & (steps29.quantity == q) & (steps29.step == name)].iloc[0]
    return r.delta, r.lo, r.hi


def arm(d, y, cal, a, q):
    c = cells29[(cells29.direction == d) & (cells29.year == y) & (cells29.calibration == cal)
                & (cells29.arm == a)]
    return c.set_index('cell')[q]


def lever(d, y, q):
    r = steps32[(steps32.direction == d) & (steps32.year == y) & (steps32.q == q)].iloc[0]
    return r.delta, r.lo, r.hi, r.gap


def a33_step(d, y, cal, q):
    """Lever added after C+H (analysis 33), as (delta, lo, hi, paired) or None."""
    files = glob.glob(A33['glob'])
    if not files:
        return None
    c = pd.read_csv(files[0])
    c = c[(c.direction == d) & (c.year == y)]
    if 'calibration' in c:
        c = c[c.calibration == cal]
    elif cal != 'uncalibrated':
        return None
    if A33['chl'] not in set(c.arm): # Analysis 33 as merged has no C+H+lever arm
        return None
    get = lambda a: c[c.arm == a].set_index('cell')[q]
    if A33['ch'] in set(c.arm):
        return (*paired((get(A33['chl']) - get(A33['ch'])).dropna()), True)
    dchl = (get(A33['chl']) - get(A33['own'])).mean()
    return dchl - step(d, y, cal, q, 'C and H')[0], np.nan, np.nan, False


def waterfall_rows(d, y, cal, q, scale):
    """Rows of one panel: own → Shapley C → Shapley H → [lever after C+H] → remainder → other."""
    own = arm(d, y, cal, 'own', q).mean()
    other_cells = arm(OTHER[d], y, cal, 'own', q)
    other = other_cells.mean()
    rows = [dict(kind='anchor', start=0, end=own)]
    run = own
    for part, col in (('C', C_COL), ('H', H_COL)):
        dl, lo, hi = step(d, y, cal, q, f'Shapley {part}')
        first = step(d, y, cal, q, f'{part} first')[0]
        second = step(d, y, cal, q, f'{part} second')[0]
        rows.append(dict(kind='step', col=col, start=run, end=run + dl, lo=run + lo, hi=run + hi,
                         first=run + first, second=run + second))
        run += dl
    extra = a33_step(d, y, cal, q)
    if extra is not None:
        dl, lo, hi, ok = extra
        rows.append(dict(kind='step', col=A33_COL, start=run, end=run + dl, lo=run + lo,
                         hi=run + hi, a33=True, paired=ok))
        run += dl
        rem = (other - run, np.nan, np.nan)  # TODO: Welch on a33's CHL cells once its format is known
    else:
        ch_cells = arm(d, y, cal, 'CH', q)
        rem = welch(other_cells, ch_cells)  # unpaired: the ends are different models
    rows.append(dict(kind='rem', col=REM_COL, start=run, end=other, lo=run + rem[1], hi=run + rem[2]))
    rows.append(dict(kind='anchor', start=0, end=other))
    if cal == 'uncalibrated':
        dl, lo, hi, _ = lever(d, y, q)
        rows.append(dict(kind='lever', col=LEVER_COL, start=own, end=own + dl, lo=own + lo, hi=own + hi))
    for r in rows:
        for k in ('start', 'end', 'lo', 'hi', 'first', 'second'):
            if k in r:
                r[k] *= scale
    return rows, own * scale, other * scale


def row_labels(d, cal, rows):
    o = OTHER[d]
    labs = [f'{NAME[d]} (own)',
            f"+ {OWNER[o]} cascade (C)",
            f"+ {OWNER[o]} natural history (H)"]
    if any(r.get('a33') for r in rows):
        labs.append(f"+ {OWNER[o]} ART infectiousness,\n   after C+H (analysis 33)")
    labs += ['+ parts not yet swapped\n   (network, transmission, …)', f'= {NAME[o]} (own)']
    if cal == 'uncalibrated':
        labs.append(f"{OWNER[o]} ART infectiousness\nalone, on {NAME[d]} (separate run)")
    return labs


# ---------------------------------------------------------------- figure 1
def fig_waterfall(d, y, cal):
    fig, axes = plt.subplots(1, len(QUANTS), figsize=(24, 8.6), sharey=True,
                             gridspec_kw=dict(wspace=0.12))
    for ax, (q, title, scale, unit) in zip(axes, QUANTS):
        rows, own, other = waterfall_rows(d, y, cal, q, scale)
        n = len(rows)
        ypos = list(range(n))
        if rows[-1]['kind'] == 'lever':
            ypos[-1] = n - 1 + 0.45  # visual gap: not part of the chain
        for i, (r, yy) in enumerate(zip(rows, ypos)):
            left, width = min(r['start'], r['end']), abs(r['end'] - r['start'])
            if r['kind'] == 'anchor':
                ax.barh(yy, width, left=left, height=0.55, color=ANCHOR_COL)
            else:
                ax.barh(yy, width, left=left, height=0.55, color=r['col'],
                        hatch='//' if r['kind'] == 'lever' else None, edgecolor='white', linewidth=0)
                if np.isfinite(r.get('lo', np.nan)):
                    ax.plot([r['lo'], r['hi']], [yy, yy], color=INK, lw=2, solid_capstyle='butt')
                    ax.plot([r['lo']] * 2, [yy - .13, yy + .13], color=INK, lw=2)
                    ax.plot([r['hi']] * 2, [yy - .13, yy + .13], color=INK, lw=2)
                if 'first' in r:
                    ax.plot(r['first'], yy - 0.42, marker='v', ms=9, mfc='white', mec=INK, mew=1.6, ls='')
                    ax.plot(r['second'], yy - 0.42, marker='v', ms=9, color=INK, ls='')
            # connector to the next row of the chain
            if i < n - 1 and rows[i + 1]['kind'] in ('step', 'rem') and r['kind'] != 'lever':
                ax.plot([r['end']] * 2, [yy + .28, ypos[i + 1] - .28], color=INK2, lw=1)
            val = r['end'] if r['kind'] == 'anchor' else r['end'] - r['start']
            txt = fmt(val, unit, sign=r['kind'] != 'anchor')
            if r.get('a33') and not r.get('paired', True):
                txt += '*'
            ext = [r['start'], r['end']] + [r[k] for k in ('hi', 'lo', 'first', 'second')
                                            if np.isfinite(r.get(k, np.nan))]
            ax.text(max(ext), yy, '  ' + txt, va='center', ha='left', fontsize=14, color=INK)
        lo_x = min(0, *[min(r['start'], r['end'], r.get('lo', np.inf), r.get('first', np.inf),
                            r.get('second', np.inf)) for r in rows])
        hi_x = max(max(r['start'], r['end'], r.get('hi', -np.inf), r.get('first', -np.inf),
                       r.get('second', -np.inf)) for r in rows)
        ax.set_xlim(lo_x - 0.03 * (hi_x - lo_x), hi_x + 0.42 * (hi_x - lo_x))
        ax.axvline(0, color=AXIS, lw=1)
        ax.grid(axis='x', color=GRID, lw=1)
        ax.set_axisbelow(True)
        ax.tick_params(axis='y', length=0)
        ax.set_title(f'{title}\n', loc='left')
        ax.text(0, 1.012, f'gap {fmt(other - own, unit, sign=True)}', transform=ax.transAxes,
                fontsize=14, color=INK2)
        ax.set_xlabel('thousands a year' if q == 'new_infections' else '% of sexual transmissions')
        ax.spines['left'].set_visible(False)
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels(row_labels(d, cal, rows), fontsize=15)
    axes[0].invert_yaxis()

    o = OTHER[d]
    calname = 'uncalibrated' if cal == 'uncalibrated' else 'compensated: hybrids and ends each refit'
    if cal == 'uncalibrated':
        head = ("C and H together close the 'diagnosed, never treated' gap; "
                'H moves new infections by many times the gap')
    else:
        head = ("Refit: C and H still close the 'diagnosed, never treated' gap; "
                "H's effect on new infections shrinks")
    fig.suptitle(f'{NAME[d]} taking {OWNER[o]} parts, {y}:\n{head}', x=0.08, ha='left',
                 fontsize=22, fontweight='bold', y=1.10, linespacing=1.3)
    fig.text(0.08, 0.985,
             f'Waterfall from {NAME[d]} to {NAME[o]} ({calname}; 48 paired cells). C and H interact, so each '
             'bar is its Shapley value (mean of swapping it first and second); ▽ swapped first, ▼ swapped second.',
             fontsize=14, color=INK2, ha='left')
    notes = ['Whiskers: 95% intervals, paired over cells (remainder: unpaired, the two ends are different models). '
             'Hybrids are counterfactuals, not predictions.']
    if cal == 'uncalibrated':
        notes.append('Hatched bar: the lever run alone on the own model (analysis 32), not on top of C+H, '
                     'so it is not part of the chain.')
    if any(r.get('a33') and not r.get('paired', True) for r in rows):
        notes.append('* lever after C+H from analysis 33 minus analysis 29 (not paired, no interval).')
    fig.text(0.08, -0.04, '\n'.join(notes), fontsize=13, color=INK2, ha='left', va='top')
    save(fig, f'decomp1_waterfall_{d}_{y}_{cal}')


# ---------------------------------------------------------------- figure 2
def fig_absorbed(y):
    comps = [('emod', 'C'), ('emod', 'H'), ('optima', 'C'), ('optima', 'H')]
    labs = [f"{OWNER[OTHER[d]]} {'cascade (C)' if p == 'C' else 'natural history (H)'}\ninto {NAME[d]}"
            for d, p in comps]
    fig, axes = plt.subplots(1, len(QUANTS), figsize=(24, 7.8), sharey=True,
                             gridspec_kw=dict(wspace=0.12))
    h = 0.34
    for ax, (q, title, scale, unit) in zip(axes, QUANTS):
        vals = []
        for i, (d, p) in enumerate(comps):
            for j, (cal, col) in enumerate((('uncalibrated', UNCAL_COL), ('compensated', COMP_COL))):
                dl, lo, hi = (v * scale for v in step(d, y, cal, q, f'{p} first'))
                yy = i + (j - 0.5) * (h + 0.04)
                ax.barh(yy, dl, height=h, color=col)
                ax.plot([lo, hi], [yy, yy], color=INK, lw=1.8)
                vals += [lo, hi, dl, 0]
                ax.text(max(hi, 0), yy, '  ' + fmt(dl, unit, sign=True), va='center', fontsize=12.5)
        lo_x, hi_x = min(vals), max(vals)
        ax.set_xlim(lo_x - 0.05 * (hi_x - lo_x), hi_x + 0.45 * (hi_x - lo_x))
        ax.axvline(0, color=AXIS, lw=1.2)
        ax.grid(axis='x', color=GRID, lw=1)
        ax.set_axisbelow(True)
        ax.tick_params(axis='y', length=0)
        ax.spines['left'].set_visible(False)
        ax.set_title(title, loc='left')
        ax.set_xlabel('Δ, thousands a year' if q == 'new_infections' else 'Δ, percentage points')
    axes[0].set_yticks(range(4))
    axes[0].set_yticklabels(labs, fontsize=15)
    axes[0].invert_yaxis()
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=UNCAL_COL, label='uncalibrated'),
                        Patch(color=COMP_COL, label='compensated (hybrid and own model each refit)')],
               loc='upper left', bbox_to_anchor=(0.08, 0.99), ncol=2, frameon=False, fontsize=15)
    fig.suptitle(f"What refitting absorbs, {y}: it absorbs most of each part's effect on new "
                 "infections into EMOD′,\nless into Optima′; the shifts in the shares largely survive",
                 x=0.08, ha='left', fontsize=21, fontweight='bold', y=1.12, linespacing=1.3)
    fig.text(0.08, -0.04,
             wrap_note('Each part swapped alone into the own model (analyses 28/29 "first" steps); paired Δ with 95% intervals '
             'over 48 cells. Compensated Δs into Optima′ include Optima′\'s own refit (ART uptake 1.73, '
             'which lowers its 2020 infections by 13.4k), which is why C into Optima′ grows.'),
             fontsize=13, color=INK2, ha='left', va='top')
    save(fig, f'decomp2_calibration_absorbs_{y}')


# ---------------------------------------------------------------- figure 3
def fig_lever(y):
    qs = [('new_infections', 'New infections', 1e-3, 'k'), ('on_art', "'On ART' share", 1, ' pts')]
    fig, axes = plt.subplots(1, 2, figsize=(18, 6.2), sharey=True, gridspec_kw=dict(wspace=0.1))
    labs = [f"{NAME[d]} with {OWNER[OTHER[d]]}\nART infectiousness" for d in ('emod', 'optima')]
    for ax, (q, title, scale, unit) in zip(axes, qs):
        xs = [1]
        for i, d in enumerate(('emod', 'optima')):
            dl, lo, hi, gap = lever(d, y, q)
            s = dl / gap
            slo, shi = sorted((lo / gap, hi / gap))
            ax.barh(i, s, height=0.5, color=LEVER_COL)
            ax.plot([slo, shi], [i, i], color=INK, lw=2)
            ax.text(shi, i, f'  {s:.2f}× the gap\n  (Δ {fmt(dl * scale, unit, sign=True)}, gap '
                    f'{fmt(gap * scale, unit, sign=True)})', va='center', fontsize=14)
            xs += [slo, shi]
        ax.axvline(0, color=AXIS, lw=1.2)
        ax.axvline(1, color=INK2, lw=1.5)
        ax.text(1, -0.48, ' closes the gap', color=INK2, fontsize=13, va='bottom')
        ax.set_xlim(min(0, min(xs)) - 0.05, max(xs) * 1.5)
        ax.grid(axis='x', color=GRID, lw=1)
        ax.set_axisbelow(True)
        ax.tick_params(axis='y', length=0)
        ax.spines['left'].set_visible(False)
        ax.set_title(title, loc='left')
        ax.set_xlabel('Δ as a share of the gap between the two models')
    axes[0].set_yticks([0, 1])
    axes[0].set_yticklabels(labs, fontsize=15)
    axes[0].set_ylim(1.6, -0.6)
    ni = [lever(d, y, 'new_infections') for d in ('emod', 'optima')]
    oa = [lever(d, y, 'on_art')[0] / lever(d, y, 'on_art')[3] for d in ('emod', 'optima')]
    tot = (f'by more than the whole gap' if min(x[0] / x[3] for x in ni) > 1
           else f'by {min(x[0] / x[3] for x in ni):.2f}–{max(x[0] / x[3] for x in ni):.2f}× the gap')
    fig.suptitle(f'ART infectiousness lever, {y}: moves new infections {tot}, '
                 f"but the 'on ART' share only ~{100 * np.mean(oa):.0f}% of its gap",
                 x=0.1, ha='left', fontsize=21, fontweight='bold', y=1.03)
    fig.text(0.1, -0.06,
             wrap_note('Per-act infectiousness on ART swapped as parameters (suppressed 0.04 vs 0, unsuppressed 0.65 vs 0.5, '
             'relative to untreated chronic); each model keeps its mechanism. Uncalibrated; paired Δ, 95% interval '
             'over 48 cells, divided by the gap between the own arms (analysis 32).', 150),
             fontsize=13, color=INK2, ha='left', va='top')
    save(fig, f'decomp3_art_infectiousness_lever_{y}')


# ---------------------------------------------------------------- numbers for the notes
def print_numbers():
    pd.set_option('display.width', 200)
    for cal in ('uncalibrated', 'compensated'):
        for y in YEARS:
            for d in ('emod', 'optima'):
                print(f'\n== {cal} {y} {NAME[d]} → {NAME[OTHER[d]]}')
                for q, title, scale, unit in QUANTS:
                    rows, own, other = waterfall_rows(d, y, cal, q, scale)
                    gap = other - own
                    parts = [f'{title}: own {own:.1f}, other {other:.1f}, gap {gap:+.1f}']
                    names = {C_COL: 'ShapC', H_COL: 'ShapH', A33_COL: 'lever after C+H',
                             REM_COL: 'not yet swapped', LEVER_COL: 'lever alone'}
                    for r in rows:
                        if r['kind'] == 'anchor':
                            continue
                        nm = names[r['col']]
                        dl = r['end'] - r['start']
                        parts.append(f"{nm} {dl:+.1f} [{r['lo'] - r['start']:+.1f},{r['hi'] - r['start']:+.1f}]"
                                     f" ({dl / gap:.2f} of gap)")
                    ch = step(d, y, cal, q, 'C and H')[0] * scale
                    parts.append(f'C+H {ch:+.1f} ({ch / gap:.2f})')
                    print('  ' + '; '.join(parts))


if __name__ == '__main__':
    for y in YEARS:
        for d in ('emod', 'optima'):
            for cal in ('uncalibrated', 'compensated'):
                fig_waterfall(d, y, cal)
        fig_absorbed(y)
        fig_lever(y)
    print_numbers()

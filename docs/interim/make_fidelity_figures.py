"""Slide figures for the 15 Dec 2026 review: the rebuilds reproduce the originals, Figure 3A at our two ends,
and a full swap path that lands on the other model. Reads existing analysis outputs only (no simulations).

Run from the repo root:  python docs/interim/make_fidelity_figures.py
Writes PNG + SVG to docs/interim/figures/. Notes on each figure: docs/interim/figures_fidelity.md.
"""
import re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

A = Path('analyses')
OUT = Path('docs/interim/figures')
OUT.mkdir(parents=True, exist_ok=True)

# Reference palette (dataviz skill, references/palette.md, light mode)
BLUE, ORANGE, AQUA, YELLOW = '#257de0', '#f47230', '#00b894', '#f2a600'
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
ORIG, REBUILD = BLUE, ORANGE  # original model vs our rebuild
CATS = ['undiagnosed', 'diagnosed_never_treated', 'on_art', 'interrupted']
CAT_LABEL = {'undiagnosed': 'Undiagnosed', 'diagnosed_never_treated': 'Diagnosed, never treated',
             'on_art': 'On ART', 'interrupted': 'Interrupted ART'}
CAT_COLOR = dict(zip(CATS, [BLUE, ORANGE, AQUA, YELLOW]))
CAT_TEXT = {'undiagnosed': 'white', 'diagnosed_never_treated': 'white', 'on_art': 'white', 'interrupted': '#0b0b0b'}

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'font.size': 17,
    'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'axes.titlesize': 19, 'axes.titlecolor': INK,
    'axes.titleweight': 'bold', 'axes.titlelocation': 'left', 'axes.titlepad': 12,
    'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelsize': 15, 'ytick.labelsize': 15,
    'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 1, 'axes.axisbelow': True,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False,
    'svg.fonttype': 'none', 'figure.facecolor': 'white',
})
SLIDE = (13.33, 7.5)


def frame(fig, title, subtitle, note=None):
    fig.text(0.03, 0.965, title, fontsize=26, weight='bold', color=INK, va='top')
    fig.text(0.03, 0.895, subtitle, fontsize=16, color=INK2, va='top')
    if note:
        fig.text(0.03, 0.02, note, fontsize=13, color=INK2, va='bottom')


def save(fig, name):
    for ext in ('png', 'svg'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=150)
    plt.close(fig)
    print('wrote', OUT / f'{name}.png')


def kfmt(ax, axis='y'):
    f = matplotlib.ticker.FuncFormatter(lambda v, _: f'{v/1e6:.1f}M' if v >= 1e6 else (f'{v/1e3:,.0f}K' if v >= 1e3 else f'{v:,.0f}'))
    (ax.yaxis if axis == 'y' else ax.xaxis).set_major_formatter(f)


def band(ax, df, col, color, label, scale=1.0):
    g = df.groupby('year')[col]
    md, lo, hi = (g.median()*scale, g.quantile(0.1)*scale, g.quantile(0.9)*scale)
    ax.fill_between(md.index, lo, hi, color=color, alpha=0.12, lw=0)
    ax.plot(md.index, md, color=color, lw=2.5, label=label, solid_capstyle='round')
    return md


def wquant(x, w, q):
    i = np.argsort(x); x, w = np.asarray(x)[i], np.asarray(w)[i]
    c = (np.cumsum(w) - 0.5*w)/w.sum()
    return np.interp(q, c, x)


# ---------- Figure 1a: EMOD′ vs EMOD binary over time (analysis 04) ----------
def fig1a():
    s = pd.read_csv(A/'04_emod_full/outputs/series.csv.gz')
    s = s[s.year >= 1990]
    fig, axes = plt.subplots(1, 3, figsize=SLIDE)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.70, bottom=0.17, wspace=0.28)
    for ax, (col, ttl) in zip(axes, [('Newly Infected', 'New infections a year'), ('plhiv', 'People with HIV'), ('on_art', 'On ART')]):
        for model, color, lab in [('emod', ORIG, 'EMOD (binary)'), ('v4', REBUILD, 'EMOD′ (our rebuild)')]:
            band(ax, s[s.model == model], col, color, lab, scale=100)  # 1% agent sample -> people
        ax.set_title(ttl); kfmt(ax); ax.set_xlim(1990, 2024); ax.set_xticks([1990, 2000, 2010, 2020]); ax.set_ylim(bottom=0)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper left', bbox_to_anchor=(0.025, 0.85), ncol=2, fontsize=17, handlelength=1.5)
    frame(fig, 'EMOD′ reproduces EMOD within run-to-run noise',
          'Same inputs, 10 parameter sets. Line: median of runs; band: 10–90% (EMOD 10 runs, EMOD′ 30)',
          'Source: analysis 04. Original input files, before the two fixes of analysis 17 (population ~2× Malawi): this checks the rebuild, not Malawi.\n'
          'Counts are agents × 100. 2020 medians, EMOD′/EMOD: new infections 0.99, PLHIV 0.96, on ART 0.96.')
    save(fig, 'fig1a_emod_rebuild_over_time')


# ---------- Figure 1b: EMOD′ vs EMOD, sources of transmission over time (analysis 09) ----------
def fig1b():
    s = pd.read_csv(A/'09_transmission_by_cascade_stage/outputs/shares_coarse.csv.gz')
    s['diagnosed_never_treated'] = s.diagnosed_naive
    s['on_art'] = s.art_lt6m + s.art_supp + s.art_nonsupp
    s = s[(s.year >= 2000) & (s.year <= 2024)]
    fig, axes = plt.subplots(1, 4, figsize=SLIDE, sharey=True)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.68, bottom=0.17, wspace=0.12)
    for ax, c in zip(axes, CATS):
        for model, color in [('EMOD', ORIG), ('EMOD′', REBUILD)]:
            band(ax, s[s.model == model], c, color, {'EMOD': 'EMOD (binary)', 'EMOD′': 'EMOD′ (our rebuild)'}[model], scale=100)
        ax.set_title(CAT_LABEL[c] if c != 'diagnosed_never_treated' else 'Diagnosed,\nnever treated', fontsize=18)
        ax.set_xlim(2000, 2024); ax.set_xticks([2000, 2010, 2020]); ax.set_ylim(0, 100)
    for ax in axes[1:]:
        ax.tick_params(labelleft=False)
    axes[0].set_ylabel('% of new infections')
    fig.legend(*axes[0].get_legend_handles_labels(), loc='upper left', bbox_to_anchor=(0.025, 0.85), ncol=2, fontsize=17, handlelength=1.5)
    frame(fig, 'EMOD′ reproduces where EMOD\'s infections come from',
          'Share of sexual transmissions by the source partner\'s status. Median and 10–90% of 50 runs per model',
          'Source: analysis 09; 133 of 144 category-years within 2 SE. Original files, so neither re-enrols after ART dropout ("interrupted" 50%;\n'
          'published EMOD 17%). With Daniel\'s fix, 2020 interrupted: binary 13.9%, EMOD′ 12.9% (analyses 18 and 17; EMOD′ set 0 only).')
    save(fig, 'fig1b_emod_rebuild_sources')


# ---------- Figure 1c: Optima′ ladder (analyses 23 log, 20, 26) ----------
def fig1c():
    # (a) Optima′ ODE vs Optima: worst year 2000–2020 (deterministic), from the latest acceptance log
    log = (A/'23_optima_cascade_table/logs/acceptance_after.log').read_text()
    acc = {m.group(1): float(m.group(2)) for m in re.finditer(r'^(plhiv|diag|treat|supp|inci|deaths)\s+([\d.]+)', log, re.M)}
    # (b) agents (400k) vs ODE: mean % over years and worst year
    t = (A/'20_optima_agents/outputs/tables_400000.txt').read_text().split('Agents vs original ODE')[1].split('Agents vs agent pieces')[0]
    ag = {m.group(1): (float(m.group(2)), float(m.group(3))) for m in re.finditer(r'^(plhiv|diag|treat|supp|inci_year|deaths_year)\s+(-?[\d.]+)\s+([\d.]+)', t, re.M)}
    # (c) modules vs declared agents (100k, 64 seeds each, Optima's order = default)
    b = pd.read_csv(A/'26_optima_modules/outputs/by_year_100000.csv')
    b = b[(b.year >= 2000) & (b.year <= 2020)]
    rows = [('People with HIV', 'plhiv', 'plhiv', 'plhiv'), ('Diagnosed', 'diag', 'diag', 'diagnosed'),
            ('On ART', 'treat', 'treat', 'on_art'), ('Virally suppressed', 'supp', 'supp', 'suppressed'),
            ('New infections', 'inci', 'inci_year', 'new_infections'), ('HIV deaths', 'deaths', 'deaths_year', 'hiv_deaths')]
    worst = np.array([[acc[a], ag[g][1], b[b.output == m].rel.abs().max()] for _, a, g, m in rows])
    mean = np.array([[np.nan, ag[g][0], b[b.output == m].rel.mean()] for _, a, g, m in rows])
    titles = ['Optima′ equations\nvs Optima', 'Optima′ as agents (400k)\nvs its equations', 'As swappable modules\nvs one agent model']
    fig, axes = plt.subplots(1, 3, figsize=SLIDE, sharey=True)
    fig.subplots_adjust(left=0.19, right=0.98, top=0.66, bottom=0.2, wspace=0.14)
    y = np.arange(len(rows))[::-1]
    for j, ax in enumerate(axes):
        ax.barh(y, worst[:, j], height=0.5, color='#b6d5f8', label='Worst year, 2000–2020')
        if j:
            ax.scatter(np.abs(mean[:, j]), y, s=110, color=BLUE, edgecolor='white', lw=2, zorder=3, label='Average over years')
        ax.axvline(2, color=INK2, lw=1.2)
        ax.set_xlim(0, 5); ax.set_xticks([0, 1, 2, 3, 4]); ax.set_xticklabels(['0', '1', '2%', '3', '4'])
        ax.set_title(titles[j], fontsize=17); ax.grid(axis='y', visible=False)
        for yi, w in zip(y, worst[:, j]):
            ax.text(w + 0.08, yi, f'{w:.1f}', va='center', fontsize=14, color=INK)
    axes[0].set_yticks(y); axes[0].set_yticklabels([r[0] for r in rows], fontsize=16)
    h1, l1 = axes[1].get_legend_handles_labels()
    fig.legend(h1, l1, loc='upper left', bbox_to_anchor=(0.025, 0.85), ncol=2, fontsize=16)
    frame(fig, 'Optima′ reproduces our Optima project, as equations and as agents',
          'Absolute % difference, each year 2000–2020 (Optima\'s Malawi 2022 project). Line at 2%',
          'Sources: analyses 23 (left, acceptance log), 20 (middle, 16 seeds), 26 (right, 64 vs 64 seeds, 100k agents). Left: new infections\n'
          'pass 2% only in 2017 (2.2%) and 2020 (2.4%), from how Optima holds its cascade from 2020 (signed off 13 Dec). Right: single years\n'
          'have SE ~1% for infections and deaths, so worst years there are mostly noise; averages are ≤0.7%.')
    save(fig, 'fig1c_optima_rebuild')


# ---------- Figure 1d: real EMOD with the 2023 campaign (analyses 30, 25) ----------
def fig1d():
    arms = [('2025 campaign\n(what EMOD′ is built on)', A/'25_emod_all_sets/outputs/sets.csv', INK2),
            ('2023 campaign\n(as published)', A/'30_emod_campaign_2022/outputs/pub/sets.csv', BLUE),
            ('2023 campaign\n+ mortality fix', A/'30_emod_campaign_2022/outputs/mort/sets.csv', BLUE)]
    fig = plt.figure(figsize=SLIDE)
    ax = fig.add_axes([0.24, 0.19, 0.34, 0.50]); ax2 = fig.add_axes([0.74, 0.19, 0.24, 0.50])
    for i, (lab, f, color) in enumerate(arms):
        d = pd.read_csv(f); y = 2 - i
        q = [wquant(d.ni_2024, d.n_copies, p) for p in (0.05, 0.25, 0.5, 0.75, 0.95)]
        ax.plot([q[0], q[4]], [y, y], color=color, lw=2, solid_capstyle='round')
        ax.barh(y, q[3] - q[1], left=q[1], height=0.38, color=color, alpha=0.25 if color == INK2 else 0.3, lw=0)
        ax.scatter([q[2]], [y], s=150, color=color, edgecolor='white', lw=2, zorder=3)
        ax.text(q[2] + 900, y + 0.24, f'{q[2]/1e3:.1f}K', ha='left', va='bottom', fontsize=15, color=INK)
    ax.axvline(30582, color=ORANGE, lw=2.5)
    ax.text(30582, 2.62, 'Published 30,582', ha='center', va='bottom', fontsize=15, color=INK)
    ax.set_yticks([2, 1, 0]); ax.set_yticklabels([a[0] for a in arms], fontsize=15)
    ax.set_ylim(-0.6, 2.6); kfmt(ax, 'x'); ax.set_xlim(15000, 65000); ax.grid(axis='y', visible=False)
    ax.set_title('New infections in 2024, ages 15–64', pad=40)
    # Shares: published vs 2023 campaign as published
    g = pd.read_csv(A/'30_emod_campaign_2022/outputs/pub/groups.csv').iloc[0]
    pub = pd.read_csv('common/fig3a_malawi.csv', comment='#').query('model == "EMOD"')
    col = {'undiagnosed': 'undiagnosed', 'diagnosed_never_treated': 'diagnosed_never_treated', 'on_art': 'on_art', 'interrupted': 'interrupted_art'}
    labs = []
    for k, c in enumerate(CATS):
        for yr, dy in [(2020, 0.17), (2024, -0.17)]:
            yv = 3 - k + dy
            p = pub[(pub.year == yr) & (pub.category == col[c])].share.iloc[0]
            m = g[f'{col[c]}_{yr}']
            ax2.plot([p, m], [yv, yv], color=AXIS, lw=2)
            ax2.scatter([p], [yv], s=150, facecolor='none', edgecolor=ORANGE, lw=2.5, zorder=4)
            ax2.scatter([m], [yv], s=110, color=BLUE, edgecolor='white', lw=2, zorder=3)
            ax2.text(-1.5, yv, str(yr), ha='right', va='center', fontsize=12, color=INK2)
    ax2.set_yticks([3, 2, 1, 0]); ax2.set_yticklabels(['Undiagnosed', 'Diagnosed,\nnever treated', 'On ART', 'Interrupted'], fontsize=15)
    ax2.tick_params(axis='y', pad=40)
    ax2.set_xlim(0, 52); ax2.set_ylim(-0.6, 3.6); ax2.grid(axis='y', visible=False); ax2.set_xlabel('% of new infections')
    ax2.set_title('Figure 3A shares', pad=42)
    ax2.scatter([], [], s=150, facecolor='none', edgecolor=ORANGE, lw=2.5, label='Published'); ax2.scatter([], [], s=110, color=BLUE, label='Our EMOD run')
    ax2.legend(loc='lower left', bbox_to_anchor=(-0.04, 0.99), ncol=2, fontsize=14, handletextpad=0.1, columnspacing=0.8)
    frame(fig, 'Real EMOD + 2023 campaign = published answer',
          'EMOD binary, all 250 calibrated sets (weighted), 2 seeds each. Dot: median; box: 25–75%; line: 5–95% of sets',
          'Sources: analyses 30 and 25. Largest share difference 2.7 points (published shares digitised to ±1–2 points). With the 2025 campaign,\n'
          'which EMOD′ is built on, the published total sits at the 4th percentile. EMOD′ is to be rebuilt on the 2023 files in January.')
    save(fig, 'fig1d_emod_2023_campaign')


# ---------- Figure 2: Figure 3A at our two ends ----------
def fig2():
    pubf = pd.read_csv('common/fig3a_malawi.csv', comment='#')
    pubf['category'] = pubf.category.replace({'interrupted_art': 'interrupted'})
    def published(model, yr):
        return pubf[(pubf.model == model) & (pubf.year == yr)].set_index('category').share.reindex(CATS).values
    g = pd.read_csv(A/'30_emod_campaign_2022/outputs/pub/groups.csv').iloc[0]
    sets30 = pd.read_csv(A/'30_emod_campaign_2022/outputs/pub/sets.csv')
    c32 = pd.read_csv(A/'32_art_infectiousness/outputs/cells.csv').query('arm == "own"')
    c32 = c32.rename(columns={'diagnosed_naive': 'diagnosed_never_treated'})
    o19 = pd.read_csv(A/'19_fig3a_optima/outputs/shares_vs_published.csv').query('source == "Our Optima, sexual"').set_index('year')
    o19 = o19.rename(columns={'interrupted_art': 'interrupted'})
    oni = pd.read_csv(A/'19_fig3a_optima/outputs/optima_new_infections.csv').set_index('year')
    rows = {}
    for yr in (2020, 2024):
        e = c32[(c32.direction == 'emod') & (c32.year == yr)]; o = c32[(c32.direction == 'optima') & (c32.year == yr)]
        rows[yr] = [
            ('Published EMOD', published('EMOD', yr), '30.6K' if yr == 2024 else '–', 'pub'),
            ('EMOD, 2023 campaign', np.array([g[f'{c if c != "interrupted" else "interrupted_art"}_{yr}'] for c in CATS]),
             f'{wquant(sets30[f"ni_{yr}"], sets30.n_copies, 0.5)/1e3:.1f}K', 'ours'),
            ('EMOD′ (2025 campaign)', e[CATS].mean().values, f'{e.new_infections.mean()/1e3:.1f}K*', 'ours'),
            None,
            ('Optima′ (agents)', o[CATS].mean().values, f'{o.new_infections.mean()/1e3:.1f}K*', 'ours'),
            ('Our Optima (2022 project)', o19.loc[yr, CATS].values.astype(float), f'{oni.loc[yr, "all_ages"]/1e3:.1f}K*', 'ours'),
            ('Published Optima', published('Optima HIV', yr), '8.5K' if yr == 2024 else '~22K', 'pub'),
        ]
    fig, axes = plt.subplots(1, 2, figsize=SLIDE, sharey=True)
    fig.subplots_adjust(left=0.25, right=0.89, top=0.70, bottom=0.17, wspace=0.30)
    for ax, yr in zip(axes, (2020, 2024)):
        n = len(rows[yr])
        for i, r in enumerate(rows[yr]):
            if r is None:
                continue
            y = n - 1 - i; left = 0
            sh = np.asarray(r[1], float); sh = 100*sh/sh.sum()
            for c, v in zip(CATS, sh):
                ax.barh(y, v - 0.4, left=left + 0.2, height=0.72, color=CAT_COLOR[c], lw=0)
                if v >= 7:
                    ax.text(left + v/2, y, f'{v:.0f}', ha='center', va='center', fontsize=14, color=CAT_TEXT[c])
                left += v
            ax.text(102, y, r[2], va='center', fontsize=15, color=INK, weight='bold' if r[3] == 'pub' else 'normal')
        ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_xticklabels(['0', '50', '100%'])
        ax.grid(False); ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
        ax.set_title(str(yr), fontsize=22, pad=14)
        ax.text(102, n - 0.2, 'New\ninfections', fontsize=13, color=INK2, va='bottom')
    labels = [r[0] if r else '' for r in rows[2020]]
    axes[0].set_yticks(range(len(labels))[::-1]); axes[0].set_yticklabels(labels, fontsize=16)
    for t in axes[0].get_yticklabels():
        if t.get_text().startswith('Published'):
            t.set_fontweight('bold')
    handles = [plt.Rectangle((0, 0), 1, 1, color=CAT_COLOR[c]) for c in CATS]
    fig.legend(handles, [CAT_LABEL[c] for c in CATS], loc='upper left', bbox_to_anchor=(0.025, 0.86), ncol=4, fontsize=15, handlelength=1.0)
    frame(fig, 'Our EMOD′ end is close to Figure 3A; our Optima′ end is not',
          'Share of new infections by the source partner\'s status (%), Malawi. Bold: Bansi-Matharu et al. 2025, Fig 3A',
          '* All ages (EMOD′ not census-rescaled); EMOD′ and Optima′: means of 48 runs. Others: ages 15–64; – not published; published Optima\n'
          '2020 read by eye from its Fig 1A. Our Optima project isn\'t MIHPSA\'s; its 2024 is a projection with inputs frozen at 2020.\n'
          'EMOD′ uses the 2025 campaign. Sources: common/fig3a_malawi.csv; analyses 30, 32 (own arms), 19.')
    save(fig, 'fig2_fig3a_two_ends')


# ---------- Figure 3: the HIVsim -> EMOD′ (fixed) swap path, analysis 16 ----------
def fig3():
    m = pd.read_csv(A/'16_hivsim_to_emod/outputs/means_fixed.csv').query('year == 2020')
    m = m.set_index(['hybrid', 'output'])
    idn = pd.read_csv(A/'16_hivsim_to_emod/outputs/identity_fixed.csv').set_index('end')
    tk = pd.read_csv(A/'16_hivsim_to_emod/outputs/takeoff_fixed.csv')
    steps = [('HHHH', 'HIVsim'), ('HHHE', '+ EMOD′\'s interventions'), ('HHEE', '+ EMOD′\'s HIV disease'),
             ('HEEE', '+ EMOD′\'s network'), ('EEEE', '+ EMOD′\'s population\n= EMOD′')]
    fig, ax = plt.subplots(figsize=SLIDE)
    fig.subplots_adjust(left=0.25, right=0.66, top=0.72, bottom=0.2)
    n = len(steps)
    for i, (h, lab) in enumerate(steps):
        y = n - 1 - i; left = 0
        sh = np.array([m.loc[(h, f'tx_{k}'), 'mean_cond'] for k in ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']])
        sh = 100*sh/sh.sum()
        for c, v in zip(CATS, sh):
            ax.barh(y, max(v - 0.4, 0), left=left + 0.2, height=0.62, color=CAT_COLOR[c], lw=0)
            if v >= 7:
                ax.text(left + v/2, y, f'{v:.0f}', ha='center', va='center', fontsize=15, color=CAT_TEXT[c])
            left += v
        ni = m.loc[(h, 'new_infections'), 'mean_cond']
        ax.text(102, y, f'{ni/1e3:.0f}K', va='center', fontsize=16, color=INK)
    ax.text(102, n - 0.55, 'New infections\n2020', fontsize=13, color=INK2, va='bottom')
    for end, y in [('H', n - 1), ('E', 0)]:
        r = idn.loc[end]
        ok = int(r.differing) == 0 and bool(r.stored_reproduced)
        ax.text(116, y, ('= HIVsim run alone' if end == 'H' else '= EMOD′ run alone') + ('\n(0 outputs differ)' if ok else '\n(DIFFERS)'),
                va='center', fontsize=15, color=INK, weight='bold')
    ax.set_yticks(range(n)[::-1]); ax.set_yticklabels([s[1] for s in steps], fontsize=17)
    ax.set_xlim(0, 100); ax.set_xticks([0, 50, 100]); ax.set_xticklabels(['0', '50', '100%'])
    ax.grid(False); ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=CAT_COLOR[c]) for c in CATS]
    fig.legend(handles, [CAT_LABEL[c] for c in CATS], loc='upper left', bbox_to_anchor=(0.025, 0.86), ncol=4, fontsize=15, handlelength=1.0)
    mid = tk.set_index(tk.columns[0])
    frame(fig, 'Swapping EMOD′\'s parts into HIVsim lands on EMOD′',
          'One part at a time. 2020 share of new infections by the source\'s status (%), mean of 200 runs per step',
          'Source: analysis 16 (addendum: EMOD′ with Daniel\'s two fixes). Ends: 0 result arrays differ from each model built on its own\n'
          '(seed 1, to 2025). Middle steps take off in 72% and 82% of runs; values are over runs that took off. "Network" includes risk groups.\n'
          'No refit; HIVsim parameters provisional; EMOD′ parameter set 0, 2025 campaign.')
    save(fig, 'fig3_swap_path_hivsim_to_emod')


if __name__ == '__main__':
    fig1a(); fig1b(); fig1c(); fig1d(); fig2(); fig3()

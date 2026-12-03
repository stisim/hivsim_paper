"""
Tables for analysis 27 (run.py tables): outputs/cells.csv (every hybrid × cell, 2020 and 2024), steps.csv (paired Δs
and shares of the gap, all cells and conditioned on take-off), takeoff.csv, d15_by_year.csv, d15.txt, checks.txt and
report.txt
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import sciris as sc
from scipy import stats

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO), str(HERE)]
import run # noqa: E402

OUT = HERE / 'outputs'
YEARS = [2020, 2024]
SHARES = ['undiagnosed', 'diagnosed_naive', 'on_art', 'interrupted']
COUNTS = ['new_infections', 'sexual', 'mtct', 'plhiv']
Q = COUNTS[:3] + SHARES + ['plhiv', 'art_coverage']
TAKEOFF = 0.005 # Prevalence (all ages) at the end of 2020, as analysis 21
PUBLISHED = {'EMOD (published)': [38.5, 3.7, 40.6, 17.1], 'Optima (published)': [45.2, 28.2, 17.6, 9.0], 'our Optima (analysis 19)': [42.3, 40.7, 11.4, 5.7]}
D15_Q = ['pop', 'plhiv', 'diagnosed', 'on_art', 'new_infections', 'sexual', 'hiv_deaths'] + SHARES


def optima_scale():
    """ Optima′'s people per agent (its sim's pop_scale: the 1990 population over the agents) """
    sys.path.insert(0, str(REPO / 'models' / 'optima' / 'v4'))
    import modules as om
    import components as oc
    return om.ref().raw['people'][:, :, 0].sum()/oc.N_AGENTS


def quantities(y, scale):
    """ Per year from common.outputs.yearly() (one run): counts in people; shares in % """
    y = y.set_index('year')
    out = pd.DataFrame(index=y.index)
    out['pop'] = y['pop']*scale
    out['new_infections'] = y.new_infections*scale
    out['sexual'] = y.tx_n*scale
    out['mtct'] = out.new_infections - out.sexual # New infections that aren't sexual transmissions (mother to child; seeds)
    out['undiagnosed'] = 100*y.tx_undiagnosed
    out['diagnosed_naive'] = 100*y.tx_diagnosed_naive
    out['on_art'] = 100*(y.tx_art_lt6m + y.tx_art_supp + y.tx_art_nonsupp)
    out['interrupted'] = 100*y.tx_interrupted
    out['plhiv'] = y.plhiv*scale
    out['diagnosed'] = y.diagnosed*scale
    out['on_art_n'] = y.on_art*scale
    out['hiv_deaths'] = y.hiv_deaths*scale
    out['art_coverage'] = 100*y.art_coverage
    out['prev'] = y.plhiv/y['pop']
    return out


def load(direction):
    """ Every run of a direction, per cell and year: run.config's arms """
    from common import swaps
    cfg = run.config(direction)
    df = swaps.load(cfg)
    if not len(df):
        return pd.DataFrame()
    df['arm'] = run.arm_of(cfg, df)
    scale = 100 if direction != 'optima' else optima_scale()
    rows = []
    for (arm, cell), d in df.groupby(['arm', 'cell']):
        q = quantities(d.drop(columns=['arm', 'cell', 'name', 'hybrid']), scale)
        q['arm'], q['cell'], q['pair'], q['seed'] = arm, cell, d.pair.iloc[0], d.seed.iloc[0]
        rows.append(q.reset_index())
    return pd.concat(rows, ignore_index=True).assign(direction=direction)


def ci(x):
    """ Mean and 95% t interval """
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return np.nan, np.nan, np.nan, len(x)
    m, se = x.mean(), x.std(ddof=1)/np.sqrt(len(x))
    h = stats.t.ppf(0.975, len(x) - 1)*se
    return m, m - h, m + h, len(x)


def welch(a, b):
    """ a − b, its SE, z, two-sided p (Welch), and the ratio of SDs with the F test's p """
    a, b = np.asarray(a, float), np.asarray(b, float)
    va, vb = a.var(ddof=1), b.var(ddof=1)
    se = np.sqrt(va/len(a) + vb/len(b))
    d = a.mean() - b.mean()
    t = d/se if se > 0 else 0.0
    df = (va/len(a) + vb/len(b))**2/((va/len(a))**2/(len(a) - 1) + (vb/len(b))**2/(len(b) - 1)) if se > 0 else 1
    p = 2*stats.t.sf(abs(t), df)
    f = va/vb if vb > 0 else np.nan
    pf = 2*min(stats.f.sf(f, len(a) - 1, len(b) - 1), stats.f.cdf(f, len(a) - 1, len(b) - 1)) if np.isfinite(f) else np.nan
    return d, se, t, p, np.sqrt(f), pf


def fmt(m, lo, hi, q):
    if q in COUNTS:
        return f'{m/1e3:+.1f}k ({lo/1e3:+.1f}, {hi/1e3:+.1f})'
    return f'{m:+.1f} ({lo:+.1f}, {hi:+.1f})'


def level(m, q):
    return f'{m/1e3:.1f}k' if q in COUNTS else f'{m:.1f}'


STEPS = {'C first': ('own', 'C'), 'H first': ('own', 'H'), 'C second': ('H', 'CH'), 'H second': ('C', 'CH'), 'C and H': ('own', 'CH')}


def steps(cells, gap, cond):
    """ Paired Δs per direction, step, year and quantity; the share of the gap; the interaction and Shapley values """
    rows = []
    for (direction, yr), d in cells[cells.year.isin(YEARS)].groupby(['direction', 'year']):
        w = d.pivot_table(index='cell', columns='arm', values=Q + ['took_off'], aggfunc='first')
        keep = w['took_off'].all(axis=1) if cond else pd.Series(True, index=w.index)
        w = w[keep.astype(bool)]
        sign = 1 if direction == 'emod' else -1 # Direction 2 moves Optima′ towards EMOD′: −Δ over the gap (Optima′ − EMOD′)
        for q in Q:
            for name, (a, b) in STEPS.items():
                m, lo, hi, n = ci(w[q][b] - w[q][a])
                g = gap.get((yr, q), np.nan)
                rows.append(dict(direction=direction, year=yr, conditioned=cond, quantity=q, step=name, delta=m, lo=lo, hi=hi, n=n,
                                 share_of_gap=sign*m/g, share_lo=sign*(lo if sign > 0 else hi)/g, share_hi=sign*(hi if sign > 0 else lo)/g))
            inter = w[q]['CH'] - w[q]['C'] - w[q]['H'] + w[q]['own']
            m, lo, hi, n = ci(inter)
            g = gap.get((yr, q), np.nan)
            rows.append(dict(direction=direction, year=yr, conditioned=cond, quantity=q, step='interaction', delta=m, lo=lo, hi=hi, n=n,
                             share_of_gap=sign*m/g, share_lo=sign*(lo if sign > 0 else hi)/g, share_hi=sign*(hi if sign > 0 else lo)/g))
            for s in 'CH':
                o = 'H' if s == 'C' else 'C'
                sh = ((w[q][s] - w[q]['own']) + (w[q]['CH'] - w[q][o]))/2
                m, lo, hi, n = ci(sh)
                rows.append(dict(direction=direction, year=yr, conditioned=cond, quantity=q, step=f'Shapley {s}', delta=m, lo=lo, hi=hi, n=n,
                                 share_of_gap=sign*m/g, share_lo=sign*(lo if sign > 0 else hi)/g, share_hi=sign*(hi if sign > 0 else lo)/g))
    return pd.DataFrame(rows)


def d15(em):
    """ EMOD′ (one stream per module) against EMOD′ on the shared stream: Welch per year 2000-2024, and paired by cell in 2020 and 2024 """
    sh = load('d15')
    if not len(sh):
        return ['D15: no runs of the shared-stream arm yet'], None
    own = em[em.arm == 'own']
    years = list(range(2000, 2025))
    lines = [f'D15: EMOD′ with one stream per HIV module (default, {own.cell.nunique()} cells) against one shared stream ({sh.cell.nunique()} cells), the same cells; years {years[0]}-{years[-1]}', '',
             'Per output: mean over years of (separate mean / shared mean − 1) in % (shares: difference in points), its largest |value|, mean z (Welch),',
             'years with p < 0.05 (of 25; about 1.25 expected by chance) and the smallest p; SD ratio (separate/shared), mean over years, and years with F-test p < 0.05; mean SE in %', '',
             f'{"output":16s}{"mean Δ":>9s}{"max |Δ|":>9s}{"mean z":>8s}{"z>0":>6s}{"p<.05":>7s}{"min p":>8s}{"SD ratio":>9s}{"F p<.05":>8s}{"SE %":>7s}']
    rows = []
    for q in D15_Q:
        A = own.pivot(index='cell', columns='year', values=q)[years].to_numpy()
        B = sh.pivot(index='cell', columns='year', values=q)[years].to_numpy()
        st = np.array([welch(A[:, i], B[:, i]) for i in range(len(years))])
        share = q in SHARES
        rel = st[:, 0] if share else 100*st[:, 0]/B.mean(0)
        se = st[:, 1] if share else 100*st[:, 1]/B.mean(0)
        for i, y in enumerate(years):
            rows.append(dict(output=q, year=y, separate=A[:, i].mean(), shared=B[:, i].mean(), diff=st[i, 0], rel=rel[i], z=st[i, 2], p=st[i, 3], sd_ratio=st[i, 4], p_sd=st[i, 5]))
        lines.append(f'{q:16s}{rel.mean():9.2f}{np.abs(rel).max():9.2f}{st[:, 2].mean():8.2f}{(st[:, 2] > 0).sum():6d}{(st[:, 3] < 0.05).sum():4d}/{len(years):<2d}{st[:, 3].min():8.3f}{np.nanmean(st[:, 4]):9.2f}{(st[:, 5] < 0.05).sum():5d}/{len(years):<2d}{se.mean():7.2f}')
    lines += ['', 'Paired by cell (separate − shared), mean and 95% interval:']
    for yr in YEARS:
        a = own[own.year == yr].set_index('cell')
        b = sh[sh.year == yr].set_index('cell').reindex(a.index)
        lines.append(f'  {yr}: ' + '; '.join(f'{q} {fmt(*ci(a[q] - b[q])[:3], q)}' for q in ['new_infections', 'sexual', 'plhiv'] + SHARES))
        lines.append(f'        means, separate / shared: ' + '; '.join(f'{q} {level(a[q].mean(), q)} / {level(b[q].mean(), q)}' for q in ['new_infections', 'sexual', 'plhiv'] + SHARES))
    return lines, pd.DataFrame(rows)


def checks(em, op):
    """ Direction 1's own and C arms against analysis 24's stored cells; direction 2's own against analysis 26's modules """
    lines = []
    a24 = REPO / 'analyses' / '24_cascade_swap' / 'outputs' / 'emod_cells.csv'
    if a24.exists() and len(em):
        old = pd.read_csv(a24)
        sh = load('d15')
        for arm, old_arm, new in (('own', 'own', sh), ('own', 'own', em[em.arm == 'own']), ('C', 'optima', em[em.arm == 'C'])):
            lab = 'shared stream (d15)' if new is sh else f'this analysis, {arm}'
            if not len(new):
                continue
            for yr in YEARS:
                n = new[new.year == yr].set_index('cell')
                o = old[(old.year == yr) & (old.arm == old_arm)].set_index('cell').reindex(n.index)
                same = sum(np.allclose(n.loc[c, ['new_infections', 'sexual', 'plhiv']].to_numpy(float), o.loc[c, ['new_infections', 'sexual', 'plhiv']].to_numpy(float)) for c in n.index)
                parts = []
                for q in ['new_infections', 'sexual', 'plhiv'] + SHARES:
                    d, se, z, p, _, _ = welch(n[q], o[q])
                    parts.append(f'{q} {level(n[q].mean(), q)} vs {level(o[q].mean(), q)} (z {z:+.1f})')
                lines.append(f'Analysis 24 {old_arm} arm vs {lab}, {yr}: {same}/{len(n)} cells equal; ' + '; '.join(parts))
    runs = sorted((REPO / 'analyses' / '26_optima_modules' / 'outputs' / 'runs').glob('modules_100000_*.obj'))
    if not runs: # The repo's main checkout keeps them (not committed)
        runs = sorted(Path('/home/robyn/hivsim_paper/analyses/26_optima_modules/outputs/runs').glob('modules_100000_*.obj'))
    if runs and len(op):
        own = op[op.arm == 'own']
        old = {int(f.stem.split('_')[-1]): sc.load(f).yearly for f in runs}
        same, n = 0, 0
        for seed in sorted(set(own.seed) & set(old)):
            a = own[own.seed == seed].set_index('year')
            b = old[seed]
            yrs = [y for y in range(1990, 2021) if y in b.index]
            n += 1
            same += np.allclose(a.loc[yrs, ['plhiv', 'new_infections', 'sexual']].to_numpy(float), b.loc[yrs, ['plhiv', 'new_infections', 'sexual']].to_numpy(float), rtol=1e-9)
        lines.append(f'Optima′ own (this analysis) against analysis 26\'s modules, seeds in both ({n}), 1990-2020, PLHIV, new infections, sexual: {same}/{n} identical')
        for yr in [2020]:
            A = own[own.year == yr]
            B = np.array([old[s].loc[yr, ['new_infections', 'sexual', 'plhiv']].to_numpy(float) for s in old])
            lines.append(f'  2020 means: new infections {A.new_infections.mean()/1e3:.1f}k vs {B[:, 0].mean()/1e3:.1f}k; sexual {A.sexual.mean()/1e3:.1f}k vs {B[:, 1].mean()/1e3:.1f}k; PLHIV {A.plhiv.mean()/1e3:.1f}k vs {B[:, 2].mean()/1e3:.1f}k ({len(A)} cells vs {len(B)} seeds)')
    return lines


def main():
    OUT.mkdir(exist_ok=True)
    em, op = load('emod'), load('optima')
    cells = pd.concat([x for x in (em, op) if len(x)], ignore_index=True)
    took = cells[cells.year == 2020].set_index(['direction', 'arm', 'cell']).prev.ge(TAKEOFF).rename('took_off')
    cells = cells.join(took, on=['direction', 'arm', 'cell'])
    cells[cells.year.isin(YEARS)].to_csv(OUT / 'cells.csv', index=False)
    tk = took.groupby(['direction', 'arm']).agg(['sum', 'size']).reset_index()
    tk.to_csv(OUT / 'takeoff.csv', index=False)

    # Ends and the gap: Optima′ − EMOD′ (own arms, means over cells)
    lines = ['Analysis 27: the H step between EMOD′ and Optima′ (modules), both ways, with the C step (as analysis 24) and C+H', '']
    gap, ends = {}, []
    for yr in YEARS:
        e = cells[(cells.direction == 'emod') & (cells.arm == 'own') & (cells.year == yr)]
        o = cells[(cells.direction == 'optima') & (cells.arm == 'own') & (cells.year == yr)]
        for q in Q:
            gap[(yr, q)] = o[q].mean() - e[q].mean()
            ends.append(dict(year=yr, quantity=q, emod=e[q].mean(), optima=o[q].mean(), gap=gap[(yr, q)]))
        lines.append(f'{yr}, ends (own arms, means over {len(e)} and {len(o)} cells): ' + '; '.join(f'{q} EMOD′ {level(e[q].mean(), q)}, Optima′ {level(o[q].mean(), q)}' for q in Q))
    pd.DataFrame(ends).to_csv(OUT / 'ends.csv', index=False)
    lines += ['Published 2020 shares (undiagnosed / diagnosed never treated / on ART / interrupted): ' + '; '.join(f'{k} {" / ".join(map(str, v))}' for k, v in PUBLISHED.items()), '']
    lines += ['Take-off (prevalence ≥ 0.5% at the end of 2020), cells per hybrid:'] + [f'  {r.direction:7s}{r.arm:5s}{r["sum"]}/{r["size"]}' for _, r in tk.iterrows()] + ['']

    st = pd.concat([steps(cells, gap, cond) for cond in (False, True)], ignore_index=True)
    st.to_csv(OUT / 'steps.csv', index=False)
    labels = dict(emod='Direction 1: Optima′\'s C and H into EMOD′', optima='Direction 2: EMOD′\'s C and H into Optima′ (modules)')
    for cond in (False, True):
        for yr in YEARS:
            for direction in ('emod', 'optima'):
                d = st[(st.direction == direction) & (st.year == yr) & (st.conditioned == cond)]
                if not len(d):
                    continue
                lines.append(f'{labels[direction]}, {yr}, {"cells where all four took off" if cond else "all cells"} (n = {int(d.n.max())}): paired Δ (95% CI); share of the gap')
                lines.append(f'  {"step":14s}' + ''.join(f'{q:>34s}' for q in Q))
                for s in list(STEPS) + ['interaction', 'Shapley C', 'Shapley H']:
                    r = d[d.step == s].set_index('quantity')
                    lines.append(f'  {s:14s}' + ''.join(f'{fmt(r.delta[q], r.lo[q], r.hi[q], q):>34s}' for q in Q))
                    lines.append(f'  {"":14s}' + ''.join(f'{r.share_of_gap[q]:>34.2f}' for q in Q))
                lines.append('')
    lines.append('Gap (Optima′ − EMOD′): ' + '; '.join(f'{yr} ' + ', '.join(f'{q} {level(gap[(yr, q)], q)}' for q in Q) for yr in YEARS))
    lines.append('')

    dl, by = d15(em)
    if by is not None:
        by.to_csv(OUT / 'd15_by_year.csv', index=False)
    (OUT / 'd15.txt').write_text('\n'.join(dl) + '\n')
    ck = checks(em, op)
    (OUT / 'checks.txt').write_text('\n'.join(ck) + '\n')
    lines += dl + [''] + ck
    (OUT / 'report.txt').write_text('\n'.join(lines) + '\n')
    for yr in YEARS:
        figure(yr)
    print('\n'.join(lines))


def figure(year=2020):
    """ outputs/steps_<year>.png: each step's paired Δ (95% CI) in each direction, for new infections and the four shares """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    st = pd.read_csv(OUT / 'steps.csv')
    st = st[(st.year == year) & ~st.conditioned]
    qs = ['new_infections'] + SHARES
    names = ['C first', 'H first', 'C second', 'H second', 'C and H']
    fig, axes = plt.subplots(1, len(qs), figsize=(17, 4), sharey=True)
    for ax, q in zip(axes, qs):
        for k, (d, col, lab) in enumerate((('emod', '#1f5fa8', 'into EMOD′'), ('optima', '#c0611a', 'into Optima′'))):
            r = st[(st.direction == d) & (st.quantity == q)].set_index('step').loc[names]
            u = 1e3 if q == 'new_infections' else 1
            y = np.arange(len(names)) + (k - 0.5)*0.3
            ax.errorbar(r.delta/u, y, xerr=[(r.delta - r.lo)/u, (r.hi - r.delta)/u], fmt='o', color=col, label=lab, ms=4)
        ax.axvline(0, color='0.6', lw=0.8)
        ax.set_title('New infections (thousands)' if q == 'new_infections' else q.replace('_', ' ') + ' (points)', fontsize=10)
    axes[0].set_yticks(range(len(names)), names)
    axes[0].invert_yaxis()
    axes[-1].legend(fontsize=8)
    fig.suptitle(f'Analysis 27, {year}: paired Δ (95% CI over 48 cells) of each step, in each direction')
    fig.tight_layout()
    fig.savefig(OUT / f'steps_{year}.png', dpi=120)


if __name__ == '__main__':
    main()

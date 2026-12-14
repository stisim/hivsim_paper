"""
Analysis 43: why Synthesis′ (first draft) differs from published Synthesis for Malawi. See README.md.

    python run.py exp [--workers 16]      # experiments (a)-(e) on the 18 accepted draws of first_run.md, seeds 1-20
    python run.py rej [--workers 16]      # the 200-draw rejection, seeds 1-3, under each reading of SAS 3321-3323
    python run.py analyse                 # outputs/*.csv tables from outputs/runs_*.csv.gz

Each run is reduced to one row (`summarise`): windows passed, national 2016/2020/2024 numbers, Figure 3A shares,
deaths by status, and the source mix by route and VL band. Nothing per-step is kept.
"""
import sys
import argparse
from pathlib import Path
from multiprocessing import Pool
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parent
repo = here.parents[1]
SYNTH = repo / 'models' / 'synthesis' / 'v4'
sys.path.insert(0, str(SYNTH))
OUT = here / 'outputs'

ACCEPTED = [3, 26, 48, 71, 72, 79, 84, 90, 106, 110, 135, 145, 148, 149, 157, 158, 173, 179] # first_run.md's 18 of 200 (seed 1)
NATIONAL_15PLUS = 20_400_000*0.581 # Synthesis's scaling (create_wide_file_malawi_27Feb25.sas 585): × this / modelled 15+ in 2022.5
YEARS = [2016, 2020, 2024]
PUBLISHED = dict(infections_2024=22689, deaths_2024=5600, # deaths: read off PLoS Med 2026 Fig 2 (2024-25); shares: 2025
                 fig3a_2024=dict(undiagnosed=67.6, diagnosed_never_treated=4.3, on_art=17.0, interrupted_art=11.2),
                 fig3a_2020=dict(undiagnosed=64.9, diagnosed_never_treated=4.8, on_art=22.9, interrupted_art=7.4),
                 deaths_share=dict(undiagnosed=7.8, diagnosed_never_treated=1.5, on_art=59.1, interrupted_art=31.6))

# Experiments: name -> (make_sim keywords). Each is one change from `base` (Synthesis′ as in first_run.md)
EXPERIMENTS = {
    'base': dict(),
    'a_traced': dict(mode='traced'), # (a) sources traced to agents (cap: Synthesis's capped Poisson)
    'a_traced_current': dict(mode='traced', pars=dict(pool_newp='current')), # (a) diagnostic: partners weighted by this quarter's newp
    'b_ep_not_primary': dict(pars=dict(ep_primary=False)), # (b) long-term partner infected this quarter at the chronic rate
    'c_ych2_one': dict(pars=dict(ych2_risk_beh_newp=1.0)), # (c) no post-2018 trend (not a reading; first_run.md's check)
    'c_quarter': dict(pars=dict(ych_reading='quarter')), # (c) SAS 3321-3323 executed: per-person, per-quarter redraws
    'd_pcp': dict(pars=dict(pcp_p_on_art=True)), # (d) co-trimoxazole for everyone on ART (×0.8 death, ×0.8 ADC)
    'd_adh2nd_missing': dict(pars=dict(sas_missing_adh_sec_line=True)), # (d) altered_adh_sec_line missing, as the SAS reads
    'e_n400k': dict(n=400_000), # (e) 4× the cohort: 4× the seeds
}
REJECTION = {
    'run': dict(),
    'quarter': dict(pars=dict(ych_reading='quarter')),
    'ych2_one': dict(pars=dict(ych2_risk_beh_newp=1.0)),
}


def summarise(sim, draw, seed, exp):
    """ One row per run """
    import synth_outputs as so
    d = sim.analyzers.synth_outputs.df()
    log = sim.diseases.synth_t.log()
    row = dict(exp=exp, draw=draw, seed=seed, **so.passes(d))
    a = so.annual(d)
    s15 = float(d.loc[np.isclose(d.year, 2022.5), 'alive15'].iloc[0])
    sf = NATIONAL_15PLUS/s15
    row['sf'] = sf
    dcols = [c for c in d if c.startswith('hiv_deaths_')]
    d['cal'] = np.floor(d.year + 1e-9).astype(int)
    dd = d.groupby('cal')[dcols].sum()
    for y in YEARS:
        r = a.loc[y]
        row.update({f'prev1549_{y}': r.prevalence1549, f'inc1549_{y}': r.incidence1549, f'plhiv_{y}': r.hiv15*sf,
                    f'p_diag_{y}': r.p_diag, f'p_onart_{y}': r.p_onart, f'p_vs_onart_{y}': r.p_vs_onart,
                    f'infections_{y}': r.new_infections*sf, f'deaths_{y}': r.hiv_deaths*sf})
        row.update({f'{c}_{y}': dd.loc[y, c]*sf for c in dcols})
    row['p_vl1000_2020'] = float(d.loc[np.isclose(d.year, 2020), 'p_vl1000'].iloc[0])
    row['prev1549_1998'] = float(d.loc[np.isclose(d.year, 1998.5), 'prevalence1549'].iloc[0])
    # Sources
    log['cal'] = np.floor(log.year + 1e-9).astype(int)
    row['n_seeded'] = int((log.route == 2).sum())
    for y in (2020, 2024):
        g = log[(log.cal == y) & (log.category >= 0)]
        for i, c in enumerate(so.CATEGORY_NAMES):
            row[f'src_{c}_{y}'] = (g.category == i).mean()*100 if len(g) else np.nan
    g = log[(log.cal >= 2020) & (log.cal <= 2024) & (log.route < 2)]
    row['tx_2020_24'] = len(g)
    row['tx_newp_2020_24'] = int((g.route == 0).sum())
    row['primary_share_2020_24'] = (g.vl_source == 6).mean()*100 if len(g) else np.nan
    row['primary_share_newp_2020_24'] = (g[g.route == 0].vl_source == 6).mean()*100 if (g.route == 0).any() else np.nan
    row['primary_share_ep_2020_24'] = (g[g.route == 1].vl_source == 6).mean()*100 if (g.route == 1).any() else np.nan
    # Implied acute:chronic ratio, 2020-24: transmissions per person-quarter from primary sources (person-quarters =
    # infections of the quarter before, each person is primary for one quarter) against those from untreated chronic
    # sources (person-quarters = people with HIV 15+ not on ART, less the primary ones); route 0 and 1 together
    w = d[(d.cal >= 2020) & (d.cal <= 2024)]
    w0 = d[(d.year >= 2019.75 - 1e-9) & (d.year <= 2024.5 + 1e-9)]
    pq_prim = w0.new_infections.sum()
    pq_chron = (w.hiv15 - w.onart).sum() - pq_prim
    tx_prim = (g.vl_source == 6).sum()
    tx_chron = (g.category.isin([0, 1, 3]) & (g.vl_source.between(2, 5))).sum()
    row['acute_chronic_ratio'] = (tx_prim/pq_prim)/(tx_chron/pq_chron) if pq_prim and tx_chron else np.nan
    row['tx_per_primary_pq'] = tx_prim/pq_prim if pq_prim else np.nan
    row['tx_per_chronic_untreated_pq'] = tx_chron/pq_chron if pq_chron else np.nan
    return row


def one(job):
    exp, kw, draw, seed = job
    import components
    sim = components.make_sim(seed=seed, par_seed=draw, verbose=0, **kw)
    sim.run()
    return summarise(sim, draw, seed, exp)


def make_diag():
    """ An analyzer (draws nothing), 2020-24, two diagnostics:
    - partner weights: the newp-weighted share of the pool with HIV held by primary sources (infected the quarter
      before), with Synthesis's weights (their newp of the quarter they were infected, the t_ totals) and with this
      quarter's newp (what they actually have when transmitting);
    - HIV deaths and person-quarters on ART, by VL ≥ 1000 and CD4 < 200 (status before this quarter's deaths) """
    import starsim as ss

    class Diag(ss.Analyzer):
        def init_post(self):
            super().init_post()
            self.acc = {}
            return

        def add(self, k, v):
            self.acc[k] = self.acc.get(k, 0.0) + float(v)

        def step(self):
            y = self.t.now('year')
            if not (2020 <= y < 2025):
                return
            ppl, hiv, net = self.sim.people, self.sim.diseases.hiv, self.sim.networks.synth_partners
            au = ppl.auids
            age = ppl.age.raw[au]
            a = au[(age >= 15) & (age < 65)]
            inf = np.asarray(hiv.infected.raw[a], bool)
            ti = hiv.ti_infected.raw[a]
            prim = inf & (ti == self.ti - 1) # Primary sources this quarter
            old = inf & (ti < self.ti - 1)
            cur, lag = net.newp.raw[a], net.newp_tm1.raw[a]
            self.add('w_prim_lag', lag[prim].sum()); self.add('w_prim_cur', cur[prim].sum())
            self.add('w_chron_lag', lag[old].sum()); self.add('w_chron_cur', cur[old].sum())
            self.add('n_prim', prim.sum())
            # Deaths on ART this quarter (dead_uids: H's deaths, status saved before on_death)
            d = np.asarray(hiv.dead_uids, int)
            don = np.asarray(hiv.dead_onart, bool)
            d = d[don]
            fail_d, low_d = hiv.vl.raw[d] >= 3, hiv.cd4.raw[d] < 200
            for f in (0, 1):
                for l in (0, 1):
                    self.add(f'deaths_vl{f}_cd4lt200_{l}', ((fail_d == f) & (low_d == l)).sum())
            on = au[np.asarray(hiv.onart.raw[au], bool)]
            fail, low = hiv.vl.raw[on] >= 3, hiv.cd4.raw[on] < 200
            for f in (0, 1):
                for l in (0, 1):
                    self.add(f'pq_vl{f}_cd4lt200_{l}', ((fail == f) & (low == l)).sum())
            return
    return Diag(name='diag')


def one_diag(job):
    exp, kw, draw, seed = job
    import components
    sim = components.make_sim(seed=seed, par_seed=draw, verbose=0, analyzers=[make_diag()], **kw)
    sim.run()
    return dict(exp=exp, draw=draw, seed=seed, **sim.analyzers.diag.acc)


def run_jobs(jobs, out, workers, fn=None):
    rows = []
    with Pool(workers, maxtasksperchild=20) as pool:
        for i, r in enumerate(pool.imap_unordered(fn or one, jobs, chunksize=2)):
            rows.append(r)
            if (i + 1) % 100 == 0:
                print(f'{out.name}: {i + 1}/{len(jobs)}', flush=True)
    df = pd.DataFrame(rows).sort_values(['exp', 'draw', 'seed'])
    df.to_csv(out, index=False)
    return df


def med(x):
    return float(np.nanmedian(x)) if len(x) else np.nan


def table(df, keep=None):
    """ Per experiment: pass rate, and medians (all runs, and runs passing all windows) of the key numbers """
    keys = ['infections_2020', 'infections_2024', 'deaths_2024', 'plhiv_2024', 'p_onart_2024', 'p_vs_onart_2024',
            'src_undiagnosed_2024', 'src_diagnosed_never_treated_2024', 'src_on_art_2024', 'src_interrupted_art_2024',
            'primary_share_2020_24', 'primary_share_newp_2020_24', 'primary_share_ep_2020_24', 'acute_chronic_ratio',
            'hiv_deaths_on_art_2024', 'hiv_deaths_interrupted_art_2024', 'n_seeded']
    rows = []
    for exp, g in df.groupby('exp', sort=False):
        for subset, h in (('all', g), ('passing', g[g['all']])):
            r = dict(exp=exp, subset=subset, runs=len(h), pass_rate=g['all'].mean()*100)
            for k in keys:
                r[k] = med(h[k])
            r['infections_2024_p10'] = float(np.nanpercentile(h.infections_2024, 10)) if len(h) else np.nan
            r['infections_2024_p90'] = float(np.nanpercentile(h.infections_2024, 90)) if len(h) else np.nan
            r['infections_2024_cv'] = float(h.infections_2024.std()/h.infections_2024.mean()) if len(h) > 1 else np.nan
            rows.append(r)
    return pd.DataFrame(rows)


def analyse():
    out = {}
    f = OUT / 'runs_exp.csv.gz'
    if f.exists():
        df = pd.read_csv(f)
        order = list(EXPERIMENTS)
        df['exp'] = pd.Categorical(df.exp, order)
        t = table(df.sort_values('exp'))
        t.round(2).to_csv(OUT / 'experiments.csv', index=False)
        out['exp'] = t
        # Paired effects (same draw and seed) against base, all runs
        b = df[df.exp == 'base'].set_index(['draw', 'seed'])
        rows = []
        for exp in order[1:]:
            e = df[df.exp == exp].set_index(['draw', 'seed'])
            j = e.join(b.add_suffix('_b'), how='inner')
            if not len(j):
                continue
            r = dict(exp=exp, pairs=len(j))
            for k in ['infections_2024', 'deaths_2024', 'primary_share_2020_24', 'src_undiagnosed_2024', 'src_on_art_2024',
                      'src_interrupted_art_2024', 'hiv_deaths_on_art_2024']:
                r[f'{k}_ratio_of_means'] = j[k].mean()/j[f'{k}_b'].mean() if 'share' not in k and 'src' not in k else np.nan
                r[f'{k}_mean_diff'] = (j[k] - j[f'{k}_b']).mean()
            rows.append(r)
        pd.DataFrame(rows).round(3).to_csv(OUT / 'paired_effects.csv', index=False)
        # (e) seeding: spread of 2024 infections across seeds within a draw, by cohort size
        rows = []
        for exp in ('base', 'e_n400k'):
            g = df[df.exp == exp]
            if not len(g):
                continue
            cv = g.groupby('draw').infections_2024.agg(lambda x: x.std()/x.mean())
            rows.append(dict(exp=exp, seeds_per_draw=g.groupby('draw').size().median(), n_seeded_median=g.n_seeded.median(),
                             within_draw_cv_2024_median=cv.median(), infections_2024_mean=g.infections_2024.mean(),
                             prev1549_1998_mean=g.prev1549_1998.mean(), pass_rate=g['all'].mean()*100,
                             extinct_share=(g.infections_2024 == 0).mean()*100))
        pd.DataFrame(rows).round(3).to_csv(OUT / 'seeding.csv', index=False)
    f = OUT / 'runs_diag.csv.gz'
    if f.exists():
        df = pd.read_csv(f)
        s = df.drop(columns=['draw', 'seed']).groupby('exp', sort=False).sum()
        r = pd.DataFrame(index=s.index)
        r['primary_weight_share_lagged'] = s.w_prim_lag/(s.w_prim_lag + s.w_chron_lag)*100
        r['primary_weight_share_current'] = s.w_prim_cur/(s.w_prim_cur + s.w_chron_cur)*100
        r['primary_newp_lagged_per_person'] = s.w_prim_lag/s.n_prim
        r['primary_newp_current_per_person'] = s.w_prim_cur/s.n_prim
        pq = s[[c for c in s if c.startswith('pq_')]].sum(axis=1)
        dth = s[[c for c in s if c.startswith('deaths_vl')]].sum(axis=1)
        r['deaths_on_art_per_100py'] = dth/(pq/4)*100
        for f_ in (0, 1):
            for l in (0, 1):
                k = f'vl{f_}_cd4lt200_{l}'
                lab = f"{'vl_ge1000' if f_ else 'vl_lt1000'}_{'cd4_lt200' if l else 'cd4_ge200'}"
                r[f'share_on_art_{lab}'] = s[f'pq_{k}']/pq*100
                r[f'share_deaths_on_art_{lab}'] = s[f'deaths_{k}']/dth*100
                r[f'death_rate_per_100py_{lab}'] = s[f'deaths_{k}']/(s[f'pq_{k}']/4)*100
        r.round(3).to_csv(OUT / 'diag.csv')
    f = OUT / 'runs_rej.csv.gz'
    if f.exists():
        df = pd.read_csv(f)
        df['exp'] = pd.Categorical(df.exp, list(REJECTION))
        t = table(df.sort_values('exp'))
        t.round(2).to_csv(OUT / 'rejection.csv', index=False)
        out['rej'] = t
        # Each window's pass rate
        w = [c for c in df if '@' in c]
        df.groupby('exp', observed=True)[w + ['all']].mean().mul(100).round(1).to_csv(OUT / 'rejection_windows.csv')
        # Accepted runs against published, per reading (medians; shares as medians of accepted runs)
        rows = []
        for exp, g in df[df['all']].groupby('exp', observed=True):
            r = dict(reading=exp, accepted=len(g), of=int((df.exp == exp).sum()))
            for y in (2020, 2024):
                r[f'infections_{y}'] = med(g[f'infections_{y}'])
                r[f'infections_{y}_p10'] = float(np.percentile(g[f'infections_{y}'], 10))
                r[f'infections_{y}_p90'] = float(np.percentile(g[f'infections_{y}'], 90))
                for c in PUBLISHED['fig3a_2024']:
                    r[f'src_{c}_{y}'] = med(g[f'src_{c}_{y}'])
            r['deaths_2024'] = med(g.deaths_2024)
            tot = g[[f'hiv_deaths_{c}_2024' for c in PUBLISHED['deaths_share']]].sum(axis=1).sum()
            for c in PUBLISHED['deaths_share']: # Pooled over the accepted runs (single runs have few deaths)
                r[f'deaths_share_{c}_2024'] = g[f'hiv_deaths_{c}_2024'].sum()/tot*100
            for k in ('prev1549_2016', 'plhiv_2024', 'p_diag_2024', 'p_onart_2024', 'p_vs_onart_2024', 'primary_share_2020_24'):
                r[k] = med(g[k])
            rows.append(r)
        pub = dict(reading='published', infections_2024=PUBLISHED['infections_2024'], deaths_2024=PUBLISHED['deaths_2024'],
                   **{f'src_{c}_2024': v for c, v in PUBLISHED['fig3a_2024'].items()},
                   **{f'src_{c}_2020': v for c, v in PUBLISHED['fig3a_2020'].items()},
                   **{f'deaths_share_{c}_2024': v for c, v in PUBLISHED['deaths_share'].items()})
        rows.append(pub)
        pd.DataFrame(rows).round(1).to_csv(OUT / 'accepted_vs_published.csv', index=False)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('what', choices=['exp', 'rej', 'diag', 'analyse'])
    ap.add_argument('--workers', type=int, default=16)
    ap.add_argument('--seeds', type=int, default=None)
    ap.add_argument('--only', default=None, help='comma-separated experiment names')
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    if a.what == 'exp':
        names = a.only.split(',') if a.only else list(EXPERIMENTS)
        jobs = []
        for name in names:
            kw = EXPERIMENTS[name]
            seeds = a.seeds or (10 if kw.get('n', 0) > 100_000 else 20)
            jobs += [(name, kw, d, s) for d in ACCEPTED for s in range(1, seeds + 1)]
        jobs.sort(key=lambda j: -j[1].get('n', 0)) # The slow ones first
        run_jobs(jobs, OUT / ('runs_exp.csv.gz' if not a.only else f'runs_exp_{a.only.replace(",", "_")}.csv.gz'), a.workers)
    elif a.what == 'diag':
        seeds = a.seeds or 5
        names = a.only.split(',') if a.only else ['base', 'a_traced', 'd_pcp', 'd_adh2nd_missing']
        jobs = [(name, EXPERIMENTS[name], d, s) for name in names for d in ACCEPTED for s in range(1, seeds + 1)]
        run_jobs(jobs, OUT / 'runs_diag.csv.gz', a.workers, fn=one_diag)
    elif a.what == 'rej':
        seeds = a.seeds or 3
        jobs = [(name, kw, d, s) for name, kw in REJECTION.items() for d in range(200) for s in range(1, seeds + 1)]
        run_jobs(jobs, OUT / 'runs_rej.csv.gz', a.workers)
    analyse()


if __name__ == '__main__':
    main()

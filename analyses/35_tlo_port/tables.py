"""
Analysis 35: tables from the runs of run.py (outputs/runs/*.pkl) -> outputs/yearly_<config>.csv, outputs/report.txt

Counts are scaled to Malawi by TLO's own scaling factor (Malawi's 2010 population over the agents at the start).
"""
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).parent
RUNS = HERE / 'outputs' / 'runs'
STATUS = ['undiagnosed', 'diagnosed_never_art', 'on_art_supp', 'on_art_unsupp', 'interrupted']
DAYS = 365.25
START = 2010


def year_of(days):
    return (START + np.floor(np.asarray(days) / DAYS)).astype(int) # Approximate (days from 1 Jan 2010)


def one(o):
    sf = o['scaling_factor']
    s = o['snaps'].set_index('year')
    years = list(range(2010, o['end']))
    out = pd.DataFrame(index=pd.Index(years, name='year'))
    out['pop'] = s['pop'].reindex(years) * sf
    out['plhiv'] = s['plhiv'].reindex(years) * sf
    out['prev_1549'] = (s['plhiv_1549'] / s['pop_1549']).reindex(years)
    on = s['plhiv_on_art_supp'] + s['plhiv_on_art_unsupp']
    out['on_art'] = on.reindex(years) * sf
    out['art_cov'] = (on / s['plhiv']).reindex(years)
    out['vs_on_art'] = (s['plhiv_on_art_supp'] / on).reindex(years)
    out['dx'] = (1 - s['plhiv_undiagnosed'] / s['plhiv']).reindex(years)
    inf = o['infections']
    inf = inf[inf.day >= 0]
    y = year_of(inf.day)
    age = (inf.day - inf.dob) / DAYS
    out['new_inf'] = pd.Series(y).value_counts().reindex(years, fill_value=0).values * sf
    a1549 = ((age >= 15) & (age < 50)).values
    out['new_inf_1549'] = pd.Series(y[a1549]).value_counts().reindex(years, fill_value=0).values * sf
    out['inc_1549_per1000'] = out['new_inf_1549'] / (s['pop_1549'].reindex(years) * sf) * 1000
    d = o['deaths'].copy()
    d['year'] = pd.to_datetime(d.date).dt.year
    aids = d[d.label == 'AIDS']
    out['hiv_deaths'] = aids.groupby('year').size().reindex(years, fill_value=0) * sf
    out['hiv_deaths_15plus'] = aids[aids.age >= 15].groupby('year').size().reindex(years, fill_value=0) * sf
    out['hiv_deaths_tb'] = aids[aids.cause == 'AIDS_TB'].groupby('year').size().reindex(years, fill_value=0) * sf
    a15 = aids[aids.age >= 15]
    for st in STATUS:
        out[f'deaths15_{st}'] = a15[a15.status == st].groupby('year').size().reindex(years, fill_value=0) * sf
        out[f'deaths15_tb_{st}'] = a15[(a15.status == st) & (a15.cause == 'AIDS_TB')].groupby('year').size().reindex(years, fill_value=0) * sf
    days = (pd.to_datetime(a15.date) - pd.Timestamp(START, 1, 1)).dt.days
    recent = a15.status.str.startswith('on_art') & (days - a15.date_treated < 183)
    out['deaths15_on_art_under6m'] = a15[recent].groupby('year').size().reindex(years, fill_value=0) * sf
    # Sources: each year's poll, infectious adults by status; infections of each sex attributed in proportion
    p = o['polls'].set_index('year')
    for st in STATUS:
        share_m = p[f'src_m_{st}'] / p[[f'src_m_{s}' for s in STATUS]].sum(axis=1) # Sources of women's infections
        share_f = p[f'src_f_{st}'] / p[[f'src_f_{s}' for s in STATUS]].sum(axis=1)
        out[f'src_{st}'] = (share_m * p.scheduled_inf_f + share_f * p.scheduled_inf_m).reindex(years) * sf
    return out


def main():
    runs = {}
    for f in sorted(RUNS.glob('*_n*_s*.pkl')):
        o = pickle.load(open(f, 'rb'))
        runs.setdefault(o['config'], []).append(one(o))
    lines = []
    for config, tabs in runs.items():
        mean = sum(tabs) / len(tabs)
        mean.to_csv(HERE / 'outputs' / f'yearly_{config}.csv', float_format='%.4g')
        lines.append(f'== {config}: {len(tabs)} runs (mean)')
        cols = ['pop', 'plhiv', 'prev_1549', 'inc_1549_per1000', 'new_inf', 'on_art', 'art_cov', 'vs_on_art', 'dx', 'hiv_deaths', 'hiv_deaths_15plus', 'hiv_deaths_tb']
        lines.append(mean[cols].to_string(float_format=lambda x: f'{x:,.3f}' if abs(x) < 10 else f'{x:,.0f}'))
        dcols = [f'deaths15_{s}' for s in STATUS]
        sh = mean[dcols].div(mean[dcols].sum(axis=1), axis=0)
        sh.columns = STATUS
        lines.append('Share of HIV deaths (15+) by status at death')
        lines.append(sh.loc[[2010, 2015, 2020, 2024, 2025]].to_string(float_format=lambda x: f'{x:.3f}'))
        y = 2025 if 2025 in mean.index else mean.index[-1]
        lines.append(f'HIV deaths 15+ in {y} by status: all, of which AIDS-TB; on ART < 6 months since (re)start')
        lines.append(pd.DataFrame({'all': [mean.loc[y, f'deaths15_{s}'] for s in STATUS], 'aids_tb': [mean.loc[y, f'deaths15_tb_{s}'] for s in STATUS]}, index=STATUS).to_string(float_format=lambda x: f'{x:,.0f}'))
        lines.append(f'on ART < 6 months: {mean.loc[y, "deaths15_on_art_under6m"]:,.0f}')
        scols = [f'src_{s}' for s in STATUS]
        ss_ = mean[scols].div(mean[scols].sum(axis=1), axis=0)
        ss_.columns = STATUS
        lines.append('Share of new infections by source status (proportional attribution at each poll)')
        lines.append(ss_.loc[[2010, 2015, 2020, 2024, 2025]].to_string(float_format=lambda x: f'{x:.3f}'))
        if len(tabs) > 1:
            sd = pd.concat([t[['hiv_deaths', 'hiv_deaths_15plus', 'new_inf']] for t in tabs], keys=range(len(tabs))).groupby(level=1).std()
            lines.append('Run-to-run SD')
            lines.append(sd.loc[[2015, 2020, 2024, 2025]].to_string(float_format=lambda x: f'{x:,.0f}'))
        lines.append('')
    text = '\n'.join(lines)
    (HERE / 'outputs' / 'report.txt').write_text(text)
    print(text)


if __name__ == '__main__':
    main()

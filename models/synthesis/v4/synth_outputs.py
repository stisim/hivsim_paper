"""
Synthesis′ outputs (docs/synthesis/core_interfaces.md, "Measurement"): Synthesis's `s_*` sums each step and the
quantities its Malawi rejection uses, plus the Figure 3A source shares from SynthT's records. Definitions follow
`hiv_synthesis_MLW21Jan25.sas` (line numbers that file's):

- `prevalence1549` = HIV+ / alive, 15-49 (21986);
- `incidence1549` = 4 × 100 × primary / (alive − HIV+ + primary), 15-49: per 100 person-years (21995ff), primary being
  those infected in this step;
- `p_vl1000` = 1 − (VL ≥ 1000 among HIV+ 15-64) / HIV+ 15-64 (24718), all people with HIV, treated or not;
- counts of people 15+ alive, with HIV, diagnosed, on ART, on ART with VL < 1000, and this step's HIV deaths and
  infections; all per the cohort (Synthesis's 100,000), unscaled.

`MALAWI_WINDOWS` are the Malawi rejection windows (23215-23221): a run is kept if all hold.
"""
import numpy as np
import pandas as pd
import starsim as ss

MALAWI_WINDOWS = [ # (year, quantity, lower, upper)
    (1998.5, 'prevalence1549', 0.08, 0.19),
    (1999.5, 'prevalence1549', 0.08, 0.19),
    (2004.5, 'prevalence1549', 0.07, 0.20),
    (2016.5, 'prevalence1549', 0.07, 0.13),
    (2020.0, 'p_vl1000', 0.75, np.inf),
]
CATEGORY_NAMES = ['undiagnosed', 'diagnosed_never_treated', 'on_art', 'interrupted_art'] # fig3a_malawi.csv's, for SynthT's 0-3


class SynthOutputs(ss.Analyzer):
    """ One row per step of Synthesis's sums (see the module docstring); `df()` gives them as a DataFrame """
    def __init__(self, name='synth_outputs', **kwargs):
        super().__init__(name=name, **kwargs)
        self.rows = []
        return

    def step(self):
        sim = self.sim
        ppl, hiv = sim.people, sim.diseases.hiv
        cas = next((m for m in sim.interventions() if hasattr(m, 'registd')), None)
        au = ppl.auids
        age = ppl.age.raw[au]
        inf = np.asarray(hiv.infected.raw[au], bool)
        prim = inf & (hiv.ti_infected.raw[au] == self.ti)
        on = np.asarray(hiv.onart.raw[au], bool) & inf
        vl = np.asarray(hiv.vl.raw[au], float)
        reg = np.asarray(cas.registd.raw[au], bool) & inf if cas is not None else np.zeros(len(au), bool)
        a1549, a1564, a15 = (age >= 15) & (age < 50), (age >= 15) & (age < 65), age >= 15
        n1549, h1549, p1549 = a1549.sum(), (inf & a1549).sum(), (prim & a1549).sum()
        h1564 = (inf & a1564).sum()
        hr = hiv.results
        self.rows.append(dict(
            year=self.t.now('year'), alive15=int(a15.sum()), alive1549=int(n1549), hiv1549=int(h1549), primary1549=int(p1549),
            prevalence1549=h1549/n1549 if n1549 else np.nan,
            incidence1549=400*p1549/(n1549 - h1549 + p1549) if n1549 - h1549 + p1549 > 0 else np.nan,
            hiv15=int((inf & a15).sum()), hiv1564=int(h1564),
            p_vl1000=1 - (inf & a1564 & (vl >= 3)).sum()/h1564 if h1564 else np.nan,
            diagnosed=int((reg & a15).sum()), onart=int((on & a15).sum()), onart_vl1000=int((on & a15 & (vl < 3)).sum()),
            new_infections=int(hr.new_infections[self.ti]), hiv_deaths=int(hr.hiv_deaths[self.ti]) if self.ti < len(hr.hiv_deaths) else 0,
            **self.deaths_by_status(cas),
        ))
        return

    def deaths_by_status(self, cas):
        """ This step's HIV deaths by status at death (the PLoS Med 2026 categories): undiagnosed, diagnosed never
        treated, on ART, interrupted """
        hiv = self.sim.diseases.hiv
        d = np.asarray(getattr(hiv, 'dead_uids', []), int)
        reg = np.asarray(cas.registd.raw[d], bool) if cas is not None else np.zeros(len(d), bool)
        on = np.asarray(getattr(hiv, 'dead_onart', hiv.onart.raw[d]), bool)
        naive = np.asarray(hiv.naive.raw[d], bool)
        cat = np.select([~reg, naive, on], [0, 1, 2], 3)
        return {f'hiv_deaths_{c}': int((cat == i).sum()) for i, c in enumerate(CATEGORY_NAMES)}

    def df(self):
        return pd.DataFrame(self.rows)


def annual(df):
    """ Calendar-year summaries: stocks and proportions at mid-year (y + 0.5), flows summed over the year's four steps,
    incidence per 100 person-years as the mean of the quarters """
    d = df.copy()
    d['cal'] = np.floor(d.year + 1e-9).astype(int)
    flows = d.groupby('cal')[['new_infections', 'hiv_deaths', 'primary1549']].sum()
    inc = d.groupby('cal').incidence1549.mean()
    mid = d[np.isclose(d.year % 1, 0.5)].set_index('cal')
    out = mid[['prevalence1549', 'p_vl1000', 'alive15', 'hiv15', 'diagnosed', 'onart', 'onart_vl1000']].copy()
    out['incidence1549'] = inc
    out = out.join(flows)
    out['p_diag'] = out.diagnosed/out.hiv15
    out['p_onart'] = out.onart/out.hiv15
    out['p_vs_onart'] = out.onart_vl1000/out.onart
    return out


def passes(df, windows=MALAWI_WINDOWS):
    """ Whether a run's step outputs pass each window (dict), and all of them """
    d = df.set_index(np.round(df.year, 3))
    res = {f'{q}@{y}': bool(lo <= d.loc[round(y, 3), q] <= hi) for y, q, lo, hi in windows}
    res['all'] = all(res.values())
    return res


def source_shares(log, years=None):
    """ Figure 3A: shares (%) of infections (new and long-term partners; seeds left out) by the source's status, by
    calendar year """
    g = log[log.category >= 0].copy()
    g['cal'] = np.floor(g.year + 1e-9).astype(int)
    t = pd.crosstab(g.cal, g.category, normalize='index')*100
    t = t.reindex(columns=range(4), fill_value=0.0)
    t.columns = CATEGORY_NAMES
    return t if years is None else t.reindex(years)

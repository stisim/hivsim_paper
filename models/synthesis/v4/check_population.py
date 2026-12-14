"""
Checks of SynthPop without HIV (docs/synthesis/population_check.md): the 15+ population by age and sex, 1984-2025,
against UN WPP Malawi; other-cause death rates against WPP's non-AIDS rates; pregnancies per woman-year by age.
Pregnancy runs on `StubPartners` (ep with probability 0.6 at 15-64, newp Poisson 0.05 a step), so its rates per
woman-year are those of the stub's partners; the rates among women with a long-term partner and no new partner
check Synthesis's formula itself.

    python check_population.py [n_seeds]     # env hp_v4; a few seconds per seed at 100,000
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import starsim as ss

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import components # noqa: E402
from synth_population import ac_rate # noqa: E402

DATA = HERE.parents[2] / 'models' / 'hivsim' / 'malawi' / 'data'
EDGES = np.r_[15:70:5, 200] # 15-19 ... 60-64, 65+
YEARS = [1984.5, 1990.5, 2000.5, 2010.5, 2020.5, 2022.5, 2024.5]
PREG_BANDS = [15, 20, 25, 30, 35, 40, 45, 50]


class Record(ss.Analyzer):
    """ The 15+ by sex and age band at mid-year; pregnancies per woman-year by age and by partner state """
    def init_results(self):
        super().init_results()
        self.pyr = {}
        nb = len(PREG_BANDS) - 1
        self.wy = np.zeros((3, nb)); self.np = np.zeros((3, nb)) # Woman-years and conceptions: all; ep=1 & newp=0; and of those, no reductions
        self.expected = np.zeros(nb) # Conceptions expected in the last group, from the SAS formula
        sp = self.sim.demographics.synthpop.sp
        self.fold = np.array([sp['fold_preg1524']]*2 + [sp['fold_preg2534']]*2 + [1, 1] + [sp['fold_preg4554']])*sp['prob_pregnancy_base']
        return

    def step(self):
        sim, ppl = self.sim, self.sim.people
        year = round(float(sim.t.now('year')), 2)
        uids = ppl.alive.uids
        if year in YEARS:
            age, f = ppl.age.raw[uids], ppl.female.raw[uids]
            self.pyr[year] = np.array([np.histogram(age[f == s], EDGES)[0] for s in (False, True)])
        if 1995 <= year < 2025:
            pop, net = sim.demographics.synthpop, sim.networks.synth_partners
            w = uids[ppl.female.raw[uids]]
            age_tm1 = ppl.age.raw[w] - 0.25
            band = np.digitize(age_tm1, PREG_BANDS) - 1
            ok = (band >= 0) & (band < len(PREG_BANDS) - 1)
            # At risk: not pregnant, not blocked by a recent pregnancy (as the conception check sees it)
            tp = pop.ti_pregnant.raw[w]
            new = tp == pop.ti
            blocked = pop.ti - pop.ti_birth.raw[w] == 1 # The step after a birth (its start date is cleared after the check)
            risk = (np.isnan(tp) | (pop.ti - tp >= 5) | new) & ~blocked & ok
            sole = (net.ep.raw[w] == 1) & (net.newp.raw[w] == 0)
            clean = sole & ~pop.low_preg_risk.raw[w] & ~pop.want_no_more.raw[w] & (pop.parity.raw[w] - new < 10) & (age_tm1 >= 15)
            for j, m in enumerate([risk, risk & sole, risk & clean]):
                np.add.at(self.wy[j], band[m], 0.25)
                np.add.at(self.np[j], band[m & new], 1)
            np.add.at(self.expected, band[risk & clean], self.fold[band[risk & clean]])
        return


def run(seed):
    sim = components.make_sim(network='stub', transmission=False, hiv=False, cascade=False, seed=seed, analyzers=[Record()], verbose=0)
    sim.run()
    return sim


def wpp_pyramid(year):
    d = pd.read_csv(DATA / 'malawi_population.csv')
    d = d[(d.Time == max(int(year), 1985)) & (d.AgeStart >= 15)] # WPP's file starts in 1985
    return np.array([np.histogram(d[d.Sex == s].AgeStart, EDGES, weights=d[d.Sex == s].Value)[0] for s in ('Male', 'Female')])


def main(n_seeds=3):
    sims = [run(s) for s in range(1, n_seeds + 1)]
    pyr = {y: np.mean([s.analyzers.record.pyr[y] for s in sims], axis=0) for y in YEARS}
    p0 = sims[0].synth_pars
    print(f'Cohort {sims[0].demographics.synthpop.n_cohort}, kept {len(sims[0].demographics.synthpop.age0)}, '
          f'15+ at the start {sims[0].demographics.synthpop.n_start} (seed 1)')

    print('\n15+ population (mean of seeds) and WPP, each relative to 2022.5 (the year Synthesis scales to)')
    ref = pyr[2022.5].sum(); wref = wpp_pyramid(2022).sum()
    print(f"{'year':>7} {'model':>8} {'rel':>6} {'WPP rel':>8} {'model %F':>9} {'WPP %F':>7} {'model 15-24 %':>14} {'WPP 15-24 %':>12} {'model 50+ %':>12} {'WPP 50+ %':>10}")
    for y in YEARS:
        m, w = pyr[y], wpp_pyramid(y)
        print(f'{y:>7} {m.sum():8.0f} {m.sum()/ref:6.3f} {w.sum()/wref:8.3f} {m[1].sum()/m.sum():9.3f} {w[1].sum()/w.sum():7.3f} '
              f'{m[:, :2].sum()/m.sum():14.3f} {w[:, :2].sum()/w.sum():12.3f} {m[:, 7:].sum()/m.sum():12.3f} {w[:, 7:].sum()/w.sum():10.3f}')

    print('\nAge distribution of the 15+ (%), both sexes: model / WPP')
    labels = [f'{a}-{a+4}' for a in EDGES[:-2]] + ['65+']
    print(f"{'year':>7} " + ' '.join(f'{l:>11}' for l in labels))
    for y in [1984.5, 2000.5, 2020.5]:
        m, w = pyr[y].sum(0), wpp_pyramid(y).sum(0)
        print(f'{y:>7} ' + ' '.join(f'{100*a/m.sum():5.1f}/{100*b/w.sum():4.1f}' for a, b in zip(m, w)))

    print('\nOther-cause death rate per 1,000 a year (MLW21Jan25 table, × 0.93 for HIV-negatives; no CVD/TB/COVID) and WPP non-AIDS, 2000 and 2020')
    d = pd.read_csv(DATA / 'malawi_deaths.csv')
    for sex, f in (('Male', False), ('Female', True)):
        row = []
        for a in [17, 22, 32, 42, 52, 62, 72]:
            m = 1000*ac_rate(np.array([a]), np.array([f]), 2000)[0]
            w = [1000*-np.log(1 - d[(d.Time == y) & (d.Sex == sex) & (d.AgeStart == a)].Value.iloc[0]) for y in (2000, 2020)]
            row.append(f'{a}: {m:.1f} / {w[0]:.1f}, {w[1]:.1f}')
        print(f'{sex:>7} ' + ';  '.join(row))

    print(f"\nPregnancies per woman-year at risk (not pregnant or blocked), 1995-2024, by age at the start of the step; "
          f"prob_pregnancy_base by seed {[s.synth_pars['prob_pregnancy_base'] for s in sims]}")
    for j, lab in enumerate(['all women (stub partners)', 'ep=1, newp=0 only', '...not low risk, wanting more, <10']):
        wy = sum(s.analyzers.record.wy[j] for s in sims); n = sum(s.analyzers.record.np[j] for s in sims)
        print(f'  {lab:>26}: ' + '  '.join(f'{PREG_BANDS[i]}-{PREG_BANDS[i+1]-1}: {n[i]/wy[i]:.3f}' for i in range(len(wy))))
    wy = sum(s.analyzers.record.wy[2] for s in sims); e = sum(s.analyzers.record.expected for s in sims)
    print(f"  {'expected for the last':>26}: " + '  '.join(f'{PREG_BANDS[i]}-{PREG_BANDS[i+1]-1}: {e[i]/wy[i]:.3f}' for i in range(len(wy)))
          + '  (base × age factor per step at risk)')
    asfr = pd.read_csv(DATA / 'malawi_asfr.csv')
    births = sum(np.asarray(s.results.synthpop.births) for s in sims)
    print('\nWPP births per woman-year (ASFR) in 2000, for context: ' + '  '.join(
        f'{PREG_BANDS[i]}-{PREG_BANDS[i+1]-1}: {asfr[(asfr.Time == 2000) & (asfr.AgeStart >= PREG_BANDS[i]) & (asfr.AgeStart < PREG_BANDS[i+1])].Value.mean()/1000:.3f}'
        for i in range(len(PREG_BANDS) - 1)))
    yv = sims[0].t.yearvec
    for y in (1990, 2000, 2010, 2020):
        i = (yv >= y) & (yv < y + 1)
        w = np.mean([s.analyzers.record.pyr[y + 0.5][1, :7].sum() for s in sims])
        print(f'  {y}: model births per woman 15-49 a year {births[i].sum()/n_seeds/w:.3f}')
    return sims


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 3)

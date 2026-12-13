"""
SynthCascade against its parameters, on a mock H (everyone infected long ago, CD4 fixed) with no population or network.

    pytest models/synthesis/v4/tests/test_cascade.py    # env hp_v4; about 20 seconds
"""
import sys
from pathlib import Path
import numpy as np
import starsim as ss
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cascade import SynthCascade

HIGH, LOW = 1500.0, 50.0 # CD4 of even and odd agents


class MockHIV(ss.Disease):
    """ H's interface (docs/synthesis/core_interfaces.md) with nothing happening: everyone infected 10 steps before the
    start except one in five (uid % 5 == 4), CD4 fixed (even agents HIGH, odd LOW), VL 4.5 off ART and 1.5 on,
    adherence 0.9, no events """
    def __init__(self, name='hiv'):
        super().__init__(name=name)
        F, B = ss.FloatArr, ss.BoolArr
        self.define_states(B('infected', default=False), F('ti_infected'), F('cd4'), F('vl'), B('onart', default=False),
                           B('naive', default=True), ss.IntArr('regimen', default=0), F('adh', default=0.9), F('adhav', default=0.9),
                           B('who3', default=False), B('adc', default=False), B('tb', default=False), F('dateaids'))
        self.starts = [] # (ti, code, n) of each start_art call
        return

    def init_post(self):
        super().init_post()
        u = self.sim.people.auids
        inf = u[u % 5 != 4]
        self.infected[inf] = True
        self.ti_infected[inf] = -10
        self.cd4[u] = np.where(u % 2 == 0, HIGH, LOW)
        self.vl[u] = 4.5
        self.sim.people.age[u] = 20
        return

    def step(self):
        return

    def start_art(self, uids, regimen):
        self.starts.append((self.ti, regimen, len(uids)))
        self.onart[uids], self.naive[uids], self.regimen[uids], self.vl[uids] = True, False, regimen, 1.5

    def stop_art(self, uids):
        self.onart[uids], self.vl[uids] = False, 4.5

    def switch_regimen(self, uids, regimen):
        self.regimen[uids] = regimen

    def boost_adherence(self, uids, until):
        pass


PARS = dict(test_targeting=1.25, p_hard_reach_w=0.1, hard_reach_higher_in_men=0.05, an_lin_incr_test=0.01, max_freq_testing=1,
            rate_non_hiv_symptoms=0.0, circ_inc_rate=0.0, prob_loss_at_diag=0.0, rate_lost=0.0, rate_int_choice=0.0,
            prob_supply_interrupted=0.0, pr_art_init=0.7, fold_rate_decr_test_future=0.5)


def expected(years, female, cas, sens=None):
    """ Cumulative probabilities of diagnosis and of starting ART by step, by direct calculation: never tested →
    tested (first-test rate) → diagnosed (sensitivity) or, if missed, retested at the repeat rate a year on; HIGH-CD4
    people start ART only once they have adopted treat-all (from 2016.5) """
    p = cas.sp
    tau, h = p['test_targeting'], p['p_hard_reach_w'] + (0 if female else p['hard_reach_higher_in_men'])
    sens = p['sens_vct'] if sens is None else sens
    gap = 4
    state = np.zeros(2 + gap) # never tested, 1..gap steps since a missed test (gap: a year or more), diagnosed
    state[0] = 1
    adopt = 0.0 # P(treat-all adopted), independent of diagnosis
    dx_art = np.zeros(2) # P(diagnosed and not on ART), P(on ART) given adoption by then is joint: track (diag, adopted, art)
    joint = np.zeros((2, 2)) # [adopted][art] among the diagnosed: P(diagnosed, adopted?, on ART?)
    pdx, part, tests = [], [], []
    for y in years:
        # Adoption happens before testing in the step
        q = p['rate_ch_art_init_str_3'] if y >= 2016.5 else 0.0
        joint = np.array([[joint[0, 0]*(1 - q), joint[0, 1]*(1 - q)], [joint[1, 0] + joint[0, 0]*q, joint[1, 1] + joint[0, 1]*q]])
        new_adopt = adopt + (1 - adopt)*q
        # Testing rates as the SAS writes them (2941-2963), from 2010.5 to the 2019 plateau, ×1.5 for women, falling from 2022
        a, f = p['an_lin_incr_test'], 1.5 if female else 1.0
        rate = 0.0 if y < 2010.5 else (min(y, 2019) - 2010.5)*a*f
        if y >= 2022:
            rate = max(0.5*a, ((2019 - 2010.5)*a - (y - 2022)*a*p['fold_rate_decr_test_future'])*f)
        r1 = rr = min(1, rate/tau)
        new = np.zeros_like(state)
        t0 = state[0]*r1 # Never tested: first test
        new[0] = state[0] - t0
        tk = state[gap]*rr # A year or more since a missed test: repeat test
        missed = (t0 + tk)*(1 - sens)
        dx = (t0 + tk)*sens
        new[1] = missed
        for k in range(2, gap):
            new[k] = state[k - 1]
        new[gap] = state[gap] - tk + state[gap - 1]
        new[-1] = state[-1] + dx
        # The newly diagnosed are adopted with the population's probability
        joint[1, 0] += dx*new_adopt
        joint[0, 0] += dx*(1 - new_adopt)
        # Initiation (treat-all, pr_art_init) the same step
        if y >= p['art_intro_date']:
            s = joint[1, 0]*p['pr_art_init']
            joint[1, 0] -= s
            joint[1, 1] += s
        state, adopt = new, new_adopt
        pdx.append(state[-1]*(1 - h))
        part.append(joint[1, 1]*(1 - h))
        tests.append(((t0 + tk)*(1 - h), t0*(1 - h))) # Tests, first tests
    return np.array(pdx), np.array(part), np.array(tests)


def test_diagnosis_and_art_follow_parameters():
    """ Cumulative diagnosis and ART start by year, by sex, within Monte Carlo error of a direct calculation (catches a
    [text removed from history]
    probability); no ART before guidelines allow it, and the regimens by year """
    n = 40_000
    sim = ss.Sim(n_agents=n, start=1984, stop=2026, dt=0.25, diseases=MockHIV(), interventions=SynthCascade(**PARS), rand_seed=3, verbose=0)
    sim.run()
    cas, hiv = sim.interventions.cascade, sim.diseases.hiv
    years = 1984 + 0.25*np.arange(len(sim.t.timevec))
    u = sim.people.auids
    female = sim.people.female.raw[u]
    high = u % 2 == 0
    tdx, tart = cas.ti_diag.raw[u], cas.ti_art.raw[u]
    steps = np.arange(len(years))
    exp_tests = 0
    for fem in (False, True):
        pdx, part, tests = expected(years, fem, cas)
        exp_tests = exp_tests + tests[:, 0]*((female == fem) & (u % 5 != 4)).sum()
        inf = (female == fem) & (u % 5 != 4)
        for name, t, grp, exp in (('diagnosed', tdx, inf, pdx), ('on ART (CD4 high)', tart, inf & high, part)):
            m = grp.sum()
            obs = (t[grp][None, :] <= steps[:, None]).mean(axis=1)
            se = np.sqrt(np.maximum(exp*(1 - exp), 1e-4)/m)
            z = (obs - exp)/se
            assert np.abs(z).max() < 4.5, f'{name}, female={fem}: worst year {years[np.argmax(np.abs(z))]}, obs {obs[np.argmax(np.abs(z))]:.4f} exp {exp[np.argmax(np.abs(z))]:.4f}'
        # HIV-negative people: ever tested, and tested in the last year (repeat tests a year apart), at the end
        _, _, tests = expected(years, fem, cas, sens=0)
        tests, first = tests.T
        exp_tests = exp_tests + tests*((female == fem) & (u % 5 == 4)).sum()
        neg = (female == fem) & (u % 5 == 4)
        last = cas.ti_last_test.raw[u][neg]
        for name, obs, exp in (('ever tested', ~np.isnan(last), first.sum()), ('tested in the last year', last >= steps[-4], tests[-4:].sum())):
            z = (obs.mean() - exp)/np.sqrt(exp*(1 - exp)/neg.sum())
            assert abs(z) < 4.5, f'{name}, female={fem}: obs {obs.mean():.4f} exp {exp:.4f}'
    [text removed from history]
    obs_tests = np.asarray(cas.results.n_tests)
    for y in range(2011, 2026):
        m = (years >= y) & (years < y + 1)
        o, e = obs_tests[m].sum(), exp_tests[m].sum()
        assert abs(o - e) < 4.5*np.sqrt(e), f'tests in {y}: {o} against {e:.0f}'
    # Guidelines: nobody starts before 2008 (no symptoms, so strategy 2 never applies); HIGH CD4 only from 2016.5;
    # LOW CD4 diagnosed in 2010.5-2012 nearly all on ART within two years (strategies 4 and 9, measured CD4)
    yart, ydx = 1984 + 0.25*tart, 1984 + 0.25*tdx
    assert np.all(~(yart < 2008)) and np.all(~(yart[high] < 2016.5))
    early = ~high & (ydx < 2012)
    assert early.sum() > 500 and (yart[early] - ydx[early] < 2).mean() > 0.95
    # Regimens: the first line by start year, then everyone on first-line ART on TLD after 2021 (second line, after
    # false failures from VL measurement error: ZDV/3TC/DTG, PI-based moved to TLD, or after TLD failure ATV/r-based)
    for ti, code, k in hiv.starts:
        y = 1984 + 0.25*ti
        assert code == (1 if y < 2010.5 else 2 if y < 2019.5 else 3)
    on = np.asarray(hiv.onart[u], bool)
    first = on & ~cas.line2.raw[u]
    assert first.sum() > 0 and np.all(hiv.regimen.raw[u][first] == 3) and np.all(np.isin(hiv.regimen.raw[u][on & ~first], [3, 6, 7, 8]))
    return

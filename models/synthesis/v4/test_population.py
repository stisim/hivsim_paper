"""
Tests of SynthPop (synth_population.py). From this folder, env hp_v4:

    pytest test_population.py -p no:xdist
"""
import sys
from pathlib import Path
import numpy as np
import starsim as ss

sys.path.insert(0, str(Path(__file__).resolve().parent))
import importlib.util # noqa: E402
_spec = importlib.util.spec_from_file_location('synth_components', Path(__file__).resolve().parent / 'components.py')
components = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(components) # by path: other models also have a components.py
from synth_population import ac_rate # noqa: E402


class FakeHIV(ss.Disease):
    """ Half the people infected, with other-cause death × 2 """
    def __init__(self, name='hiv', **kwargs):
        super().__init__(name=name, **kwargs)
        self.define_states(ss.BoolState('infected', default=False))
        return

    def init_post(self):
        super().init_post()
        uids = self.sim.people.auids
        self.infected[uids[::2]] = True
        return

    def rel_death_other(self, uids):
        return np.where(self.infected.raw[uids], 2.0, 1.0)


class Log(ss.Analyzer):
    """ Each step's conceptions, mothers and breastfeeding durations """
    def init_results(self):
        super().init_results()
        self.new, self.mothers, self.max_bf = {}, {}, 0
        return

    def step(self):
        pop = self.sim.demographics.synthpop
        self.new[pop.ti], self.mothers[pop.ti] = pop.new_pregnant.copy(), pop.mothers.copy()
        uids = self.sim.people.auids
        bf = uids[pop.breastfeeding.raw[uids]]
        if len(bf):
            self.max_bf = max(self.max_bf, int((pop.ti - pop.ti_birth.raw[bf]).max()))
        return


def test_entry_at_15():
    """ The sim starts with the cohort aged 15+, and each step adds exactly those reaching 15, aged 15 """
    sim = components.make_sim(n=200_000, stop=1994, network=False, transmission=False, hiv=False, cascade=False, verbose=0)
    sim.init()
    pop = sim.demographics.synthpop
    ppl = sim.people
    assert ppl.age.raw[ppl.auids].min() == 15 and len(ppl.auids) == (pop.age0 >= 14.75).sum()
    sim.run_one_step() # Step 0: nobody enters
    for ti in range(1, 41):
        before = ppl.uid.len_used
        sim.run_one_step()
        new = np.arange(before, ppl.uid.len_used)
        assert len(new) == (pop.age0 == 15 - 0.25*(ti + 1)).sum(), ti
        assert np.all(pop.ti_entered.raw[new] == ti)
    # The cohort's ages follow Malawi's inc table: e.g. the share aged 5-15 at the start
    share = ((pop.age0 >= 5) & (pop.age0 < 15)).mean()
    assert abs(share - 0.03753/(1 - 0.17252*0.0875)) < 0.003


def test_death_probability_per_step():
    """ Other-cause deaths in a step are 1 − exp(−0.25·rate) per person, the rate from the table by sex and age
    (× 0.93 if HIV-negative) × the disease's rel_death_other; rates scaled up 200-fold so the step's deaths can tell """
    fold = 200
    sim = components.make_sim(n=300_000, start=1984, stop=1984.25, network=False, transmission=False, cascade=False, verbose=0, hiv=FakeHIV(),
                              pars=dict(fold_change_ac_death_rate_m=fold, fold_change_ac_death_rate_w=fold),
                              pop_kw=dict(cvd=False, non_hiv_tb=False, covid=False))
    sim.init()
    ppl, pop = sim.people, sim.demographics.synthpop
    uids = ppl.auids
    age, female, pos = ppl.age.raw[uids], ppl.female.raw[uids], sim.diseases.hiv.infected.raw[uids]
    rate = fold*ac_rate(age, female, 1984, pos)*np.where(pos, 2, 1)
    p = 1 - np.exp(-0.25*rate)
    sim.run()
    died = pop.results.deaths_other[0]
    z = (died - p.sum())/np.sqrt((p*(1 - p)).sum())
    assert abs(z) < 4, z
    naive = np.minimum(0.25*rate, 1).sum() # A rate × dt probability would be detected
    assert abs((died - naive)/np.sqrt((p*(1 - p)).sum())) > 10
    # Spot values of the tables: MLW21Jan25 (constant) and core (back-extrapolated before 1989)
    assert np.isclose(ac_rate(np.array([32]), np.array([False]), 2010)[0], 0.0075*0.93)
    assert np.isclose(ac_rate(np.array([72]), np.array([True]), 2010, np.array([True]))[0], 0.038*0.90)
    assert np.isclose(ac_rate(np.array([17]), np.array([False]), 1984, table='core')[0], (0.002 + 0.000024*5)*0.93)
    assert np.isclose(ac_rate(np.array([17]), np.array([False]), 2020, table='core')[0], 0.00128*0.93)


def test_pregnancy_timing():
    """ With a long-term partner for everyone: no conceptions before the 4th step; each birth 3 steps after its
    conception; the next conception 5 or more steps after the last; breastfeeding ends by 2 years """
    net = components.StubPartners(p_ep=1.0, newp_mean=0.0)
    log = Log()
    sim = components.make_sim(n=100_000, stop=1994, network=net, transmission=False, hiv=False, cascade=False, analyzers=[log], verbose=0,
                              pars=dict(prob_pregnancy_base=0.3, prob_stop_breastfeeding_yr1=0.0))
    sim.run()
    log = sim.analyzers.log # The sim's copy
    assert all(len(log.new[ti]) == 0 for ti in range(3)) and len(log.new[3]) > 0
    for ti in range(3, max(log.new) + 1):
        if ti >= 3 + 3:
            dead = np.setdiff1d(log.new[ti - 3], log.mothers[ti]) # Only those who died since
            assert len(dead) <= 0.02*len(log.new[ti - 3]) + 2
            assert np.all(np.isin(log.mothers[ti], log.new[ti - 3]))
        for lag in range(1, 5):
            if ti - lag >= 0:
                assert not np.intersect1d(log.new[ti], log.new[ti - lag]).size, (ti, lag)
    assert log.max_bf == 7 # Nobody stops in year 1 (prob 0) or year 2 (missing in MLW21Jan25); all stop at 2 years

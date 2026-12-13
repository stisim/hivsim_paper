"""
Synthesis′ interventions: HIV Synthesis's care cascade as one Starsim intervention, `SynthCascade`, for Malawi 1984–2025
(docs/synthesis/core_interfaces.md; inventory docs/synthesis/interventions.md). Target code: `hiv_synthesis_MLW21Jan25.sas`
with `malawi_parameters.sas` (line numbers below are that file's). Future options (`year_interv`, COVID, CAB/LEN,
point-of-care VL, population-wide TLD) are off, as in 1984–2025.

The time step is a quarter. Probabilities are per quarter, as in the SAS. Times are kept as step indices (ti).

**Alignment with the disease (core_interfaces.md, "Order in a step").** Starsim runs H's `step_state` before the
interventions; Synthesis runs a quarter as cascade → natural history → monitoring. H's `step_state` at y computes
Synthesis's natural history of quarter y from last quarter's values only (`_tm1`), so the cascade's decisions at y
(after it) act on H from its `step()` at y and its `step_state` at y + 0.25, as in Synthesis. A cascade step at y does:
1. the tail of Synthesis's quarter y − 0.25, which follows its natural history: monitoring on ART (VL, CD4, clinical
   failure from WHO3/WHO4 events), the CD4 measured on entering care, and the shift of the measured-CD4 history. VL
   and CD4 measured here are H's `vl_tm1` and `cd4_tm1` (quarter y − 0.25's; H has already moved on to quarter y);
   the events are those of H's `step()` at y − 0.25, which stay readable until H's `step()` at y;
2. Synthesis's quarter y, which reads last quarter's events (`adc_tm1`, `tb_tm1`, `non_tb_who3_ev_tm1`), adherence
   (`adh_tm1`), CD4 and VL.
The remaining lag: an alert raised in the tail of y − 0.25 boosts adherence from H's `step_state` at y + 0.25, a
quarter later than in Synthesis (whose natural history of quarter y follows the alert).

**What it reads.** From H (`hiv`): `infected`, `ti_infected`, `cd4`, `vl` (log10), `adh`, `adhav`, `onart`, `naive`,
`who3`, `adc`, `tb` (last quarter's events: `who3` any WHO3 including TB, `tb` a TB event, `adc` a WHO4 event),
`dateaids` (ever WHO4), `alert_resp` (each one's response to a VL alert), `vl_tm1`, `cd4_tm1`. From the population (`pregnant`,
`ti_pregnant`) and the network (`newp`, `newp_tm1`, `ep`, `epdiag`, `epart`, `epi`, `sw`), if present (otherwise
nobody is pregnant, has partners or sells sex). It changes H only through `start_art`, `stop_art`, `switch_regimen` and
`boost_adherence`; time on the current regimen and off ART are its own records.

**Order in a quarter** (as the SAS):
0. Tail of last quarter (above): clinical failure (12455–12630), VL monitoring from 2016.25 (strategy 150, 11655–11700;
   CD4 monitoring, strategy 8, 11466–11500), CD4 on entering care, returning or VL > 1000 (11963–11967).
1. Guideline adoption per person (2405–2434), monitoring strategy and regimen option by year (2436–2453, 2686–2688,
   2904); SW programme (2697–2740); symptom-test and ANC rates (2921–2936, 2985–2990).
2. VMMC, with its HIV test (3036–3141); birth circumcision.
3. Partners since the last test (4249–4250); testing for non-HIV symptoms (4285–4297).
4. ANC testing and the postpartum test (4508–4547).
5. PrEP eligibility (4590–4615) and PrEP as coverage (below).
6. Self-testing (4720–4740; `rate_self_test` is 0 in MLW21Jan25).
7. SW 6-monthly testing and general testing (4751–4804).
8. Diagnosis in primary infection of last quarter's tests (8376–8400); symptom-triggered testing (8793–8808); diagnosis
   and loss at diagnosis (8818–8870).
9. Loss off ART, return (adherence-dependent; ADC-triggered), return in pregnancy under B+ (8893–8931).
10. Naive CD4 measurement, 6-monthly once strategy 4 is adopted (8998–9006).
11. Initiation (9008–9095) and first-line regimen (9333–9346).
12. Interruption by choice, supply interruption, lost after interruption (9187–9263); restart (9266–9330).
13. Switch to second line (9416–9425; regimen choice 9662–9790); regimen transitions by year (9500–9572).

**Regimens.** The codes of `REGIMENS` are H's (synth_hiv.REGIMENS; drugs only, the line is `line2`), coarser than
Synthesis's drug-by-drug choice: second-line choices are made from the current code and year, taking a drug as failed if it is in
the failing regimen and as never stopped for toxicity (`switch_for_tox` is 0 in 80% of runs; toxicity is off here).

**PrEP** is a coverage approximation: among women eligible under `prep_any_strategy` (1: FSW and women 15–24; 3: women
15–24, with Synthesis's partner conditions), HIV-undiagnosed and not hard to reach, those with a fixed personal draw
below `prep_cov`(year) are on PrEP (`on_prep`, for transmission to read). Synthesis's own uptake-on-testing,
willingness and stopping, and PrEP-related testing, are not modelled.

**Left out:** PMTCT's NVP resistance (needs an H method), testing after non-HIV TB (HIV-negative people only),
third line, toxicity switches, `res_test`, CD4-confirmed VL strategies (2, 3, 7, 9, 10, 152, 153, 1500), the second-line
VL monitoring of `sv_secondline` (no consequence for 1984–2025: second-line failure leads to third line, left out).
"""
import numpy as np
import starsim as ss

# Regimen codes, shared with SynthHIV (synth_hiv.REGIMENS): drugs only; the line is this module's `line2`
REGIMENS = {1: 'ZDV/3TC/EFV', 2: 'TDF/3TC/EFV', 3: 'TDF/3TC/DTG', 4: 'ZDV/3TC/LPV/r', 5: 'TDF/3TC/LPV/r', 6: 'ZDV/3TC/ATV/r',
            7: 'TDF/3TC/ATV/r', 8: 'ZDV/3TC/DTG'}
NNRTI, PI, DTG = [1, 2], [4, 5, 6, 7], [3, 8]

# Parameters, by their SAS names: MLW21Jan25's values where fixed, `malawi_parameters.sas`'s where it sets them (MW), and
# otherwise one value from the run-level draw (marked "draw"); `pars.sample()` gives a run's own
DEFAULTS = dict(
    # Testing
    date_start_testing=2005,         # MW
    initial_rate_1sttest=0.0, initial_rate_reptest=0.0,
    an_lin_incr_test=0.005,          # MW draw (0.002, 0.003, 0.005, 0.01)
    date_test_rate_plateau=2019,     # MW
    test_targeting=1.0,              # MW draw (1, 1.25, 1.5)
    max_freq_testing=1,              # draw (1: yearly, 2: 6-monthly)
    rr_testing_female=1.5,
    incr_test_year_i=3,              # Testing after 2022: 3 = rates fall by fold_rate_decr_test_future, floored at 2011's
    fold_rate_decr_test_future=0.33, # draw
    test_rate_who4=0.10, test_rate_tb=0.10, test_rate_non_tb_who3=0.05,
    incr_test_rate_sympt=1.15,       # draw (1.05-1.25)
    rate_non_hiv_symptoms=0.01,
    rate_anc_inc=0.03,               # draw
    prob_test_2ndtrim=0.9,           # draw
    prob_test_postdel=0.95,
    p_hard_reach_w=0.125,            # draw U(0.05, 0.20)
    hard_reach_higher_in_men=0.05,   # draw U(0, 0.10)
    rate_self_test=0.0, self_test_targeting=None, prob_self_test_hard_reach=0.0, self_test_sens=0.93, prob_pos_self_test_conf=0.8,
    sens_vct=0.98,
    sens_primary_testtype3=0.75,     # draw (0.5, 0.75): sensitivity in primary infection
    # Linkage, loss, return
    prob_loss_at_diag=0.05,          # MW
    prob_lossdiag_adctb=0.05,        # draw beta(5, 95)
    prob_lossdiag_non_tb_who3e=0.15, # draw beta(15, 85)
    higher_newp_less_engagement=0,   # draw (0, 1)
    rate_lost=0.35,                  # draw (0.20, 0.35, 0.50)
    rate_return=0.10,                # draw (0.05, 0.10, 0.30, 0.60)
    prob_return_adc=0.9,             # draw
    # Initiation
    art_intro_date=2004,
    rate_ch_art_init_str_4=0.4, rate_ch_art_init_str_9=0.1, rate_ch_art_init_str_10=0.4, rate_ch_art_init_str_3=0.4, # _9 MW
    pr_art_init=0.9,                 # draw (0.5-1)
    prob_cd4_meas_done=0.85, sd_measured_cd4=1.7,
    cm_1stvis_return_vlmg1000=1,
    # Interruption and restart
    rate_int_choice=0.003,           # MW
    incr_rate_int_low_adh=1,         # draw (1, 2, 5)
    rr_int_tox=3,                    # draw; toxicity is read only if H has `c_tox`
    clinic_not_aw_int_frac=0.5,      # draw
    prob_lost_art=0.7,               # draw
    rate_restart=0.85,               # draw
    prob_supply_interrupted=0.003, prob_supply_resumed=0.8,
    # Monitoring and switching
    prob_vl_meas_done=0.7,           # draw (0, 0.1, 0.7, 1)
    cd4_monitoring=0,                # draw: 1 in half the runs with prob_vl_meas_done 0
    adh_effect_of_meas_alert=0.7,    # draw (0.35, 0.70, 0.90)
    vl_threshold=1000, sd_vl_whb=0.5, decr_sd_vl_whb=0.05, vl_whb_offset=0.0,
    prob_who3_diagnosed=0.5, prob_who4_diagnosed=0.8,
    pr_switch_line=0.2,              # draw (0.1, 0.2, 0.5, 0.75)
    reg_option_104=1,                # MW: everyone to TLD from 2021
    # Sex workers
    sw_higher_int=2, sw_higher_prob_loss_at_diag=2, # draw (sw_art_disadv 1 in 85% of runs: 2 or 3)
    date_sw_prog_intro=2010, sw_program=1,          # draw (0, 1)
    rate_engage_sw_program=0.075, rate_disengage_sw_program=0.03,
    effect_sw_prog_6mtest=0.35, effect_sw_prog_int=0.5, effect_sw_prog_lossdiag=0.5,
    # VMMC
    mc_int=2008, circ_inc_rate=0.001, # MW
    circ_red_10_14=0.2, circ_inc_15_19=2.0, circ_red_20_30=0.4, circ_red_30_50=0.25, # draws
    rel_incr_circ_post_2013=7,       # draw (0.8, 1, 3, 7)
    rel_incr_circ_post_2023=0.0,
    test_link_circ=1, test_link_circ_prob=0.05,
    prob_birth_circ=0.2, abs_decr_birth_circ=0.0, # MW
    # PrEP (coverage approximation)
    date_prep_oral_intro=2018.25,
    prep_any_strategy=1,             # MW draw (1, 3)
    prep_cov={2018.25: 0.0, 2022.25: 0.05}, # Share of the eligible on PrEP, linear between years (placeholder: not from Synthesis)
    prep_oral_efficacy=0.95,         # draw (0.90, 0.95)
    prep_adh=0.7,                    # Adherence on PrEP (placeholder: Synthesis draws it per person, not modelled here)
)


def linear(points, year):
    """ Linear interpolation over {year: value}, constant outside """
    x = np.array(sorted(points))
    return float(np.interp(year, x, [points[k] for k in x]))


class SynthCascade(ss.Intervention):
    """
    HIV Synthesis's cascade (see the module docstring)

    Args:
        pars (dict): a run's parameters (`pars.sample()`); names not in `DEFAULTS` are ignored
        hiv (str): the disease's name
        population (str): the population module's name (default: the first demographics module with `pregnant`)
        network (str): the network's name
        **kwargs: overrides of `DEFAULTS`
    """
    def __init__(self, pars=None, name='cascade', hiv='hiv', population=None, network='synth_partners', seed_offset=3301, **kwargs):
        super().__init__(name=name)
        unknown = set(kwargs) - set(DEFAULTS)
        assert not unknown, f'Unknown parameters: {unknown}'
        p = dict(DEFAULTS)
        p.update({k: v for k, v in (pars or {}).items() if k in DEFAULTS})
        p.update(kwargs)
        if p['self_test_targeting'] is None:
            p['self_test_targeting'] = p['test_targeting']
        self.sp = p # The SAS parameters (`self.pars` is Starsim's)
        self.hivname, self.popname, self.netname, self.seed_offset = hiv, population, network, seed_offset
        self.define_states(
            ss.BoolArr('drawn', default=False),           # Per-person draws made
            ss.BoolArr('hard_reach', default=False),
            ss.IntArr('v_alert_kind', default=0),         # Adherence response to a VL alert: 0 none, 1 for 6 months, 2 permanent
            ss.FloatArr('u_prep'),                        # Fixed draw for PrEP coverage
            # Testing and diagnosis
            ss.BoolArr('ever_tested', default=False),
            ss.FloatArr('ti_last_test'),                  # dt_last_test
            ss.FloatArr('ti_last_self_test'),
            ss.FloatArr('np_lasttest', default=0.0),      # Partners since the last test
            ss.FloatArr('newp_lasttest', default=0.0),    # New partners since the last test
            ss.BoolArr('registd', default=False),         # Diagnosed
            ss.FloatArr('ti_diag'),
            ss.FloatArr('loss_diag_mult', default=1.0),   # Synthesis's per-person eff_prob_loss_at_diag factor set at infection (SW)
            ss.BoolArr('anc', default=False),
            ss.FloatArr('ti_preg'),                       # Start of the current or last pregnancy
            # Care
            ss.BoolArr('visit', default=False),           # In care
            ss.BoolArr('lost', default=False),
            ss.FloatArr('ti_first_visit'), ss.FloatArr('ti_return'),
            ss.IntArr('art_strategy', default=2),         # art_initiation_strategy
            ss.IntArr('hiv_mon_strategy', default=1),     # hiv_monitoring_strategy (2: CD4 6-monthly while naive)
            ss.FloatArr('cm0'), ss.FloatArr('cm1'), ss.FloatArr('cm2'), # Measured CD4 this quarter, one and two ago
            ss.FloatArr('ti_latest_cm'),
            ss.FloatArr('ti_last_tb'), ss.FloatArr('ti_last_who3'), # Synthesis's date_most_recent_tb, date_last_who3
            # ART
            ss.FloatArr('ti_art'),                        # yrart: first ART start
            ss.FloatArr('ti_tcur0'),                      # Start of the current regimen's continuous use (tcur = 0)
            ss.IntArr('last_regimen', default=0),
            ss.BoolArr('line2', default=False),
            ss.BoolArr('interrupt_choice', default=False), ss.BoolArr('interrupt_supply', default=False),
            ss.BoolArr('int_clinic_not_aw', default=False),
            ss.FloatArr('ti_interrupt'), ss.FloatArr('ti_restart'),
            ss.BoolArr('transition_done', default=False), ss.FloatArr('ti_transition'), # To TLD (reg_option 104)
            # Monitoring
            ss.FloatArr('ti_last_vm'), ss.FloatArr('value_last_vm'), ss.FloatArr('vm_tq'), # vm_tq: VL measured in the last tail
            ss.FloatArr('ti_vl_switch_eval'), ss.FloatArr('ti_conf_vm'),
            ss.FloatArr('ti_v_alert'),
            ss.BoolArr('vl_fail', default=False),         # First-line failure declared (Synthesis's linefail as the clinic sees it)
            ss.BoolArr('failed_dtg', default=False),
            # Prevention
            ss.BoolArr('circumcised', default=False), ss.BoolArr('birth_circ_drawn', default=False),
            ss.BoolArr('sw_prog', default=False), ss.BoolArr('sw_test_6m', default=False),
            ss.BoolArr('on_prep', default=False), ss.FloatArr('r_prep'),
        )
        self.define_results(*[ss.Result(k, dtype=int) for k in ('n_tests', 'new_diagnoses', 'art_starts', 'restarts', 'interruptions',
                                                                  'switches', 'vl_tests', 'vmmc')])
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng(sim.pars.rand_seed + self.seed_offset)
        assert abs(sim.t.dt_year - 0.25) < 1e-9, 'Synthesis′ runs in quarters (dt = 0.25 years)'
        p = self.sp
        self.rate_who4, self.rate_tb, self.rate_who3 = p['test_rate_who4'], p['test_rate_tb'], p['test_rate_non_tb_who3']
        self.prob_anc, self.prob_anc_2015 = np.nan, np.nan
        return

    def init_post(self):
        super().init_post()
        self.hiv = self.sim.diseases[self.hivname]
        self.pop = None
        for d in self.sim.demographics():
            if (self.popname is None and hasattr(d, 'pregnant')) or d.name == self.popname:
                self.pop = d
        self.net = self.sim.networks[self.netname] if self.netname in self.sim.networks else None
        return

    # Readers
    def netstate(self, name, uids, default=0):
        n = self.net
        return np.asarray(getattr(n, name)[uids], float) if n is not None and hasattr(n, name) else np.full(len(uids), float(default))

    def hivstate(self, name, uids, default=None):
        h = self.hiv
        if not hasattr(h, name):
            return np.full(len(uids), default)
        return np.asarray(getattr(h, name)[uids])

    # Helpers
    def draw_new(self, uids):
        """ Per-person draws, once (2008-2013, 2085-2093) """
        new = uids[~self.drawn.raw[uids]]
        if not len(new):
            return
        p, r, ppl = self.sp, self.rng, self.sim.people
        female = ppl.female.raw[new]
        self.hard_reach[new] = r.random(len(new)) < np.where(female, p['p_hard_reach_w'], p['p_hard_reach_w'] + p['hard_reach_higher_in_men'])
        h, a = r.random(len(new)), r.random(len(new))
        self.v_alert_kind[new] = np.where(h < p['adh_effect_of_meas_alert'], np.where(a < 0.4, 2, 1), 0)
        self.u_prep[new] = r.random(len(new))
        self.drawn[new] = True
        return

    def test(self, uids):
        """ An HIV test: dt_last_test, ever_tested, partners since the last test reset """
        self.ti_last_test[uids] = self.ti
        self.ever_tested[uids] = True
        self.np_lasttest[uids] = 0
        self.newp_lasttest[uids] = 0
        self.n_tests += len(uids)
        return

    def tested_now(self, uids):
        return self.ti_last_test.raw[uids] == self.ti

    def last_period(self, name, uids):
        """ H's `name` as of Synthesis's last quarter, for the tail: its `name_tm1` if it keeps one (SynthHIV, whose
        step_state() has already moved this step on), else `name` """
        h = self.hiv
        return np.asarray(getattr(h, f'{name}_tm1' if hasattr(h, f'{name}_tm1') else name)[uids], float)

    def measure_cd4(self, uids, tail=False):
        cd4 = self.last_period('cd4', uids) if tail else np.asarray(self.hiv.cd4[uids], float)
        cd4 = np.maximum(cd4, 0)
        return (np.sqrt(cd4) + self.rng.normal(size=len(uids))*self.sp['sd_measured_cd4'])**2

    def measure_vl(self, uids):
        """ Dried blood spot (vm_format 2, 11667), in the tail: of last quarter's VL """
        p, r = self.sp, self.rng
        vl = self.last_period('vl', uids)
        plasma = np.maximum(0, vl + r.normal(size=len(uids))*0.22)
        return 0.5*vl + 0.5*plasma + p['vl_whb_offset'] + r.normal(size=len(uids))*(p['sd_vl_whb'] + p['decr_sd_vl_whb']*(4 - vl))

    def first_line(self, year):
        """ First-line regimen by year (9335-9346; flr = 2, TLD, from reg_option 120 in 2019.5) """
        return 1 if year < 2010.5 else 2 if year < 2019.5 else 3

    def second_line(self, codes, year):
        """ Second line from the failing regimen and year (9662-9790); 0 if none """
        out = np.zeros(len(codes), int)
        nn, dt = np.isin(codes, NNRTI), codes == 3
        has_zdv = codes == 1 # TDF not yet failed, so TDF is used
        if year < 2010.5:
            out[nn] = 4
        elif year < 2014:
            out[nn] = np.where(has_zdv[nn], 5, 4)
        elif year < 2019.5:
            out[nn] = np.where(has_zdv[nn], 7, 6) # 2018.75-2019.5 left PI-based (the SAS leaves the regimen unchanged there)
        else:
            out[nn] = 8
        if year >= 2015:
            out[dt] = 6 # TLD failed: TDF taken as failed, so ZDV with ATV/r
            out[codes == 8] = 7 # ZDV/3TC/DTG failed: TDF with ATV/r
        return out

    def start(self, uids, codes, restart=False):
        """ Start or restart ART through H, regimen by regimen code """
        for c in np.unique(codes):
            u = uids[codes == c]
            self.hiv.start_art(u, int(c))
        self.last_regimen[uids] = codes
        self.ti_tcur0[uids] = self.ti
        return

    def switch(self, uids, codes, failed=True):
        """ Through H: to the next line after failure, or a substitution of drugs (failed=False) """
        for c in np.unique(codes):
            self.hiv.switch_regimen(uids[codes == c], int(c), failed=failed)
        self.last_regimen[uids] = codes
        return

    def monitoring_strategy(self, year):
        """ art_monitoring_strategy (2410-2453, 2904): clinical (1) to 2016.25, then VL (150), or CD4 (8) from 2016.5 in runs
        without VL tests until reg_option 120 (2019.5) """
        if year < 2016.25:
            return 1
        if year >= 2016.5 and self.sp['cd4_monitoring'] and year < 2019.5:
            return 8
        return 150

    # The step
    def step(self):
        ti, p, r, ppl, hiv = self.ti, self.sp, self.rng, self.sim.people, self.hiv
        year = self.t.now('year')
        self.n_tests = 0
        res = dict(new_diagnoses=0, art_starts=0, restarts=0, interruptions=0, switches=0, vl_tests=0, vmmc=0)
        au = ppl.auids
        self.draw_new(au)
        age, female = ppl.age.raw[au], ppl.female.raw[au]
        infected = np.asarray(hiv.infected[au], bool)
        ev_adc = np.asarray(hiv.adc[au], bool)
        ev_tb = np.asarray(hiv.tb[au], bool)
        ev_who3 = np.asarray(hiv.who3[au], bool) & ~ev_tb # Non-TB WHO3
        tq = ti - 1 # Last quarter, whose tail this step's part 0 is

        # 0. Diagnoses in primary infection from last quarter's tests (8), then the tail of last quarter
        sw = self.netstate('sw', au).astype(bool)
        self.primary_diagnosis(au, infected, sw, res)
        self.ti_last_tb[au[ev_tb]] = tq
        self.tail(au, ev_adc, ev_tb | ev_who3, tq, year - 0.25, res)

        # 1. Policies by year
        if year < 2005.5:
            self.art_strategy[au] = 2
            self.hiv_mon_strategy[au] = 1
        for s, lo, hi, rate, mon in ((4, 2008, 2011.5, 'rate_ch_art_init_str_4', 2), (9, 2011.5, 2014, 'rate_ch_art_init_str_9', None),
                                     (10, 2014, 2016.5, 'rate_ch_art_init_str_10', None), (3, 2016.5, np.inf, 'rate_ch_art_init_str_3', 1)):
            q = r.random(len(au))
            if lo <= year < hi:
                adopt = au[(self.art_strategy.raw[au] != s) & (q < p[rate])]
                self.art_strategy[adopt] = s
                if mon is not None:
                    self.hiv_mon_strategy[adopt] = mon
        self.sw_programme(au, sw, year)
        if p['date_start_testing'] < year <= 2015: # Symptom-test rates rise to 2015 (2921-2924)
            m = p['incr_test_rate_sympt']
            self.rate_who4, self.rate_tb, self.rate_who3 = min(0.9, self.rate_who4*m), min(0.8, self.rate_tb*m), min(0.7, self.rate_who3*m)
        if p['date_start_testing'] <= year < 2015: # ANC attendance (2985-2988)
            self.prob_anc = min(0.975, np.fmax(self.prob_anc, 0.1) + p['rate_anc_inc'])
            if abs(year - 2014.75) < 1e-6:
                self.prob_anc_2015 = self.prob_anc
        elif year >= 2015:
            self.prob_anc = self.prob_anc_2015
        rate1, rater = self.test_rates(year, female)

        # Snapshots at the start of Synthesis's quarter (after primary diagnoses: those count as last quarter's)
        registd_tm1 = self.registd.raw[au].copy()
        lost_tm1 = self.lost.raw[au].copy()
        onart_tm1 = np.asarray(hiv.onart[au], bool)
        naive_tm1 = np.asarray(hiv.naive[au], bool)
        tested_tm1 = self.ti_last_test.raw[au] == ti - 1
        adult = age >= 15

        # 2. VMMC (3036-3141) and birth circumcision (3118-3131, 2083-2087)
        self.vmmc(au, age, female, infected, registd_tm1, tested_tm1, year, res)

        # 3. Partners since the last test; non-HIV symptoms (4285-4297)
        newp, ep = self.netstate('newp', au), self.netstate('ep', au)
        self.np_lasttest[au] = self.np_lasttest.raw[au] + ep + newp
        self.newp_lasttest[au] = self.newp_lasttest.raw[au] + newp
        s, u = r.random(len(au)), r.random(len(au))
        if year >= p['date_start_testing']:
            m = adult & (s < p['rate_non_hiv_symptoms']) & ~self.tested_now(au) & ~registd_tm1 & (u < (self.rate_who3 + self.rate_who4)/2)
            self.test(au[m])

        # 4. ANC (4508-4547)
        self.anc_testing(au, female)

        # 5. PrEP as coverage
        self.prep(au, age, female, sw, newp, ep, year)

        # 6. Self-testing (4720-4740)
        self_tested = np.zeros(len(au), bool)
        if p['rate_self_test'] > 0:
            w, us = r.random(len(au)), r.random(len(au))
            us = self.targeted(us, au, p['self_test_targeting'])
            ok = adult & (~self.hard_reach.raw[au] | (w < p['prob_self_test_hard_reach'])) & ~self.tested_now(au)
            last = self.ti_last_self_test.raw[au]
            self_tested = ok & (np.isnan(last) | (ti - last >= 1)) & (us < p['rate_self_test'])
            self.ti_last_self_test[au[self_tested]] = ti
            v, z = r.random(len(au)), r.random(len(au))
            self.test(au[self_tested & infected & (z < p['prob_pos_self_test_conf']) & (v < p['self_test_sens'])])

        # 7. SW 6-monthly and general testing (4751-4804)
        if year >= p['date_start_testing'] + 5.5:
            gate = adult & ~self.registd.raw[au] & ~self.tested_now(au) & ~self_tested
            last = self.ti_last_test.raw[au]
            swt = gate & sw & self.sw_test_6m.raw[au] & (np.isnan(last) | (ti - last >= 2))
            self.test(au[swt])
            ut = self.targeted(r.random(len(au)), au, p['test_targeting'])
            g = gate & ~self.hard_reach.raw[au]
            first = g & ~self.ever_tested.raw[au] & (ut < rate1)
            self.test(au[first])
            last = self.ti_last_test.raw[au]
            gap = {1: 4, 2: 2, 4: 1}[int(p['max_freq_testing'])]
            rep = g & self.ever_tested.raw[au] & (ti - last >= gap) & (ut < rater)
            self.test(au[rep])

        # 8. Symptom-triggered testing (8793-8808) and diagnosis (8818-8870)
        ti_inf = self.hivstate('ti_infected', au, np.nan).astype(float)
        chronic = infected & (ti_inf <= ti - 1)
        if year >= p['date_start_testing']:
            rate = np.where(ev_adc, self.rate_who4, np.where(ev_tb, self.rate_tb, np.where(ev_who3, self.rate_who3, 0.0)))
            sym = chronic & ~self.registd.raw[au] & ~self.tested_now(au) & (ev_adc | ev_tb | ev_who3) & (r.random(len(au)) < rate)
            self.test(au[sym])
        dx = chronic & self.tested_now(au) & ~registd_tm1 & (r.random(len(au)) < p['sens_vct'])
        res['new_diagnoses'] += int(dx.sum())
        self.diagnose(au[dx], ti)
        d = r.random(len(au))
        e = p['prob_loss_at_diag']*self.loss_diag_mult.raw[au]
        e = np.where(sw, np.minimum(1, e*self.sw_mult(au, 'loss')), e)
        recent_tb = ti - self.ti_last_tb.raw[au] <= 2
        plain = ~ev_adc & ~ev_who3 & ~recent_tb & ~onart_tm1
        newp_tm1 = self.netstate('newp_tm1', au)
        hn = p['higher_newp_less_engagement'] == 1
        lose = plain & ((d < e) | (hn & (newp_tm1 > 1) & (d < 1.5*e)))
        lose |= (ev_adc | ev_tb) & (d < p['prob_lossdiag_adctb'])
        lose |= ev_who3 & (d < p['prob_lossdiag_non_tb_who3e'])
        self.lose(au[dx & lose])

        # 9. Loss off ART, return, return in pregnancy under B+ (8893-8931)
        adhav = self.hivstate('adhav', au, 1.0).astype(float)
        band = np.where(adhav >= 0.8, 1.0, np.where(adhav >= 0.5, 1.5, 2.0))
        regd = self.registd.raw[au]
        lose = registd_tm1 & ~lost_tm1 & ~onart_tm1 & (r.random(len(au)) < p['rate_lost']*band)
        self.lose(au[lose])
        rr = p['rate_return']/np.where(hn & (newp_tm1 > 1), 1.5, 1.0)/np.where(adhav >= 0.8, 1, np.where(adhav >= 0.5, 2, 3))
        s = r.random(len(au))
        back = lost_tm1 & registd_tm1 & ((ev_adc & (s < p['prob_return_adc'])) | (s < rr))
        pregnant = self.popstate('pregnant', au)
        bplus = np.isin(self.art_strategy.raw[au], [3, 9, 10])
        back |= regd & pregnant & bplus & self.lost.raw[au]
        self.ret(au[back])
        returned = self.ti_return.raw[au] == ti

        # 10. CD4 while naive, 6-monthly once strategy 4 is adopted (8998-9006); CD4 is H's last quarter's
        visit = self.visit.raw[au]
        naive = np.asarray(hiv.naive[au], bool)
        lc = self.ti_latest_cm.raw[au]
        m = (self.hiv_mon_strategy.raw[au] == 2) & naive & visit & (np.isnan(lc) | (ti - lc > 1)) & (r.random(len(au)) < p['prob_cd4_meas_done'])
        self.cm0[au[m]] = self.measure_cd4(au[m])

        # 11. Initiation (9008-9095)
        if year >= p['art_intro_date']:
            self.initiate(au, naive_tm1 & self.visit.raw[au] & infected, pregnant, ev_adc, year, res)

        # 12. Interruption (9187-9263) and restart (9266-9330)
        self.interrupt(au, onart_tm1, sw, adhav, pregnant, res)
        self.restart(au, onart_tm1, returned, ev_adc, ev_who3, pregnant, year, res)

        # 13. Switch to second line (9416-9425) and regimen transitions by year (9500-9572)
        interrupted = self.ti_interrupt.raw[au] == ti
        on1 = onart_tm1 & ~interrupted & ~self.line2.raw[au]
        sw2 = on1 & self.vl_fail.raw[au] & self.visit.raw[au] & (r.random(len(au)) < p['pr_switch_line'])
        codes = self.second_line(self.last_regimen.raw[au[sw2]], year)
        ok = codes > 0
        uids = au[sw2][ok]
        self.switch(uids, codes[ok])
        self.line2[uids] = True
        self.ti_tcur0[uids] = ti
        res['switches'] += len(uids)
        self.transitions(au, onart_tm1 & ~interrupted, year)

        for k, v in res.items():
            self.results[k][ti] = v
        self.results.n_tests[ti] = self.n_tests
        return

    # Parts of the step
    def popstate(self, name, uids):
        pop = self.pop
        return np.asarray(getattr(pop, name)[uids], bool) if pop is not None and hasattr(pop, name) else np.zeros(len(uids), bool)

    def targeted(self, u, uids, targeting):
        """ Targeting by partners since the last test (4767-4768) """
        u = np.where(self.np_lasttest.raw[uids] <= 0, u*targeting, u)
        return np.where(self.newp_lasttest.raw[uids] >= 1, u/targeting, u)

    def test_rates(self, year, female):
        """ rate_1sttest, rate_reptest per person (2941-2966) """
        p = self.sp
        start, plateau, a = p['date_start_testing'] + 5.5, p['date_test_rate_plateau'], p['an_lin_incr_test']
        r1, rr = p['initial_rate_1sttest'], p['initial_rate_reptest']
        if year >= start:
            r1 = r1 + (min(year, plateau) - start)*a
            rr = rr + (min(year, plateau) - start)*a
        f = np.where(female, p['rr_testing_female'], 1.0)
        r1, rr = r1*f, rr*f
        if year >= 2022 and p['incr_test_year_i'] == 3:
            dec = (year - 2022)*a*p['fold_rate_decr_test_future']
            floor1 = p['initial_rate_1sttest'] + (min(2011, plateau) - start)*a
            floorr = p['initial_rate_reptest'] + (min(2011, plateau) - start)*a
            r1 = np.maximum(floor1, (p['initial_rate_1sttest'] + (min(year, plateau) - start)*a - dec)*f)
            rr = np.maximum(floorr, (p['initial_rate_reptest'] + (min(year, plateau) - start)*a - dec)*f)
        return r1, rr

    def sw_mult(self, uids, kind):
        """ Sex workers' interruption or loss-at-diagnosis factor, lower in the SW programme """
        p = self.sp
        base, eff = (p['sw_higher_int'], p['effect_sw_prog_int']) if kind == 'int' else (p['sw_higher_prob_loss_at_diag'], p['effect_sw_prog_lossdiag'])
        return base*np.where(self.sw_prog.raw[uids], eff, 1.0)

    def sw_programme(self, au, sw, year):
        """ Engagement in the SW programme (2697-2740) """
        p, r = self.sp, self.rng
        if not (p['sw_program'] and year >= p['date_sw_prog_intro']):
            return
        e, e2 = r.random(len(au)), r.random(len(au))
        inp = self.sw_prog.raw[au]
        join = au[sw & ~inp & (e < p['rate_engage_sw_program'])]
        leave = au[sw & inp & (e < p['rate_disengage_sw_program'])]
        self.sw_prog[join] = True
        self.sw_test_6m[join] = e2[sw & ~inp & (e < p['rate_engage_sw_program'])] < p['effect_sw_prog_6mtest']
        self.sw_prog[leave] = False
        self.sw_test_6m[leave] = False
        return

    def vmmc(self, au, age, female, infected, registd_tm1, tested_tm1, year, res):
        p, r = self.sp, self.rng
        # Birth circumcision, once per man from 3 months old
        men = au[~female & ~self.birth_circ_drawn.raw[au] & (age >= 0.25)]
        if len(men):
            pb = p['prob_birth_circ'] - (max(0, min(year, 2023) - 2012)*p['abs_decr_birth_circ'] if year > 2012 else 0)
            self.circumcised[men[r.random(len(men)) < pb]] = True
            self.birth_circ_drawn[men] = True
        pc = self.prob_circ(age, year)
        u, uc = r.random(len(au)), r.random(len(au))
        if year < p['mc_int']:
            return
        el = ~female & ~registd_tm1 & ~self.circumcised.raw[au] & ~self.hard_reach.raw[au] & (age < 50)
        hit = el & (u < pc)
        self.test(au[hit & ~tested_tm1])
        circ = hit & ~infected
        if p['test_link_circ']:
            circ |= el & tested_tm1 & (uc < p['test_link_circ_prob'])
        self.circumcised[au[circ]] = True
        res['vmmc'] += int(circ.sum())
        return

    def prob_circ(self, age, year):
        """ prob_circ by age and year (3036-3080); 0 outside the ages """
        p = self.sp
        c, mc, r13, r23 = p['circ_inc_rate'], p['mc_int'], p['rel_incr_circ_post_2013'], p['rel_incr_circ_post_2023']
        if year <= mc:
            return np.zeros(len(age))
        if year <= 2013:
            base = (year - mc)*c
        elif year <= 2019:
            base = (2013 - mc)*c + (year - 2013)*c*r13
        else:
            base = (2013 - mc)*c + (2019 - 2013)*c*r13
        if year <= 2023:
            f = np.select([(10 <= age) & (age < 20), (20 <= age) & (age < 30), (30 <= age) & (age < 50)], [1.0, p['circ_red_20_30'], p['circ_red_30_50']], 0.0)
        else:
            base += (min(year, 2030) - 2023)*c*r23
            f = np.select([(10 <= age) & (age < 14), (15 <= age) & (age < 20), (20 <= age) & (age < 30), (30 <= age) & (age < 50)],
                          [p['circ_red_10_14'], p['circ_inc_15_19'], p['circ_red_20_30'], p['circ_red_30_50']], 0.0)
        return np.minimum(base*f, 1)

    def anc_testing(self, au, female):
        p, r, ti = self.sp, self.rng, self.ti
        w = au[female]
        if not len(w) or self.pop is None:
            return
        preg = self.popstate('pregnant', w)
        tp = np.asarray(self.pop.ti_pregnant[w], float) if hasattr(self.pop, 'ti_pregnant') else np.full(len(w), float(ti))
        new = preg & (np.isnan(self.ti_preg.raw[w]) | (self.ti_preg.raw[w] != tp))
        self.ti_preg[w[new]] = tp[new]
        tpg = self.ti_preg.raw[w]
        start = tpg == ti
        a = r.random(len(w))
        self.anc[w[start]] = a[start] < np.nan_to_num(self.prob_anc, nan=-1)
        anc, regd = self.anc.raw[w], self.registd.raw[w]
        u = r.random(len(w))
        t = anc & ~regd & (((ti == tpg + 1) & (u < 0.5)) | ((ti == tpg + 2) & (u < p['prob_test_2ndtrim'])) | ((ti == tpg + 3) & (u < 0.1)))
        self.test(w[t])
        last = self.ti_last_test.raw[w]
        u = r.random(len(w))
        pd = (ti == tpg + 4) & ~self.registd.raw[w] & ~self.tested_now(w) & (ti - last >= 1) & (ti - last <= 3) & (u < p['prob_test_postdel'])
        self.test(w[pd])
        self.anc[w[ti > tpg + 3]] = False
        return

    def prep(self, au, age, female, sw, newp, ep, year):
        """ PrEP as coverage among the eligible (4590-4615) """
        p, r = self.sp, self.rng
        if year < p['date_prep_oral_intro']:
            return
        epdiag, epart, epi = (self.netstate(k, au).astype(bool) for k in ('epdiag', 'epart', 'epi'))
        if p['prep_any_strategy'] == 3: # r_prep kept while eligible
            rp = np.where(np.isnan(self.r_prep.raw[au]), r.random(len(au)), self.r_prep.raw[au])
            who = female & (15 <= age) & (age < 25)
        else:
            rp = r.random(len(au))
            who = female & (sw | ((15 <= age) & (age < 25)))
        part = (newp >= 1) | (epdiag & ~epart) | ((ep >= 1) & ~epart & ((rp < 0.05) | ((rp < 0.5) & epi)))
        elig = who & part & ~self.registd.raw[au]
        if p['prep_any_strategy'] == 3:
            self.r_prep[au] = np.where(elig, rp, np.nan)
        self.on_prep[au] = elig & ~self.hard_reach.raw[au] & (self.u_prep.raw[au] < linear(p['prep_cov'], year))
        return

    def primary_diagnosis(self, au, infected, sw, res):
        """ Tested last quarter and infected in its transmission, after the test: diagnosed in primary infection (8376-8400),
        as of last quarter; Synthesis's SW factor on loss at diagnosis is applied at infection (8357) and again at diagnosis """
        p, r, ti = self.sp, self.rng, self.ti
        ti_inf = self.hivstate('ti_infected', au, np.nan).astype(float)
        newinf = infected & (ti_inf == ti - 1)
        if p['prob_loss_at_diag'] > 0:
            s = au[newinf & sw]
            self.loss_diag_mult[s] = np.minimum(1, p['prob_loss_at_diag']*self.sw_mult(s, 'loss'))/p['prob_loss_at_diag']
        prim = newinf & (self.ti_last_test.raw[au] == ti - 1) & ~self.registd.raw[au] & (r.random(len(au)) < p['sens_primary_testtype3'])
        self.diagnose(au[prim], ti - 1)
        res['new_diagnoses'] += int(prim.sum())
        lose = prim & (r.random(len(au)) < np.minimum(1, p['prob_loss_at_diag']*self.loss_diag_mult.raw[au]))
        self.lose(au[lose])
        return

    def diagnose(self, uids, ti):
        self.registd[uids] = True
        self.ti_diag[uids] = ti
        self.visit[uids] = True
        self.lost[uids] = False
        first = uids[np.isnan(self.ti_first_visit.raw[uids])]
        self.ti_first_visit[first] = ti
        self.on_prep[uids] = False
        return

    def lose(self, uids):
        self.lost[uids] = True
        self.visit[uids] = False
        self.int_clinic_not_aw[uids] = False
        return

    def ret(self, uids):
        self.lost[uids] = False
        self.visit[uids] = True
        self.ti_return[uids] = self.ti
        return

    def initiate(self, au, cand, pregnant, ev_adc, year, res):
        """ First ART start by the person's guideline (9008-9095) """
        p, r, ti = self.sp, self.rng, self.ti
        strat, mon = self.art_strategy.raw[au], self.hiv_mon_strategy.raw[au]
        who4 = ~np.isnan(self.hivstate('dateaids', au, np.nan).astype(float))
        tb = ti - self.ti_last_tb.raw[au] <= 2 # TB in the last 6 months
        sick = who4 | tb
        cm = np.vstack([self.cm0.raw[au], self.cm1.raw[au], self.cm2.raw[au]])
        below = lambda x: np.any(cm < x, axis=0) # NaN (not measured) is never below
        u = r.random(len(au))
        u = np.where(sick, u/2, u)
        prob = cand & (u < p['pr_art_init'])
        start = (strat == 2) & sick & prob
        start |= (strat == 3) & cand & (np.where(pregnant, u/4, u) < p['pr_art_init'])
        start |= (strat == 4) & (mon == 2) & (below(200) | sick) & prob
        start |= np.isin(strat, [6, 9]) & (mon == 2) & (below(350) | sick) & cand
        start |= (strat == 10) & (mon == 2) & (below(500) | sick) & cand
        start |= np.isin(strat, [3, 9, 10]) & pregnant & cand
        uids = au[start]
        self.start(uids, np.full(len(uids), self.first_line(year)))
        self.ti_art[uids] = ti
        res['art_starts'] += len(uids)
        return

    def interrupt(self, au, onart_tm1, sw, adhav, pregnant, res):
        """ Interruption by choice and of supply, and loss after interrupting by choice (9187-9263) """
        p, r, ti = self.sp, self.rng, self.ti
        adh = self.hivstate('adh', au, 1.0).astype(float)
        tox = self.hivstate('c_tox', au, 0).astype(float) > 0
        base = p['rate_int_choice']*np.where(adh >= 0.8, 1.0, np.where(adh >= 0.5, 1.5, 2.0)*p['incr_rate_int_low_adh'])
        pi = base*np.where(tox, p['rr_int_tox'], 1.0)
        pi = np.where(pregnant, pi/100, pi)
        tcur = (ti - self.ti_tcur0.raw[au])*0.25
        pi = np.where(tcur >= 1, pi/2, pi)
        pi = np.where(sw, np.minimum(1, pi*self.sw_mult(au, 'int')), pi)
        if p['higher_newp_less_engagement'] == 1:
            pi = np.where(self.netstate('newp_tm1', au) > 1, pi*1.5, pi)
        choice = onart_tm1 & (r.random(len(au)) < pi)
        f = r.random(len(au))
        visit = self.visit.raw[au]
        supply = visit & onart_tm1 & ~choice & (r.random(len(au)) < p['prob_supply_interrupted'])
        can = onart_tm1 & visit & (self.ti_restart.raw[au] != ti - 1)
        stop = can & (choice | supply)
        uids = au[stop]
        self.hiv.stop_art(uids)
        self.ti_interrupt[uids] = ti
        self.interrupt_choice[au[stop & choice]] = True
        self.interrupt_supply[au[stop & supply]] = True
        self.int_clinic_not_aw[au[stop & choice]] = f[stop & choice] < p['clinic_not_aw_int_frac']
        band = np.where(adhav >= 0.8, 1.0, np.where(adhav >= 0.5, 1.5, 2.0))
        self.lose(au[stop & choice & (r.random(len(au)) < p['prob_lost_art']*band)])
        res['interruptions'] += len(uids)
        return

    def restart(self, au, onart_tm1, returned, ev_adc, ev_who3, pregnant, year, res):
        """ Restart after interrupting by choice or of supply (9266-9330), on the last regimen with that year's
        substitutions (everything to TLD under reg_option 104) """
        p, r, ti = self.sp, self.rng, self.ti
        tint = self.ti_interrupt.raw[au]
        ok = ~onart_tm1 & self.visit.raw[au] & (ti - tint >= 2) & ~self.lost.raw[au] # toffart_tm1 > 0, not interrupted now
        va = self.ti_v_alert.raw[au]
        kind = self.alert_kind(au)
        after = va > tint
        rate = p['rate_restart']*np.where(((kind == 1) & (ti - va <= 2) & after) | ((kind == 2) & after), 10, 1)
        rate = rate*np.where(ev_who3, 3, 1)*np.where(ev_adc, 5, 1)*np.where(pregnant, 3, 1)
        rate = np.where(returned, 1, rate)
        d = r.random(len(au))
        ch = ok & self.interrupt_choice.raw[au] & (d < rate)
        su = ok & self.interrupt_supply.raw[au] & (d < p['prob_supply_resumed'])
        go = ch | su
        uids = au[go]
        codes = self.last_regimen.raw[uids].copy()
        if year >= 2021 and p['reg_option_104']:
            codes[:] = 3
        self.start(uids, codes, restart=True)
        self.ti_restart[uids] = ti
        self.interrupt_choice[uids] = False
        self.interrupt_supply[uids] = False
        self.int_clinic_not_aw[uids] = False
        res['restarts'] += len(uids)
        return

    def transitions(self, au, on, year):
        """ Regimen substitutions for people on ART (9500-9572): ZDV to TDF in 2010.5-2012.5 on first line not failed;
        everyone to TLD from 2021 (reg_option 104), PI-based second line only if DTG hasn't failed """
        ti = self.ti
        codes = self.last_regimen.raw[au]
        new = codes.copy()
        if 2010.5 <= year < 2012.5:
            m = on & (codes == 1) & ~self.vl_fail.raw[au] & ~self.line2.raw[au]
            new[m] = 2
        if year >= 2021 and self.sp['reg_option_104']:
            done = self.transition_done.raw[au]
            nn = on & np.isin(codes, NNRTI) & ~done
            new[nn] = 3
            self.transition_done[au[nn]] = True
            self.ti_transition[au[nn]] = ti
            nn1 = nn & (codes == 1)
            new[nn1] = 8 # EFV to DTG keeps ZDV (9512-9524)
            fd = self.failed_dtg.raw[au]
            pi = on & np.isin(codes, PI) & self.line2.raw[au]
            new[pi & ~fd] = 3 # PI to DTG, ZDV to TDF (9553-9567)
            new[pi & fd & (codes == 4)] = 5
            new[pi & fd & (codes == 6)] = 7
        ch = new != codes
        self.switch(au[ch], new[ch], failed=False)
        return

    def tail(self, au, ev_adc, ev_who3_any, tq, year, res):
        """ Last quarter's tail: clinical failure, VL or CD4 monitoring, CD4 on entering care; then the measured-CD4 history
        moves on a quarter """
        p, r = self.sp, self.rng
        if tq < 0:
            return
        hiv = self.hiv
        self.year_tq = year
        strat = self.monitoring_strategy(year)
        on = np.asarray(hiv.onart[au], bool) # H's state over Synthesis's quarter tq
        line1 = on & ~self.line2.raw[au]
        tcur = (tq - self.ti_tcur0.raw[au])*0.25
        since_art = tq - self.ti_art.raw[au]
        nf = ~self.vl_fail.raw[au]
        cna = self.int_clinic_not_aw.raw[au]
        visit = self.visit.raw[au]
        fail = np.zeros(len(au), bool)

        # Clinical monitoring (strategy 1): WHO3 after a WHO3 in the last year, or WHO4, after a year on first line (12466-12630)
        if strat == 1:
            elig = ((line1 & (tcur >= 1)) | (cna & (since_art >= 4))) & nf
            lw = self.ti_last_who3.raw[au]
            f3 = ev_who3_any & elig & (tq - lw > 0) & (tq - lw < 4) & (r.random(len(au)) < p['prob_who3_diagnosed'])
            f4 = ev_adc & elig & (r.random(len(au)) < p['prob_who4_diagnosed'])
            fail |= f3 | f4
        upd = ev_who3_any & line1 & (tcur >= 1) & nf
        self.ti_last_who3[au[upd]] = tq

        # VL monitoring (strategy 150, 11655-11700)
        vm = np.full(len(au), np.nan)
        if strat == 150:
            restart = self.ti_restart.raw[au]
            trn = self.ti_transition.raw[au]
            elig = visit & (line1 | cna) & nf & (restart != tq) & (restart != tq - 1) & (np.isnan(trn) | (tq - trn >= 2))
            last, se, conf = self.ti_last_vm.raw[au], self.ti_vl_switch_eval.raw[au], self.ti_conf_vm.raw[au]
            due = ((since_art >= 2) & np.isnan(last)) | (since_art == 4) | (tq - last >= 4)
            due |= (tq - se >= 1) & (tq - se <= 4) & (np.isnan(conf) | (tq - conf >= 4))
            due &= elig
            done = due & (r.random(len(au)) < p['prob_vl_meas_done'])
            uids = au[done]
            vm[done] = self.measure_vl(uids)
            res['vl_tests'] += len(uids)
            self.ti_conf_vm[au[done & (tq - se >= 1) & (tq - se <= 4)]] = tq
            high = done & (vm > np.log10(p['vl_threshold']))
            new_eval = high & (np.isnan(se) | (tq - last >= 5))
            self.ti_vl_switch_eval[au[new_eval]] = tq
            self.alert(au[high], tq)
            # Failure: a confirmation test last quarter above the threshold (lab results a quarter later)
            fail |= elig & (tq - self.ti_conf_vm.raw[au] == 1) & (self.value_last_vm.raw[au] > np.log10(p['vl_threshold']))
            self.ti_last_vm[au[done]] = tq
            self.value_last_vm[au[done]] = vm[done]

        # CD4 monitoring (strategy 8, 11466-11500)
        if strat == 8:
            elig = visit & (line1 | cna) & nf
            since_cm = tq - self.ti_latest_cm.raw[au]
            for lo, hi, gap, thr in ((12, np.inf, 2, 200), (4, 12, 3, 100)):
                due = elig & (since_art >= lo) & (since_art < hi) & (np.isnan(since_cm) | (since_cm >= gap)) & (r.random(len(au)) < p['prob_cd4_meas_done'])
                self.cm0[au[due]] = self.measure_cd4(au[due], tail=True)
                low = due & (self.cm0.raw[au] < thr)
                conf = low & (r.random(len(au)) < p['prob_cd4_meas_done'])
                c2 = np.full(len(au), np.nan)
                c2[conf] = self.measure_cd4(au[conf], tail=True)
                fail |= conf & (c2 < thr)

        fails = au[fail]
        self.vl_fail[fails] = True
        self.failed_dtg[fails[np.isin(self.last_regimen.raw[fails], DTG)]] = True

        # CD4 on entering care, returning, or VL > 1000 (11963-11967)
        if p['cm_1stvis_return_vlmg1000']:
            m = (self.ti_first_visit.raw[au] == tq) | (self.ti_return.raw[au] == tq) | (vm > np.log10(p['vl_threshold']))
            m &= np.isnan(self.cm0.raw[au]) & np.asarray(hiv.infected[au], bool)
            self.cm0[au[m]] = self.measure_cd4(au[m], tail=True)

        # End of the quarter: latest CD4, then the history moves on
        m = ~np.isnan(self.cm0.raw[au])
        self.ti_latest_cm[au[m]] = tq
        self.cm2[au] = self.cm1.raw[au]
        self.cm1[au] = self.cm0.raw[au]
        self.cm0[au] = np.nan
        return

    def alert(self, uids, tq):
        """ A first VL > 1000 (date_v_alert, set once): adherence held at 0.9 for 6 months or for good, for those whose
        draw says so (2005-2013, 9902-9909). `until` is the calendar year of the last Synthesis quarter boosted """
        first = uids[np.isnan(self.ti_v_alert.raw[uids])]
        self.ti_v_alert[first] = tq
        if hasattr(self.hiv, 'alert_resp'): # H owns the response (its draw, its adhav change; core_interfaces.md)
            self.hiv.boost_adherence(first)
            return
        kind = self.v_alert_kind.raw[first] # An H without its own response: this module's draw, on H's clock (now + 0.5)
        y = self.t.now('year')
        if np.any(kind == 1):
            self.hiv.boost_adherence(first[kind == 1], y + 0.5)
        if np.any(kind == 2):
            self.hiv.boost_adherence(first[kind == 2], np.inf)
        return

    def alert_kind(self, uids):
        """ Each one's response to a VL alert (0 none, 1 six months, 2 permanent): H's `alert_resp` if it has one """
        if hasattr(self.hiv, 'alert_resp'):
            return np.asarray(self.hiv.alert_resp.raw[uids], int)
        return self.v_alert_kind.raw[uids]

    def prep_factor(self, uids):
        """ Acquisition multiplier for transmission (6339): 1 − adh × prep_oral_efficacy on PrEP, with a fixed PrEP
        adherence `prep_adh` (placeholder) """
        p = self.sp
        return np.where(self.on_prep.raw[uids], 1 - p['prep_adh']*p['prep_oral_efficacy'], 1.0)

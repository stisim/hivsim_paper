"""
Synthesis′ population (docs/synthesis/core_interfaces.md, "Population"): HIV Synthesis's closed cohort, other-cause
deaths, pregnancy and breastfeeding, at Malawi settings. Line numbers are those of the target code,
`hiv_synthesis_MLW21Jan25.sas` (`MLW`), unless `core` (UCL/hiv-modelling `hiv_synthesis.sas`) is named.

**People not yet 15 don't exist.** Synthesis creates `population` = 100,000 people at the start with ages −75 to +65 from
its Malawi `inc` table (MLW 1400-1415, 1453-1468), rounded to 0.25 and keeping those aged −74 or more (1470-1476, so
about 1.5% of the draw is dropped). Below 15 only their age changes (3366, `goto xx55`): no deaths, so entry at 15 is
already net of child mortality, and nothing else reads them. Here the cohort is drawn when SynthPop is made; the sim
starts with those 15 and over (`n_start`, the sim's `n_agents`, set by `components.make_sim`) and each later one is
added (`people.grow`) at the step in which they reach 15. So every agent is an adult, and no other module (and no
Starsim result) needs to know about inactive people; the entry schedule is fixed by the draw, as in Synthesis.
Person-level traits drawn at the start in Synthesis (sex, `low_preg_risk`, ...) are drawn at entry here, which is
the same in distribution.

**Ages.** Synthesis adds 0.25 at the top of every step, the first included (2240), so in its step k (k = 0 at
`caldate1`) a person's age is their drawn age + 0.25(k + 1). Starsim ages people at the end of each step, so the
agents start at the drawn age + 0.25, and someone drawn at age a enters in step 4(15 − a) − 1 aged exactly 15.

**Other-cause deaths** (HIV-negative 13173-13256, HIV-positive inside the HIV section 12774-12836): an annual rate by
sex and 5-year age band, probability 1 − exp(−dt·rate) per step.
- In MLW21Jan25 the table is constant: SA 1997 rates, × 0.97 (40-49) or × 0.90 (50+) to remove CVD deaths, and in
  HIV-negative people × 0.93 to remove non-HIV TB deaths (modelled separately, in HIV-negatives only). The HIV-positive
  table has no × 0.93 (12777-12809). `ac_table='core'` uses core's version instead (core 13721-13800: linear from the
  1989 values to GBD 2019, constant after 2019, and extrapolated back before 1989), which MLW21Jan25 doesn't have.
- × `fold_change_ac_death_rate_m/w` (= 1, 324), and × every other module's `rel_death_other(uids)` (the disease's
  HIV-positive multipliers, e.g. `rr_non_aids_death_hiv_off_art`; an intervention's PrEP `rr_mort_tdf_prep`).
- The causes Synthesis took out of the table are kept as competing deaths (each can be switched off): non-HIV TB in
  HIV-negatives (13286-13310: incidence `non_hiv_tb_risk` per step, diagnosed early with `non_hiv_tb_prob_diag_e`,
  death `non_hiv_tb_death_risk` × `rel_rate_death_tb_diag_e` if early), CVD (13279-13284: by age, sex and systolic
  blood pressure, which rises by 1 mmHg with probability `prob_sbp_increase` per step, 3199-3209, from the age-banded
  values of 1777-1799, or 115 at 15), and COVID (13258-13277: 20% a step infected in 2020.25-2021.75, once each).
  Not kept: anti-hypertensive treatment (so blood pressure is a little high late on), the toxicity terms (`c_neph`,
  `c_lac`, 12812) and the dolutegravir/TAF terms (12824-12826, the disease's to give through `rel_death_other`).
- All deaths go through `people.request_death`, so HIV's deaths compete in the same step. Synthesis draws HIV death
  first and other causes only in survivors; the probability of dying is the same, only the attribution between
  causes in the same step differs.

**Pregnancy** (3160-3182, 4479-4510, 4549-4559): only women with a condomless partner this step: per step
`prob_pregnancy` = `prob_pregnancy_base` × an age factor (by age at the start of the step) with a long-term partner
(`ep` = 1), × `fold_tr_newp` per new partner (`newp`), read from the network `synth_partners`. One draw covers the
long-term partner and a single new partner together; with `newp` ≥ 2 there are `newp` − 1 further draws (the loop
starts at partner 2, 4490-4496), followed as read (to clarify with UCL whether a draw per partner is intended). ÷ 5 once she wants no more children (`rate_want_no_more_children` a step
from 25 to 54), 0 at 10 or more children, and 0 for the 5% with `low_preg_risk`. None in the first 3 steps (`t ge 4`).
Pregnancy lasts 3 steps (`pregnant`), the birth is in the 4th, and the next conception is possible from the 6th (the
start date is cleared only after the conception check, and a birth blocks the step after it). No child agents: births
are counted (`mothers` holds the women giving birth in this step, for MTCT in the disease). Initial parity by age
(1478-1506). There is no time trend and no effect of HIV on fertility; with `inc_cat` = 5 (Malawi) no fertility
multiplier applies (956-958).

Conception reads the network's partners of this step, so it runs after the networks: in `SynthConception`, an
intervention whose step calls `SynthPop.step_pregnancy()`; put it before any intervention that reads pregnancy.
The states stay on SynthPop.

**Breastfeeding** (4561-4573) starts at birth; it stops with probability `prob_stop_breastfeeding_yr1` a step in the
first year and `_yr2` in the second, and at 2 years. In MLW21Jan25 the `_yr2` line samples `_yr1` again (199), so
`_yr1` is drawn from {0.07, 0.13, 0.20} and `_yr2` is not assigned a value in the files we have: nobody stops in year
2 before 2 years (to clarify with UCL: is `_yr2` set elsewhere?). Followed by default (`pars.sample()` or `sample_pop_pars()` give that); set `prob_stop_breastfeeding_yr2` to a number to change it.
"""
import numpy as np
import starsim as ss

__all__ = ['POP_PARS', 'sample_pop_pars', 'draw_cohort', 'ac_rate', 'SynthPop', 'SynthConception']

# The population's parameters with their SAS names (MLW line). Values that Synthesis draws per run are lists of
# (values, probabilities) or a callable of a numpy Generator; sample_pop_pars() draws them.
POP_PARS = dict(
    population             = 100_000,     # 17
    caldate1               = 1984,        # malawi_parameters.sas (core: 1989)
    inc_cat                = 5,           # malawi_parameters.sas
    lowest_age_at_start    = -74,         # 1473-1476 (caldate1 = 1984)
    can_be_pregnant        = 0.95,        # 182 (low_preg_risk = 1 for the other 5%, 1809-1812)
    fold_preg1524          = 2.0,         # 183
    fold_preg2534          = 1.9,         # 184 (35-44: 1)
    fold_preg4554          = 0.2,         # 185
    fold_preg5564          = 0.0,         # 186
    rate_want_no_more_children = 0.005,   # 188, per step
    prob_pregnancy_base    = lambda rng: round(0.06 + rng.random()*0.05, 3), # 191, rounded at 959; × 1 for inc_cat 5 (956-958)
    prob_stop_breastfeeding_yr1 = ([0.07, 0.13, 0.20], None), # 196 then 199: the yr2 line samples into yr1
    prob_stop_breastfeeding_yr2 = np.nan, # 198-199: not assigned (missing)
    fold_tr_newp           = ([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1/0.8, 1/0.6, 1/0.4], None), # 289; the network's too
    fold_change_ac_death_rate_m = 1.0,    # 324
    fold_change_ac_death_rate_w = 1.0,    # 324
    rel_rate_death_tb_diag_e = ([0.50, 0.67, 0.80], None), # 347
    cov_death_risk_mult    = ([1, 2, 3], [0.8, 0.1, 0.1]), # 902
    prob_sbp_increase      = 0.10,        # 911
    effect_sbp_cvd_death   = 0.05,        # 936
    effect_gender_cvd_death = 0.4,        # 938
    effect_age_cvd_death   = 0.03,        # 940
    base_cvd_death_risk    = 0.00002,     # 942
    non_hiv_tb_risk        = 0.0005,      # 946
    non_hiv_tb_death_risk  = 0.3,         # 947
    non_hiv_tb_prob_diag_e = 0.5,         # 948
)

# Malawi's inc table (1400-1415): the share of the cohort in each 10-year band of age at the start, −75 to 65
INC_MALAWI = np.array([0.17252, 0.15514, 0.13775, 0.12036, 0.10316, 0.09117, 0.06499, 0.04829, 0.03753, 0.02350,
                       0.01554, 0.01205, 0.00821, 0.00979])
INC_LOWER = np.arange(-75, 65, 10) # 1453-1468

# Other-cause death rates per year by 5-year band 15-19 ... 85+ (MLW 12777-12809 and 13201-13233 without the × 0.93)
AC_MLW = np.array([
    [0.00200, 0.00320, 0.00580, 0.00750, 0.00800, 0.01000*0.97, 0.01200*0.97, 0.01900*0.90, 0.02500*0.90, 0.03500*0.90,
     0.04500*0.90, 0.05500*0.90, 0.06500*0.90, 0.10000*0.90, 0.4000*0.90], # men
    [0.00150, 0.00280, 0.00400, 0.00400, 0.00420, 0.00550*0.97, 0.00750*0.97, 0.01100*0.90, 0.01500*0.90, 0.02100*0.90,
     0.03000*0.90, 0.03800*0.90, 0.05000*0.90, 0.07000*0.90, 0.15000*0.90], # women
])
TB_FACTOR = 0.93 # 13179-13183: non-HIV TB taken out of the HIV-negative table
# core 13723-13762: change per year from 1989 to 2019 (rate = 1989 value − slope × (year − 1989)), and 13766-13800, GBD 2019
AC_CORE_SLOPE = np.array([
    [0.000024, 0.000044, 0.000118, 0.000159, 0.000153, 0.000166, 0.000174, 0.000252, 0.000287, 0.000368, 0.000379,
     0.000224, -0.000100, -0.000035, 0.007056],
    [0.000023, 0.000057, 0.000087, 0.000075, 0.000064, 0.000074, 0.000103, 0.000127, 0.000153, 0.000179, 0.000249,
     0.000125, 0.000002, -0.000316, 0.000415],
])
AC_GBD2019 = np.array([
    [0.00128, 0.00189, 0.00226, 0.00274, 0.00342, 0.00472, 0.00643, 0.00954, 0.01388, 0.02045, 0.02913, 0.04279,
     0.06150, 0.09105, 0.14833],
    [0.00081, 0.00110, 0.00139, 0.00175, 0.00229, 0.00310, 0.00419, 0.00608, 0.00891, 0.01353, 0.01953, 0.03046,
     0.04494, 0.07249, 0.12256],
])

# Initial parity of women 15+ by age (1478-1506): cumulative probabilities and the numbers of children
PARITY = [ # (lower age, cumulative probabilities, values)
    (15, [0.72, 0.93, 0.99, 1.0], [0, 1, 2, 3]),
    (25, [0.25, 0.55, 0.81, 0.93, 0.98, 0.99, 1.0], [0, 1, 2, 3, 4, 5, 6]),
    (35, [0.11, 0.24, 0.50, 0.71, 0.85, 0.92, 0.96, 0.98, 0.99, 1.0], [0, 1, 2, 3, 4, 5, 6, 7, 8, 10]),
    (45, [0.11, 0.21, 0.42, 0.62, 0.76, 0.86, 0.92, 0.96, 0.98, 1.0], [0, 1, 2, 3, 4, 5, 6, 7, 8, 10]),
]
# Systolic blood pressure at the start by age (1777-1799)
SBP_VALUES = np.arange(115, 186, 10)
SBP_INIT = [ # (lower age, probabilities of 115, 125, ... 185)
    (15, [0.40, 0.40, 0.20]),
    (25, [0.20, 0.50, 0.30]),
    (35, [0.20, 0.25, 0.15, 0.15, 0.15, 0.05, 0.04, 0.01]),
    (45, [0.20, 0.15, 0.15, 0.15, 0.15, 0.10, 0.08, 0.02]),
    (55, [0.15, 0.15, 0.15, 0.15, 0.15, 0.10, 0.10, 0.05]),
    (65, [0.10, 0.10, 0.10, 0.15, 0.15, 0.15, 0.15, 0.10]),
]
# COVID death risk per infection by age (13262-13269)
COVID_AGES = np.array([15, 20, 30, 40, 50, 60, 70, 80])
COVID_RISK = np.array([0.0001, 0.0003, 0.0008, 0.0016, 0.006, 0.019, 0.043, 0.078])


def sample_pop_pars(rng):
    """ One run's draw of POP_PARS (the population's part of `pars.sample()`, for when pars.py isn't there) """
    out = {}
    for k, v in POP_PARS.items():
        if callable(v):
            v = v(rng)
        elif isinstance(v, tuple):
            vals, p = v
            v = vals[rng.choice(len(vals), p=p)]
        out[k] = v
    return out


def draw_cohort(n, rng, lowest=POP_PARS['lowest_age_at_start']):
    """ Ages at `caldate1` of Synthesis's Malawi cohort of `n` (1417-1476): a band from the inc table, uniform within
    it, rounded to 0.25; those below `lowest` are dropped, so fewer than `n` come back """
    band = np.minimum(np.searchsorted(np.cumsum(INC_MALAWI), rng.random(n), side='right'), len(INC_MALAWI) - 1)
    age = np.round((INC_LOWER[band] + 10*rng.random(n))*4)/4
    return age[age >= lowest]


def ac_rate(age, female, year, hivpos=None, table='MLW21Jan25'):
    """ The other-cause death rate per year (before fold_change and other modules' multipliers): the table for each
    age, sex and the year, × 0.93 for those not HIV-positive """
    band = np.clip(((np.asarray(age) - 15)//5).astype(int), 0, 14)
    sex = np.asarray(female).astype(int)
    if table == 'MLW21Jan25':
        rate = AC_MLW[sex, band]
    elif table == 'core':
        rate = AC_GBD2019[sex, band] if year >= 2019 else AC_MLW[sex, band] - AC_CORE_SLOPE[sex, band]*(year - 1989)
    else:
        raise ValueError(f'unknown table {table!r}')
    tb = TB_FACTOR if hivpos is None else np.where(hivpos, 1.0, TB_FACTOR)
    return rate*tb


class SynthPop(ss.Demographics):
    """
    Synthesis's closed cohort, other-cause deaths, pregnancy and breastfeeding (see the module's docstring)

    Args:
        pars (dict): one run's parameters by SAS name (`pars.sample()` or `sample_pop_pars()`); missing ones are drawn
            from POP_PARS
        n (int): the cohort (Synthesis's `population`)
        seed (int): seeds the cohort draw, made here so that the sim can start with the right number of agents
        ac_table (str): 'MLW21Jan25' (constant, the target) or 'core' (1989 → GBD 2019)
        cvd, non_hiv_tb, covid (bool): keep these competing deaths
    """
    def __init__(self, pars=None, n=None, seed=0, ac_table='MLW21Jan25', cvd=True, non_hiv_tb=True, covid=True,
                 name='synthpop', **kwargs):
        super().__init__(name=name, **kwargs)
        rng = np.random.default_rng([seed, 1])
        p = sample_pop_pars(rng)
        p.update(pars or {})
        self.sp = p # The SAS parameters (`self.pars` is Starsim's)
        self.ac_table = ac_table
        self.causes = dict(cvd=cvd, non_hiv_tb=non_hiv_tb, covid=covid) # Competing deaths kept
        self.n_cohort = int(n or p['population'])
        self.age0 = draw_cohort(self.n_cohort, rng, p['lowest_age_at_start'])
        self.entry_ti = (4*(15 - self.age0) - 1).astype(int) # The step in which each reaches 15 (≤ 0: there at the start)
        self.n_start = int((self.entry_ti <= 0).sum())
        self.define_states(
            ss.BoolArr('pregnant', default=False),
            ss.FloatArr('ti_pregnant'),      # Step of conception (dt_start_pregn), until it is cleared
            ss.FloatArr('ti_birth'),         # Step of the last birth (dt_lastbirth)
            ss.BoolArr('breastfeeding', default=False),
            ss.FloatArr('parity', default=0.0), # cum_children
            ss.BoolArr('want_no_more', default=False),
            ss.BoolArr('low_preg_risk', default=False),
            ss.FloatArr('sbp'),
            ss.BoolArr('prev_covid', default=False),
            ss.BoolArr('non_hiv_tb', default=False), # A non-HIV TB event in this step (HIV-negatives)
            ss.FloatArr('ti_entered'),
        )
        self.mothers = self.new_pregnant = ss.uids() # Women giving birth / conceiving in this step
        self.counts = {}
        self._warned = False
        return

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng([sim.pars.rand_seed, 2])
        return

    def init_results(self):
        super().init_results()
        res = [('entries', 'Entries at 15'), ('deaths_other', 'Other-cause deaths'), ('deaths_cvd', 'CVD deaths'),
               ('deaths_tb', 'Non-HIV TB deaths'), ('deaths_covid', 'COVID deaths'), ('new_pregnancies', 'New pregnancies'),
               ('births', 'Births (no child agents)')]
        self.define_results(*[ss.Result(k, dtype=int, scale=True, kind='flow', label=l) for k, l in res],
                            ss.Result('n_pregnant', dtype=int, scale=True, label='Pregnant'),
                            ss.Result('n_breastfeeding', dtype=int, scale=True, label='Breastfeeding'))
        return

    def init_post(self):
        super().init_post()
        ppl = self.sim.people
        uids = ppl.auids
        if len(uids) != self.n_start:
            raise ValueError(f'SynthPop needs the sim to start with n_agents={self.n_start} (the cohort aged 15+), not {len(uids)}')
        age0 = np.sort(self.age0[self.entry_ti <= 0])
        ppl.age[uids] = age0 + self.t.dt_year # See "Ages" above
        self.ti_entered[uids] = 0
        self._init_traits(uids)
        female = uids[ppl.female.raw[uids]]
        a0 = ppl.age.raw[female] - self.t.dt_year
        parity = np.full(len(female), np.nan) # Women aged 14.75 at the start have none until step 2 sets 0
        for i, (lo, cum, vals) in enumerate(PARITY):
            hi = PARITY[i+1][0] if i + 1 < len(PARITY) else np.inf
            m = (a0 >= lo) & (a0 < hi)
            parity[m] = np.array(vals)[np.searchsorted(cum, self.rng.random(m.sum()), side='right').clip(max=len(vals)-1)]
        self.parity[female] = np.nan_to_num(parity)
        age = ppl.age.raw[uids] - self.t.dt_year
        sbp = np.full(len(uids), 115.0)
        for i, (lo, p) in enumerate(SBP_INIT):
            hi = SBP_INIT[i+1][0] if i + 1 < len(SBP_INIT) else np.inf
            m = (age >= lo) & (age < hi)
            sbp[m] = SBP_VALUES[:len(p)][self.rng.choice(len(p), size=m.sum(), p=np.array(p)/np.sum(p))]
        self.sbp[uids] = sbp
        self.schedule = np.bincount(self.entry_ti[self.entry_ti > 0], minlength=1) # Entrants by step
        return

    def _init_traits(self, uids):
        self.low_preg_risk[uids] = self.rng.random(len(uids)) > self.sp['can_be_pregnant']
        return

    # --- The step: entry, then deaths ---
    def step(self):
        ppl, ti = self.sim.people, self.ti
        self.counts = dict.fromkeys(['entries', 'deaths_other', 'deaths_cvd', 'deaths_tb', 'deaths_covid', 'new_pregnancies', 'births'], 0)
        if 0 < ti < len(self.schedule) and self.schedule[ti]:
            new = ppl.grow(int(self.schedule[ti]), age=np.full(self.schedule[ti], 15.0))
            self.ti_entered[new] = ti
            self.sbp[new] = 115.0
            self._init_traits(new)
            self.counts['entries'] = len(new)
        self.step_deaths()
        return

    def rel_death(self, uids):
        """ The product of other modules' `rel_death_other(uids)` (the disease's HIV-positive multipliers, PrEP's) """
        rel = np.ones(len(uids))
        for mod in self.sim.modules:
            f = getattr(mod, 'rel_death_other', None)
            if mod is not self and callable(f):
                rel = rel*np.asarray(f(uids), dtype=float)
        return rel

    def hivpos(self, uids):
        hiv = self.sim.diseases.get('hiv') if hasattr(self.sim.diseases, 'get') else None
        if hiv is None or not hasattr(hiv, 'infected'):
            return np.zeros(len(uids), dtype=bool)
        return np.asarray(hiv.infected.raw[uids], dtype=bool)

    def step_deaths(self):
        ppl, rng, sp = self.sim.people, self.rng, self.sp
        uids = ppl.auids
        age, female = ppl.age.raw[uids], ppl.female.raw[uids]
        year = self.t.now('year')
        hivpos = self.hivpos(uids)
        dt = self.t.dt_year

        # Blood pressure (3199-3209): 115 up to 15.25, then +1 with probability prob_sbp_increase (÷1.5 per 20 mmHg
        # above 140; the 180+ line reads `abp`, which we don't find assigned, so 180+ rises at the full rate, as read; to clarify with UCL)
        sbp = self.sbp.raw[uids]
        sbp = np.where(age <= 15.25 + 1e-9, 115.0, sbp)
        a = rng.random(len(uids))
        a = np.where((sbp >= 140) & (sbp < 160), a/1.5, np.where((sbp >= 160) & (sbp < 180), a/1.5**2, a))
        sbp = sbp + (a < sp['prob_sbp_increase'])
        self.sbp[uids] = sbp

        # Other causes
        rate = ac_rate(age, female, year, hivpos, self.ac_table)
        rate = rate*np.where(female, sp['fold_change_ac_death_rate_w'], sp['fold_change_ac_death_rate_m'])*self.rel_death(uids)
        dead = rng.random(len(uids)) < 1 - np.exp(-dt*rate)
        causes = [('deaths_other', dead)]

        if self.causes['covid']: # 13258-13277
            inf = ~self.prev_covid.raw[uids] & (rng.random(len(uids)) < 0.2) & (2020.25 <= year < 2021.75)
            self.prev_covid[uids[inf]] = True
            risk = COVID_RISK[np.searchsorted(COVID_AGES, age, side='right') - 1]*sp['cov_death_risk_mult']
            causes.append(('deaths_covid', inf & (rng.random(len(uids)) < risk)))
        if self.causes['cvd']: # 13279-13284, per step
            risk = sp['base_cvd_death_risk']*np.exp((age - 15)*sp['effect_age_cvd_death'] + sp['effect_gender_cvd_death']*female
                                                    + (sbp - 115)*sp['effect_sbp_cvd_death'])
            causes.append(('deaths_cvd', rng.random(len(uids)) < risk))
        if self.causes['non_hiv_tb']: # 13286-13310, HIV-negatives
            tb = ~hivpos & (rng.random(len(uids)) < sp['non_hiv_tb_risk'])
            self.non_hiv_tb[uids] = tb
            early = rng.random(len(uids)) < sp['non_hiv_tb_prob_diag_e']
            risk = sp['non_hiv_tb_death_risk']*np.where(early, sp['rel_rate_death_tb_diag_e'], 1.0)
            causes.append(('deaths_tb', tb & (rng.random(len(uids)) < risk)))

        gone = np.zeros(len(uids), dtype=bool)
        for key, d in causes: # Counted by the first cause in Synthesis's order
            d = d & ~gone
            self.counts[key] = int(d.sum())
            gone |= d
        ppl.request_death(uids[gone], cause=self)
        return

    # --- Pregnancy and breastfeeding, after the networks (SynthConception) ---
    def partners(self, uids):
        """ This step's `ep` and `newp` from the network `synth_partners` (zeros without one) """
        net = self.sim.networks.get('synth_partners') if hasattr(self.sim.networks, 'get') else None
        if net is None:
            if not self._warned:
                ss.warn('SynthPop: no synth_partners network, so nobody becomes pregnant')
                self._warned = True
            z = np.zeros(len(uids))
            return z, z
        ep = np.nan_to_num(np.asarray(net.ep.raw[uids], dtype=float))
        newp = np.nan_to_num(np.asarray(net.newp.raw[uids], dtype=float))
        return ep, newp

    def prob_pregnancy(self, uids):
        """ prob_pregnancy for each woman (3168-3182), by her age at the start of the step """
        sp = self.sp
        age_tm1 = self.sim.people.age.raw[uids] - self.t.dt_year
        fold = np.select([(age_tm1 >= 15) & (age_tm1 < 25), (age_tm1 >= 25) & (age_tm1 < 35), (age_tm1 >= 35) & (age_tm1 < 45),
                          (age_tm1 >= 45) & (age_tm1 < 55), (age_tm1 >= 55) & (age_tm1 < 65)],
                         [sp['fold_preg1524'], sp['fold_preg2534'], 1.0, sp['fold_preg4554'], sp['fold_preg5564']], 0.0)
        p = sp['prob_pregnancy_base']*fold*~self.low_preg_risk.raw[uids]
        p = np.where(self.want_no_more.raw[uids], p/5, p)
        return np.where(self.parity.raw[uids] >= 10, 0.0, p)

    def step_pregnancy(self):
        ppl, rng, sp, ti = self.sim.people, self.rng, self.sp, self.ti
        uids = ppl.auids[ppl.female.raw[ppl.auids]]
        age_tm1 = ppl.age.raw[uids] - self.t.dt_year

        if ti >= 1: # 3160-3162
            can = ~self.want_no_more.raw[uids] & (age_tm1 >= 25) & (age_tm1 < 55)
            self.want_no_more[uids[can & (rng.random(len(uids)) < sp['rate_want_no_more_children'])]] = True

        # Conception (4479-4497)
        tp = self.ti_pregnant.raw[uids]
        ok = np.isnan(tp) | (ti - tp >= 5)
        new = np.zeros(len(uids), dtype=bool)
        if ti >= 3:
            ep, newp = self.partners(uids)
            p = self.prob_pregnancy(uids)
            pn = p*sp['fold_tr_newp']
            u = rng.random(len(uids))
            new = ((ep == 1) & (u < p)) | ((newp == 1) & (u < pn))
            more = ~new & (newp > 1) # newp − 1 more draws, as one
            new |= more & (rng.random(len(uids)) < 1 - (1 - pn)**np.maximum(newp - 1, 0))
            new &= ok
        self.ti_pregnant[uids[new]] = ti
        self.new_pregnant = uids[new]

        # Continuation and birth (4549-4559)
        tp = self.ti_pregnant.raw[uids]
        since = ti - tp
        self.pregnant[uids] = (since >= 0) & (since <= 2)
        born = uids[since == 3]
        self.parity[born] = self.parity.raw[born] + 1
        self.ti_birth[born] = ti
        self.mothers = born
        self.ti_pregnant[uids[since >= 4]] = np.nan

        # Breastfeeding (4561-4571)
        self.breastfeeding[born] = True
        bf = uids[self.breastfeeding.raw[uids] & (self.ti_birth.raw[uids] < ti)]
        years = (ti - self.ti_birth.raw[bf])*self.t.dt_year
        p = np.where(years < 1, sp['prob_stop_breastfeeding_yr1'],
                     np.where(years < 2, np.nan_to_num(sp['prob_stop_breastfeeding_yr2'], nan=-1.0), 2.0))
        self.breastfeeding[bf[rng.random(len(bf)) < p]] = False

        self.counts['new_pregnancies'], self.counts['births'] = int(new.sum()), len(born)
        return

    def record_events(self):
        super().record_events()
        for k, v in self.counts.items():
            self.results[k][self.ti] = v
        ppl = self.sim.people
        self.results.n_pregnant[self.ti] = np.count_nonzero(self.pregnant.raw[ppl.auids])
        self.results.n_breastfeeding[self.ti] = np.count_nonzero(self.breastfeeding.raw[ppl.auids])
        return


class SynthConception(ss.Intervention):
    """ Runs SynthPop's pregnancy step after the networks, so that conception reads this step's partners """
    def __init__(self, name='synth_conception', **kwargs):
        super().__init__(name=name, **kwargs)
        return

    def step(self):
        self.sim.demographics.synthpop.step_pregnancy()
        return

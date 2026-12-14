"""
Synthesis′ H: HIV Synthesis's natural history and ART biology, reduced (docs/synthesis/natural_history.md §5;
docs/synthesis/core_interfaces.md, "Disease"). Target: `hiv_synthesis_MLW21Jan25.sas` with `malawi_parameters.sas`
(docs/synthesis/pmed_2026.md); `L####` below are lines of MLW21Jan25.

The step is Synthesis's 3 months. SAS updates a person with HIV in one period in this order (the HIV block, L8539-12947),
which `step_state()` (before the interventions) and `step()` (after them) keep:

`step_state()`:
1. Last period's values: `vl_tm1`, `cd4_tm1`, `vmax_tm1`, `cmin_tm1..3`, `nactive_tm1`, `tcur_tm1`, adherence (L2221, L8540-8765).
   `tcur` (time on the current regimen) grows on ART; `toffart` (time off ART) grows off ART after any (L8578, L8667).
   `primary` is cleared (L8753). `vl_tm1` and `primary_tm1` are also what transmission reads (`vl_band()`), as Synthesis's
   T reads last period's values.
2. X4 virus: P = 10^vl_tm1 × 4e-7 per period (L8936); it acts on CD4 from the next period.
3. Untreated VL, if naive or more than 3 months off ART: vl_tm1 + gx·0.02275 + 0.05N + 0.00075(age − 35), at most 6.5 (L8951).
4. Untreated CD4, if naive or off ART with CD4 within 300 of its lowest since (or once it reached it): √CD4 changes by
   a VL-banded amount × fx + sd_cd4·N, −0.25 with X4 (L8966).
5. Interruption: in the first period off ART, vl = vmax_tm1; CD4 falls by −200/−160/−120 (by VL), then −100/−90/−80,
   then −80/−70/−60 per period, floored at the CD4 before stopping, then as untreated (L9136-9181).
6. Adherence for those on ART last period: adhav + adhvar·N, the alert boost, multi-pill and TB/ADC decrements, an
   occasional −0.6, the NNRTI bonus, the age/sex overrides (L9893-10019).
7. The on-ART table (L10044-10985, `data/art_table.csv`): VL, CD4 change and the risk of new mutations by `nactive_tm1`
   × time on the regimen × adherence band now and last period; then CD4 damping, noise and the `cmax` ceiling
   (L10988-11020). VL uses `nactive_tm1`, so resistance acts with a lag of one period.
8. New mutations given that risk, on last period's regimen (L11079), and their loss (L11261-11360).

Between them, the interventions call `start_art()`, `stop_art()`, `switch_regimen()` and `boost_adherence()`.

`step()`:
9. Regained mutations on the current regimen (L11355); resistance levels and `nactive` of the current regimen (L12024-12164).
10. WHO3, TB, ADC and HIV death as hazards from this period's CD4, VL, age and ART (L12387-12740), one draw each.

Reduced (natural_history.md §5): resistance to NNRTI (K103N, Y181C/G190A collapsed into one level), M184V, K65R and INSTI
(the five integrase mutations as one flag); TAMs, Q151M and PI mutations are not modelled (ZDV and PI/r keep full activity).
Opportunistic infections are one ADC hazard with its subtype drawn by share; prophylaxis and early-diagnosis-by-visit are
off. MTCT is counters on the mother (`mtct_birth()`, `mtct_breastfeeding()`), with no child agents.

Off: toxicity (no adherence decrement, interruption or death term from it), CVD, liver, COVID, cab-LA, lenacapavir and
islatravir, PrEP at infection and PrEP resistance, PMTCT single-dose NVP resistance and its loss, sex-worker and POC-VL
adherence effects, pop-wide TLD, MSM and PWID.

Points to clarify with the Synthesis team (our reading of the SAS; followed as read unless noted):
- On ART, the interruption block floors CD4 at the pre-stop value (L9147); later, `cd4 = cd4_tm1 + cc_tm1` (L11001) sets
  CD4 from the unfloored change, so the floor only sets `resumec`, which we don't find reset. To clarify: is the floor
  meant to carry through to `cd4`?
- `r_3tc` is 1 with `zero_3tc_activity_m184` and K65R (or Q151M), not with M184V (L12031). To clarify: is M184V intended?
- `altered_adh_sec_line` (added to `adhav` on second and third line, L9424) is not assigned a value in MLW21Jan25 as we
  read it, so `adhav` would be missing and adherence on second line 0 (missing < 0 → 0, L10017) except for the women's
  override. Here it is a parameter, default 0 (no change), and `sas_missing_adh_sec_line=True` follows the SAS as read.
  To clarify: is it set elsewhere?
"""
from pathlib import Path
import numpy as np
import pandas as pd
import sciris as sc
import starsim as ss

DT = 0.25
DATA = Path(__file__).resolve().parent / 'data'

# Parameters by SAS name: Malawi values (malawi_parameters.sas) or, for those drawn per run, the modal (or middle) value
# of the prior; `pars.sample()` gives a run's draw. Line refs are to the prior in MLW21Jan25.
DEFAULTS = dict(
    # Natural history
    mean_sqrtcd4_inf=27.5,          # L307
    sd_cd4=1.2,                     # L431
    fx=0.85,                        # Malawi (prior 0.70 0.85 1 1/0.85 1/0.70, L355)
    gx=1.5,                         # {1, 1.5, 2} L358
    x4=True,                        # X4 shift (cheap, kept)
    # WHO3 / ADC / death
    fold_incr_who3=5,               # L309
    fold_decr_hivdeath=0.15,        # Malawi (core 0.25, L310)
    fold_change_in_risk_base_rate=1,  # L312 (Malawi's 0.85 is commented out)
    prop_adc_crypm=0.15, prop_adc_sbi=0.15,  # L330-331
    incr_death_rate_oth_adc=2, incr_death_rate_crypm=5, incr_death_rate_sbi=2, incr_death_rate_tb=2,  # {1.5 2 3}, {3 5 10}, L317-320
    tb_base_prob_diag_l=0.5, crypm_base_prob_diag_l=0.5, sbi_base_prob_diag_l=0.5, oth_adc_base_prob_diag_l=0.5,  # {0.25 0.5 0.75} L343-346
    rel_rate_death_tb_diag_e=0.67, rel_rate_death_oth_adc_diag_e=0.67, rel_rate_death_crypm_diag_e=0.67, rel_rate_death_sbi_diag_e=0.67,  # L347-353
    ind_effect_art_hiv_disease_death=0.6,  # L604
    effect_pcp_p_death_rate=0.8,    # L619: co-trimoxazole (pcp_p) × the death rate; × 0.8 on ADC (L12551)
    pcp_p_on_art=False,             # Prophylaxis is off (reduced H); True applies pcp_p to everyone on ART (L12335), not the off-ART rules
    rr_non_aids_death_hiv_off_art=2, rr_non_aids_death_hiv_on_art=1.3,  # {1.5 2 3}, {1.1 1.3 1.5} L325-328
    # ART
    v_min_art=1.0, sd_v_art=0.5,    # L428-429
    sd_patient_cd4_rise_art=0.2,    # L444
    poorer_cd4rise_fail_nn=-6,      # round(-6 + 3N) L548
    poorer_cd4rise_fail_ii=0,       # {0 1} L588
    fold_change_mut_risk=1,         # {0.5 1 2} L543
    dol_higher_potency=1,           # {0.5 1} p .25 .75 L461
    zdv_potency_p75=0,              # {0 1} L599
    pir_higher_potency=1,           # L464
    is_red_activity=0,              # L443
    # Adherence
    adh_pattern=2,                  # {1..7} p .05 .75 .10 .05 .03 .01 .01 L546 (not overridden for Malawi)
    adh_effect_of_meas_alert=0.70,  # {0.35 0.70 0.90} L558
    red_adh_tb_adc=0.10,            # 0.1·exp(0.5N) L550
    red_adh_multi_pill_pop=0.10,    # {0.05 0.10 0.15}·exp(0.5N) L594
    add_eff_adh_nnrti=0.10,         # 0.10·exp(0.3N) L554
    altered_adh_sec_line=0.0,       # not assigned in MLW21Jan25 as we read it (see docstring)
    sas_missing_adh_sec_line=False,
    # Resistance
    rate_res_ten=0.2,               # {0.1 0.2 0.3} L590
    pr_res_dol=0.01,                # {0.005 0.010 0.015} L592
    zero_3tc_activity_m184=0, zero_tdf_activity_k65r=0,  # {0 1} p .8 .2 L585-586
    nnrti_res_no_effect=0,          # {0 0.25 0.5} p .75 .2 .05 L605
    res_trans_factor_nn=0.8,        # {0.5 0.7 0.8 0.9 1.0} L291
    res_trans_factor_ii=0.4,        # {0.2 0.4 0.6 0.8} L293
    rate_loss_persistence=0.015,    # {0 .005 .01 .015 .02} p .1 .1 .1 .4 .3 L297
    rate_loss_acq_nnm_offart=0.05,  # L436
    rate_loss_acq_iim_offart=0.2,   # L514
    # Transmission (H -> T)
    tr_rate_primary=0.16,           # L279
    tr_rate_undetec_vl=0.0,         # {0 0.0001 0.001} p .7 .2 .1 L280
    fold_tr=1.0,                    # {1/1.5 1 1.5} L285
    # MTCT
    rate_birth_with_infected_child=0.5,  # {0.3 0.4 0.5 0.6} p .05 .25 .6 .1 L193
    rate_trans_breastfeeding=0.05,       # {0.05 0.1} L194
)

# Adherence patterns (L1898-1997): for each, cumulative cut-points of a uniform and the (adhav, adhvar) of each class
ADH_PATTERNS = {
    1: ([0.01, 0.02, 0.20, 0.42, 0.62, 1], [(0.10, 0.20), (0.79, 0.20), (0.95, 0.05), (0.95, 0.02), (0.95, 0.02), (0.95, 0.02)]),
    2: ([0.03, 0.06, 0.20, 0.42, 0.62, 1], [(0.10, 0.20), (0.79, 0.20), (0.90, 0.06), (0.95, 0.05), (0.95, 0.05), (0.95, 0.05)]),
    3: ([0.05, 0.12, 0.20, 0.42, 0.62, 1], [(0.10, 0.20), (0.79, 0.20), (0.90, 0.06), (0.95, 0.05), (0.95, 0.05), (0.95, 0.05)]),
    4: ([0.05, 0.15, 0.42, 0.62, 0.80, 1], [(0.10, 0.20), (0.79, 0.20), (0.90, 0.06), (0.90, 0.05), (0.90, 0.05), (0.95, 0.05)]),
    5: ([0.15, 0.30, 0.42, 0.62, 0.80, 1], [(0.10, 0.20), (0.79, 0.20), (0.90, 0.06), (0.90, 0.06), (0.90, 0.06), (0.95, 0.05)]),
    6: ([0.20, 0.40, 0.80, 1], [(0.10, 0.20), (0.79, 0.20), (0.90, 0.06), (0.95, 0.05)]),
    7: ([0.30, 0.60, 0.70, 1], [(0.10, 0.20), (0.60, 0.20), (0.70, 0.06), (0.90, 0.05)]),
}

# Regimens as codes, shared with the cascade (synth_cascade.REGIMENS; core_interfaces.md): the Malawi first lines by
# year (L2686-2688, L9382-9400) and the second lines the cascade chooses (L9662-9790)
REGIMENS = {
    0: (),
    1: ('zdv', '3tc', 'efa'),  # ZDV/3TC/EFV: first line before 2010.5
    2: ('ten', '3tc', 'efa'),  # TDF/3TC/EFV: first line 2010.5-2019.5
    3: ('ten', '3tc', 'dol'),  # TLD: first line from 2019.5 (reg_option 120, flr = 2), everyone from 2021 (104)
    4: ('zdv', '3tc', 'lpr'),  # ZDV/3TC/LPV/r: second line before 2014
    5: ('ten', '3tc', 'lpr'),  # TDF/3TC/LPV/r: second line 2010.5-2014 after failing a ZDV-based first line
    6: ('zdv', '3tc', 'taz'),  # ZDV/3TC/ATV/r: second line 2014-2019.5 after a TDF-based NNRTI line; after failing TLD
    7: ('ten', '3tc', 'taz'),  # TDF/3TC/ATV/r: second line 2014-2019.5 after a ZDV-based NNRTI line
    8: ('zdv', '3tc', 'dol'),  # ZDV/3TC/DTG: second line from 2019.5 after an NNRTI line
}
REGIMEN_NAMES = {0: 'none', 1: 'ZDV/3TC/EFV', 2: 'TDF/3TC/EFV', 3: 'TDF/3TC/DTG', 4: 'ZDV/3TC/LPV/r', 5: 'TDF/3TC/LPV/r',
                 6: 'ZDV/3TC/ATV/r', 7: 'TDF/3TC/ATV/r', 8: 'ZDV/3TC/DTG'}
DRUGS = ('zdv', '3tc', 'ten', 'efa', 'nev', 'dol', 'taz', 'lpr')
CLASSES = {'zdv': ('zdv',), '3tc': ('3tc',), 'ten': ('ten',), 'nnrti': ('efa', 'nev'), 'dol': ('dol',), 'pi': ('taz', 'lpr')}
ON = np.array([[d in REGIMENS[r] for d in DRUGS] for r in sorted(REGIMENS)]) # Regimen × drug
NNRTI_REG = ON[:, DRUGS.index('efa')] | ON[:, DRUGS.index('nev')]
PI_REG = ON[:, DRUGS.index('taz')] | ON[:, DRUGS.index('lpr')]
MULTI_PILL = ON[:, DRUGS.index('zdv')] | PI_REG # L9916


def first_line(year):
    """ The Malawi first-line regimen started in `year` (L9389-9397, L2686) """
    return 1 if year < 2010.5 else 2 if year < 2019.5 else 3


def second_line(year, regimen):
    """ The second line after failing `regimen` in `year` (L9662-9790, no drugs stopped for toxicity; the same choice
    as synth_cascade.SynthCascade.second_line); 0 if none """
    if regimen in (1, 2):
        zdv = regimen == 1 # TDF not yet used, so TDF goes into the second line
        if year < 2010.5:
            return 4
        if year < 2014:
            return 5 if zdv else 4
        if year < 2019.5:
            return 7 if zdv else 6
        return 8
    if year >= 2015 and regimen == 3:
        return 6
    if year >= 2015 and regimen == 8:
        return 7
    return 0


# Untreated √CD4 change per period by VL band (L8976-8983); bands' lower edges
CD4_VL_EDGES = np.array([3, 3.5, 4, 4.5, 5, 5.5, 6.0])
CD4_VL_DROP = np.array([0.0, -0.022, -0.085, -0.40, -0.40, -0.85, -1.30, -1.75])
# Base rate of WHO4 disease per year by CD4 (L12387-12412), lower edges, and the VL factor (L12417-12422)
BASE_CD4_EDGES = np.array([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 125, 150, 175, 200, 225, 250, 275, 300, 325, 350, 375, 400, 450, 500, 650])
BASE_CD4_RATE = np.array([2.5, 1.8, 1.1, 0.8, 0.5, 0.4, 0.32, 0.28, 0.23, 0.2, 0.17, 0.13, 0.1, 0.08, 0.065, 0.055, 0.045, 0.037, 0.03, 0.025,
                          0.022, 0.02, 0.016, 0.013, 0.01, 0.002])
BASE_VL_EDGES = np.array([3, 4, 4.5, 5, 5.5])
BASE_VL_FACTOR = np.array([0.2, 0.3, 0.6, 0.9, 1.2, 1.6])
# Infectiousness by VL band (per partner per quarter, L4371-4376, L6198-6203): band edges of vl_tm1
VL_BAND_EDGES = np.array([2.7, 3.7, 4.7, 5.7])
TR_CHRONIC = np.array([0.01, 0.03, 0.06, 0.10]) # × fold_tr, bands 2-5
# Age/sex adherence overrides (L9970-9989): age-band lower edges, and P(override) for men (adh > 0.8 → 0.65, or 0.1 w.p. 1/3) and women
OVR_AGES = np.array([15, 20, 25, 30, 35, 40, 45, 50])
OVR_MEN = np.array([0.3, 0.2, 0.1, 0, 0, 0, 0, 0])
OVR_WOMEN_DOWN = np.array([0.2, 0, 0, 0, 0, 0, 0, 0])      # 15-19: adh > 0.8 → 0.65 (0.1 w.p. 1/3)
OVR_WOMEN_UP = np.array([0, 0.1, 0.3, 0.5, 0.8, 0.8, 0.8, 0.9])  # 20+: adh < 0.8 → 0.9
# NNRTI resistance as one level: 0 none, 0.75 Y181C/G190A, 1 K103N (the level is the EFV resistance with nnrti_res_no_effect = 0)
NN_P103 = {'efa': 0.6, 'nev': 0.2}         # L11112-11121: P(K103N); then P(Y181C or G190A | not K103N)
NN_POTHER = {'efa': 1 - 0.9*0.9, 'nev': 1 - 0.6*0.8}


def load_art_table():
    """ The on-ART table as arrays [nactive level 0..12, period (first, mid, late), adherence band last period, now] """
    df = pd.read_csv(DATA / 'art_table.csv')
    shape = (13, 3, 3, 3)
    t = {k: np.full(shape, np.nan) for k in ('vl_kind', 'vl_value', 'cd4_rise', 'cd4_value', 'newmut', 'newmut_nnrti', 'line')}
    kinds = {'vmax': 0, 'vmin': 1, 'const': 2}
    bands = {'hi': [0], 'mid': [1], 'lo': [2], 'any': [0, 1, 2]}
    periods = {'first': [0], 'mid': [1], 'late': [2], 'any': [0, 1, 2]}
    for r in df.itertuples():
        lev = int(round(r.nactive/0.25))
        for p in periods[r.period]:
            for a1 in bands[r.adh_tm1]:
                for a in bands[r.adh]:
                    i = (lev, p, a1, a)
                    t['vl_kind'][i], t['vl_value'][i] = kinds[r.vl_kind], r.vl_value
                    t['cd4_rise'][i], t['cd4_value'][i] = r.cd4_kind == 'rise', r.cd4_value
                    t['newmut'][i] = r.newmut
                    t['newmut_nnrti'][i] = r.newmut if pd.isna(r.newmut_nnrti) else r.newmut_nnrti
                    t['line'][i] = r.line
    assert not np.isnan(t['newmut']).any(), 'the table has gaps'
    return t


def adh_band(a):
    """ 0: >= 0.8, 1: 0.5-0.8, 2: < 0.5 (missing counts as < 0.5, as in SAS) """
    a = np.asarray(a, float)
    return np.where(a >= 0.8, 0, np.where(a >= 0.5, 1, 2))


class SynthHIV(ss.Disease):
    """
    Synthesis's natural history and ART biology (H), reduced: see the module docstring

    Args:
        pars (dict): a run's parameters by SAS name (`pars.sample()`); those missing take `DEFAULTS`
        seed_offset (int): offset of this module's random stream from the sim's seed
        kwargs: overrides of `pars`, by SAS name
    """
    def __init__(self, pars=None, name='hiv', seed_offset=4401, **kwargs):
        over = {k: kwargs.pop(k) for k in list(kwargs) if k in DEFAULTS}
        super().__init__(name=name, **kwargs)
        self.p = sc.objdict({**DEFAULTS, **{k: v for k, v in (pars or {}).items() if k in DEFAULTS}, **over})
        self.seed_offset = seed_offset
        F = lambda n, **kw: ss.FloatArr(n, dtype=np.float64, **kw)
        B = lambda n: ss.BoolArr(n, default=False)
        I = lambda n, d=0: ss.IntArr(n, default=d)
        self.define_states(
            ss.BoolArr('infected', default=False, label='Infected'), B('primary'), B('primary_tm1'), F('ti_infected'), F('age_infection'),
            F('vl'), F('vl_tm1'), F('vset'), F('vmax'), F('vmax_tm1'),
            F('cd4'), F('cd4_tm1'), F('cmax'), F('cmin'), F('cmin_tm1'), F('cmin_tm2'), F('cmin_tm3'), B('resumec'),
            F('patient_cd4_rise_art'), B('x4v'),
            B('onart'), ss.BoolArr('naive', default=True), F('toffart'), F('tcur'), F('tcur_tm1'), F('yrart'), F('ti_art_start'),
            I('regimen'), I('regimen_last'), F('nactive'), F('nactive_tm1'), I('artline'), I('linefail'),
            *[F(f'last_on_{c}') for c in CLASSES],                               # Year last on each drug class (tss_ = now − this)
            F('nnrti'), F('e_nnrti'), F('nnrti_inf'), F('r_nnrti'),              # NNRTI level: current majority, ever, at infection; EFV resistance
            B('m184v'), B('e_m184v'), B('m184v_inf'), B('k65r'), B('e_k65r'), B('k65r_inf'), B('insti'), B('e_insti'), B('insti_inf'),
            F('adhav'), F('adhvar'), F('adh'), F('adh_tm1'), I('alert_resp'), B('alerted'), F('adh_boost_until', default=-np.inf), F('red_adh_multi_pill'),
            B('who3'), B('tb'), B('adc'), B('who4'), F('dateaids'), F('date_most_recent_tb'), B('adc_tm1'), I('dcause'),
            F('ti_mtct_last'),
        )
        self.table = load_art_table()
        self.newly_symptomatic = self.new_uids = self.dead_uids = ss.uids()
        self._new, self.n_mtct_birth, self.n_mtct_bf, self.n_births_hiv = [], 0, 0, 0
        return

    # %% Set-up

    def init_pre(self, sim):
        super().init_pre(sim)
        assert np.isclose(self.t.dt_year, DT), f'Synthesis steps by {DT} years, not {self.t.dt_year}'
        self.rng = np.random.default_rng([sim.pars.rand_seed, self.seed_offset])
        return

    def init_results(self):
        super().init_results()
        R = lambda n, l, kind='flow': ss.Result(n, dtype=int, scale=True, label=l, **({'kind': kind} if kind else {}))
        self.define_results(R('new_infections', 'New infections'), R('hiv_deaths', 'HIV deaths'),
                            R('n_infected', 'People with HIV', None), R('n_on_art', 'On ART', None), R('n_vl1000_on_art', 'On ART with VL < 1000', None),
                            R('who3_events', 'WHO3 events'), R('tb_events', 'TB events'), R('adc_events', 'ADC events'),
                            R('births_hiv', 'Births to mothers with HIV'), R('mtct_birth', 'Children infected at birth'), R('mtct_bf', 'Children infected breastfeeding'))
        return

    def draw_person(self, uids):
        """ Each person's adherence class (L1898-1997), alert response (L2004-2014) and multi-pill decrement (L2021), at entry """
        if not len(uids):
            return
        cuts, classes = ADH_PATTERNS[int(self.p.adh_pattern)]
        k = np.searchsorted(cuts, self.rng.random(len(uids)), side='right')
        av, var = np.array(classes).T
        self.adhav[uids], self.adhvar[uids] = av[k], var[k]
        h, a = self.rng.random(len(uids)), self.rng.random(len(uids))
        self.alert_resp[uids] = np.where(h < self.p.adh_effect_of_meas_alert, np.where(a < 0.4, 2, 1), 0) # 2 permanent, 1 six months
        self.red_adh_multi_pill[uids] = np.round(self.p.red_adh_multi_pill_pop*np.exp(self.rng.normal(size=len(uids))*0.3), 2)
        return

    def init_post(self):
        super().init_post()
        self.draw_person(self.sim.people.auids)
        return

    def start_step(self):
        super().start_step()
        au = self.sim.people.auids
        self.draw_person(au[np.isnan(self.adhav.raw[au])]) # Newcomers
        self._new = []
        return

    # %% The H interface

    def now(self):
        return self.t.now('year')

    def infect(self, uids, source=None, route=None, tdr=None):
        """
        Start infections (L7330-7660): set point, VL, CD4, its ceiling on ART and speed of rise; primary for this period.
        Transmitted resistance (L7102-7144): the source agent's current majority mutations where `source` >= 0, else
        (no source, or source -1 for a virtual or proportional partner) drawn from `tdr`, a dict of probabilities (one,
        or one per uid given) of 'nnrti' (K103N), 'm184v', 'k65r', 'insti'; each then lost with Synthesis's
        probabilities (M184V, K65R 0.8; NNRTI 0.2·res_trans_factor_nn; INSTI res_trans_factor_ii). Returns those infected.
        """
        uids = ss.uids(uids)
        new = ~self.infected.raw[uids]
        uids = uids[new]
        n = len(uids)
        if not n:
            return uids
        ppl, p, r = self.sim.people, self.p, self.rng
        age, female = ppl.age.raw[uids], ppl.female.raw[uids]
        self.infected[uids] = True
        self.primary[uids] = True
        self.ti_infected[uids] = self.ti
        self.age_infection[uids] = age
        vset = np.minimum(4.075 + 0.5*r.normal(size=n) + (age - 35)*0.005 - 0.2*female, 6.5)
        csqr = np.clip(p.mean_sqrtcd4_inf - 1.5*vset + 2*r.normal(size=n) - (age - 35)*0.05, 18, np.sqrt(1500))
        self.vset[uids] = self.vl[uids] = self.vmax[uids] = vset
        self.cd4[uids] = self.cmin[uids] = csqr**2
        self.cmax[uids] = np.exp(6.6 + 0.25*r.normal(size=n))
        self.patient_cd4_rise_art[uids] = np.exp(p.sd_patient_cd4_rise_art*r.normal(size=n))
        for st, v in (('naive', True), ('onart', False), ('x4v', False), ('resumec', False)):
            getattr(self, st)[uids] = v
        for st in ('toffart', 'tcur', 'nactive', 'yrart', 'cmin_tm1', 'cmin_tm2', 'cmin_tm3', 'adh', 'adh_tm1'):
            getattr(self, st)[uids] = np.nan
        self.regimen[uids] = 0
        # Transmitted resistance: from the source agent where there is one (source >= 0), else drawn from `tdr`
        # (source -1: a virtual long-term partner or a partner drawn from totals, proportional mode)
        tdr = {k: (np.asarray(v)[new] if np.ndim(v) else v) for k, v in (tdr or {}).items()}
        got = {k: r.random(n) < np.broadcast_to(tdr.get(k, 0.0), n) for k in ('nnrti', 'm184v', 'k65r', 'insti')}
        got['nnrti'] = got['nnrti'].astype(float)
        if source is not None and np.ndim(source):
            src = np.asarray(source)[new]
            ok = src >= 0
            s = np.where(ok, src, 0)
            got = {'nnrti': np.where(ok, self.nnrti.raw[s], got['nnrti']), 'm184v': np.where(ok, self.m184v.raw[s], got['m184v']),
                   'k65r': np.where(ok, self.k65r.raw[s], got['k65r']), 'insti': np.where(ok, self.insti.raw[s], got['insti'])}
        keep = lambda x, q: np.asarray(x, bool) & (r.random(n) >= q)
        nn = np.where(r.random(n) < 0.2*p.res_trans_factor_nn, 0.0, np.asarray(got['nnrti'], float))
        m184, k65, ins = keep(got['m184v'], 0.8), keep(got['k65r'], 0.8), keep(got['insti'], p.res_trans_factor_ii)
        for c, v in (('nnrti', nn), ('m184v', m184), ('k65r', k65), ('insti', ins)):
            getattr(self, c)[uids] = v
            getattr(self, f'e_{c}')[uids] = v
            getattr(self, f'{c}_inf')[uids] = v
        self.update_resistance(uids)
        self._new.append(uids)
        return uids

    def vl_band(self, uids, lag=1):
        """ VL band 1-6 (L15496): 1 < 2.7, ..., 5 >= 5.7, 6 primary. `lag=1` (default): last period's, as Synthesis's T
        reads them, valid after this step's `step_state()`; `lag=0`: this period's, as the end-of-step totals count them """
        vl, prim = (self.vl_tm1, self.primary_tm1) if lag else (self.vl, self.primary)
        b = 1 + np.searchsorted(VL_BAND_EDGES, vl.raw[uids], side='right')
        return np.where(prim.raw[uids], 6, b)

    def infectiousness(self, uids):
        """ Mean probability of transmission per partner per quarter (L6198-6203), before T's noise and acquisition factors """
        b = self.vl_band(uids)
        chronic = np.concatenate([[self.p.tr_rate_undetec_vl], TR_CHRONIC*self.p.fold_tr, [self.p.tr_rate_primary]])
        return chronic[b - 1]

    def chronic_infectiousness(self):
        """ Decision 7: the band holding mean vset (3.7-4.7) """
        return 0.03*self.p.fold_tr

    def on_art(self, uids):
        return self.onart.raw[uids]

    def suppressed(self, uids, threshold=3.0):
        """ VL below 1000 copies (log10 3), as the cascade and outputs count it (L11524, L15401) """
        return self.vl.raw[uids] < threshold

    def drugs(self, uids, regimen=None):
        """ Each one's drugs (n × DRUGS) """
        return ON[self.regimen.raw[uids] if regimen is None else regimen]

    def start_art(self, uids, regimen=None):
        """ (Re)start ART (L9385, L9307): those with HIV and off ART; `regimen` a code (default: the one last stopped, else the first line of the year) """
        uids = ss.uids(uids)
        uids = uids[self.infected.raw[uids] & ~self.onart.raw[uids]]
        if not len(uids):
            return uids
        last = self.regimen_last.raw[uids]
        reg = np.where(last > 0, last, first_line(self.now())) if regimen is None else np.broadcast_to(regimen, len(uids))
        first = self.naive.raw[uids]
        self.yrart[uids[first]] = self.now()
        self.artline[uids[first]] = 1
        self.naive[uids] = False
        self.onart[uids] = True
        self.tcur[uids] = 0.0
        self.ti_art_start[uids] = self.now()
        self.regimen[uids] = reg
        return uids

    def stop_art(self, uids):
        """ Interrupt (L9250): with an NNRTI and no NNRTI mutation, K103N w.p. 0.018, else Y181C/G190A w.p. 1 − 0.994² (L11203) """
        uids = ss.uids(uids)
        uids = uids[self.onart.raw[uids]]
        if not len(uids):
            return uids
        self.mark_stopped(uids, np.zeros(len(uids), int))
        nn = uids[NNRTI_REG[self.regimen.raw[uids]] & (self.nnrti.raw[uids] == 0)]
        u1, u2 = self.rng.random(len(nn)), self.rng.random(len(nn))
        lev = np.where(u1 < 0.018, 1.0, np.where(u2 < 1 - 0.994**2, 0.75, 0.0))
        self.nnrti[nn] = lev
        self.e_nnrti[nn] = np.maximum(self.e_nnrti.raw[nn], lev)
        self.regimen_last[uids] = self.regimen.raw[uids]
        self.regimen[uids] = 0
        self.onart[uids] = False
        self.toffart[uids] = 0.0
        return uids

    def switch_regimen(self, uids, regimen, failed=True):
        """ Switch those on ART to `regimen`. After failure (L9424): the next line, and time on the regimen restarts.
        A substitution (`failed=False`: ZDV to TDF, everyone to TLD, L9500-9572) changes the drugs only: tcur goes on """
        uids = ss.uids(uids)
        uids = uids[self.onart.raw[uids]]
        if not len(uids):
            return uids
        reg = np.broadcast_to(regimen, len(uids))
        self.mark_stopped(uids, reg)
        self.regimen[uids] = reg
        if failed:
            self.tcur[uids] = 0.0
            self.linefail[uids] = self.artline.raw[uids]
            self.artline[uids] = self.artline.raw[uids] + 1
            if self.p.sas_missing_adh_sec_line:
                self.adhav[uids] = np.nan
            else:
                self.adhav[uids] = np.minimum(self.adhav.raw[uids] + self.p.altered_adh_sec_line, 1)
        return uids

    def mark_stopped(self, uids, new_regimen):
        """ The drug classes each stops now (tss_ = 0) """
        old, new = ON[self.regimen.raw[uids]], ON[new_regimen]
        for c, ds in CLASSES.items():
            idx = [DRUGS.index(d) for d in ds]
            stop = old[:, idx].any(1) & ~new[:, idx].any(1)
            getattr(self, f'last_on_{c}')[uids[stop]] = self.now()
        return

    def boost_adherence(self, uids, until=None):
        """
        A high-VL alert's effect on adherence (L2004-2014, L9900-9907): adh = 0.9 + 0.05N while it lasts. By default
        (the contract's use) each person responds as drawn at entry (`alert_resp`), at their first alert only: six
        months, or permanently (with adhav = 0.9), or not at all. "Six months" is the next two `step_state()`s: the
        boost holds while the year at `step_state()` is <= the call's year + 0.5. `until` (a year on that same clock)
        overrides the person's response and sets the end directly, without changing adhav.
        """
        uids = ss.uids(uids)
        if until is not None:
            self.adh_boost_until[uids] = until
            return uids
        uids = uids[~self.alerted.raw[uids]]
        self.alerted[uids] = True
        resp = self.alert_resp.raw[uids]
        six, perm = uids[resp == 1], uids[resp == 2]
        self.adh_boost_until[six] = self.now() + 0.5
        self.adh_boost_until[perm] = np.inf
        self.adhav[perm] = 0.9
        return uids

    def rel_death_other(self, uids):
        """ Multiplier on other-cause death (L12821): × rr off ART, × rr on ART for people with HIV; toxicity terms off """
        inf, on = self.infected.raw[uids], self.onart.raw[uids]
        return np.where(inf, np.where(on, self.p.rr_non_aids_death_hiv_on_art, self.p.rr_non_aids_death_hiv_off_art), 1.0)

    def mtct_birth(self, uids):
        """ Mothers with HIV giving birth now (L11029): returns whether each child is infected; counted, no child agents """
        uids = ss.uids(uids)
        uids = uids[self.infected.raw[uids]]
        u = self.rng.random(len(uids))*self.vl_mult(uids)
        recent = self.onart.raw[uids] & (self.now() - self.ti_art_start.raw[uids] <= 0.25) & (self.adh.raw[uids] >= 0.8)
        u = np.where(recent, u*10, u)
        inf = u < self.p.rate_birth_with_infected_child
        self.ti_mtct_last[uids[inf]] = self.now()
        self.n_births_hiv += len(uids)
        self.n_mtct_birth += int(inf.sum())
        return inf

    def mtct_breastfeeding(self, uids):
        """ Breastfeeding mothers with HIV this period (L11057): at most one infected child per 1.5 years """
        uids = ss.uids(uids)
        last = self.ti_mtct_last.raw[uids]
        uids = uids[self.infected.raw[uids] & (np.isnan(last) | (self.now() - last > 1.5))]
        inf = self.rng.random(len(uids))*self.vl_mult(uids) < self.p.rate_trans_breastfeeding
        self.ti_mtct_last[uids[inf]] = self.now()
        self.n_mtct_bf += int(inf.sum())
        return inf

    def step_mtct(self):
        """ MTCT counters for this step's births and breastfeeding mothers, from the demographics module that has
        `mothers` and `breastfeeding` (SynthPop; its pregnancy step runs before this) """
        pop = next((d for d in self.sim.demographics() if hasattr(d, 'mothers') and hasattr(d, 'breastfeeding')), None)
        if pop is None:
            return
        mothers = ss.uids(pop.mothers)
        self.mtct_birth(mothers)
        au = self.sim.people.auids
        bf = au[np.asarray(pop.breastfeeding.raw[au], bool)]
        self.mtct_breastfeeding(np.setdiff1d(bf, mothers))
        return

    def vl_mult(self, uids):
        vl = self.vl.raw[uids]
        return np.select([vl <= 3, vl <= 4, vl <= 5], [1000, 2, 1], 0.5)

    # %% Natural history: before the interventions

    def step_state(self):
        super().step_state()
        au = self.sim.people.auids
        uids = au[self.infected.raw[au] & (self.ti_infected.raw[au] < self.ti)]
        self.adc_tm1[au] = self.adc.raw[au] # Last period's events stay readable (by the network and the cascade) until step()
        if not len(uids):
            return
        p, r, n = self.p, self.rng, len(uids)
        ppl = self.sim.people
        age, female = ppl.age.raw[uids], ppl.female.raw[uids]

        # 1. Last period's values
        vl_tm1 = self.vl.raw[uids].copy()
        cd4_tm1 = np.maximum(self.cd4.raw[uids], 0)
        vmax_tm1 = self.vmax.raw[uids].copy()
        self.vl_tm1[uids], self.cd4_tm1[uids], self.vmax_tm1[uids] = vl_tm1, cd4_tm1, vmax_tm1
        self.primary_tm1[uids] = self.primary.raw[uids]
        self.primary[uids] = False
        cmin_tm1 = self.cmin.raw[uids].copy()
        cmin_tm2, cmin_tm3 = self.cmin_tm1.raw[uids].copy(), self.cmin_tm2.raw[uids].copy()
        self.cmin_tm3[uids], self.cmin_tm2[uids], self.cmin_tm1[uids] = cmin_tm3, cmin_tm2, cmin_tm1
        resumec_tm1 = self.resumec.raw[uids].copy() # Never reset (as SAS), so tm2 = tm1 once set
        nactive_tm1 = self.nactive.raw[uids].copy()
        self.nactive_tm1[uids] = nactive_tm1
        tcur_tm1 = self.tcur.raw[uids].copy()
        self.tcur_tm1[uids] = tcur_tm1
        on = self.onart.raw[uids]
        self.tcur[uids] = np.where(on, tcur_tm1 + DT, np.nan)
        off = ~on & ~self.naive.raw[uids]
        toffart = np.where(off, self.toffart.raw[uids] + DT, np.nan)
        self.toffart[uids] = toffart
        adh_tm1 = self.adh.raw[uids].copy()
        self.adh_tm1[uids] = adh_tm1
        x4_tm1 = self.x4v.raw[uids].copy()
        naive = self.naive.raw[uids]

        # 2. X4 shift
        if p.x4:
            self.x4v[uids] = x4_tm1 | (r.random(n) < 10**vl_tm1*4e-7)

        # 3. Untreated VL
        vl = vl_tm1.copy()
        rise = naive | (toffart > 0.25)
        vl[rise] = np.minimum(vl_tm1[rise] + p.gx*0.02275 + 0.05*r.normal(size=rise.sum()) + (age[rise] - DT - 35)*0.00075, 6.5)

        # 4. Untreated CD4, as a change cc from cd4_tm1
        cc = np.full(n, np.nan)
        diff = cd4_tm1 - cmin_tm1
        nat = naive | ((toffart > 0) & (diff >= 0) & (diff < 300)) | ((toffart > 0) & resumec_tm1)
        dsq = CD4_VL_DROP[np.searchsorted(CD4_VL_EDGES, vl_tm1[nat], side='right')]*p.fx + p.sd_cd4*r.normal(size=nat.sum()) - 0.25*x4_tm1[nat]
        csqr = np.maximum(np.sqrt(cd4_tm1[nat]) + dsq, 0)
        cc[nat] = csqr**2 - cd4_tm1[nat]

        # 5. Interruption: rebound and CD4 fall
        first = (toffart > 0) & (toffart <= DT)
        vl[first] = vmax_tm1[first]
        resumec = resumec_tm1.copy()
        fall = lambda v, a, b, c: np.select([v >= 5, v >= 4.5], [a, b], c) + 10*r.normal(size=len(v))
        for k, (sel, floor, steps) in enumerate((
                (first, cmin_tm1, (-200, -160, -120)),
                ((toffart > DT) & (toffart <= 2*DT) & ~resumec_tm1, cmin_tm2, (-100, -90, -80)),
                ((toffart > 2*DT) & (toffart <= 3*DT) & ~resumec_tm1, cmin_tm3, (-80, -70, -60)))):
            c = fall(vl[sel], *steps)
            z = np.maximum(floor[sel], cd4_tm1[sel] + c)
            resumec[sel] |= (z == floor[sel])
            cc[sel] = c # The floor isn't carried to cd4 at step 7, as SAS's cd4 = cd4_tm1 + cc_tm1
        big = (toffart > 0) & (diff > 300)
        cc[big] = fall(vl[big], -200, -160, -120)
        self.resumec[uids] = resumec

        # 6. Adherence, for those on ART last period (they are still on it: the interventions come after)
        art = ~np.isnan(nactive_tm1) & (tcur_tm1 >= 0)
        adh = np.full(n, np.nan)
        a_u = uids[art]
        if len(a_u):
            adh[art] = self.draw_adherence(a_u, age[art], female[art])
        self.adh[uids] = adh

        # 7. The on-ART table
        cd4 = np.where(np.isnan(cc), cd4_tm1, cd4_tm1 + np.nan_to_num(cc))
        newmut = np.zeros(n)
        if art.any():
            t = self.table
            lev = np.clip(np.round(nactive_tm1[art]/0.25), 0, 12).astype(int)
            tc, vt = tcur_tm1[art], vl_tm1[art]
            per = np.where(tc < 0.25, 0, np.where((tc < 0.5) | (vt >= 4), 1, 2))
            i = (lev, per, adh_band(adh_tm1[art]), adh_band(adh[art]))
            kind, val = t['vl_kind'][i], t['vl_value'][i]
            v = np.select([kind == 0, kind == 1], [vmax_tm1[art] + val, p.v_min_art + val], val) + p.sd_v_art*r.normal(size=art.sum())
            reg = self.regimen.raw[uids[art]]
            pt = self.pt_cd4_rise(uids[art], tc)
            adj = self.cd4_art_adj(reg, nactive_tm1[art], age[art], female[art])
            c = adj + np.where(t['cd4_rise'][i] == 1, pt*t['cd4_value'][i], t['cd4_value'][i])
            c = np.where(c > 0, c*np.select([cd4_tm1[art] > 200, cd4_tm1[art] > 100], [0.7, 0.85], 1), c)
            k = np.where(NNRTI_REG[reg], t['newmut_nnrti'][i], t['newmut'][i])
            newmut[art] = np.minimum(k*(v + vt)/2*p.fold_change_mut_risk, 1)
            vl[art] = v
            cd4[art] = cd4_tm1[art] + c
        vl = np.clip(vl, 0, 6.5)
        cd4 = np.maximum(cd4, 0)
        cd4[art] = (np.sqrt(cd4[art]) + p.sd_cd4*r.normal(size=art.sum()))**2 # L11005: squared, as SAS (a negative sum flips sign)
        cap = (tcur_tm1 >= 0) & (cd4 > self.cmax.raw[uids])
        cd4[cap] = self.cmax.raw[uids[cap]] + 50*r.normal(size=cap.sum())
        self.vl[uids], self.cd4[uids] = vl, cd4
        self.vmax[uids] = np.fmax(self.vmax.raw[uids], vl)
        self.cmin[uids] = np.fmin(cmin_tm1, cd4)

        # 8. New mutations (last period's regimen: no one has changed regimen yet this step) and their loss
        self.new_mutations(uids, newmut)
        self.lose_mutations(uids)
        return

    def draw_adherence(self, uids, age, female):
        """ This period's adherence for those on ART last period (L9896-10019); toxicity, SW and POC-VL effects off """
        p, r, n, now = self.p, self.rng, len(uids), self.now()
        reg = self.regimen.raw[uids]
        adh = self.adhav.raw[uids] + self.adhvar.raw[uids]*r.normal(size=n)
        boost = now <= self.adh_boost_until.raw[uids]
        adh[boost] = 0.9 + 0.05*r.normal(size=boost.sum())
        adh -= np.where(MULTI_PILL[reg], self.red_adh_multi_pill.raw[uids], 0)
        tb_adc = (now - self.date_most_recent_tb.raw[uids] <= 0.5) | self.adc_tm1.raw[uids]
        adh -= np.where(tb_adc, p.red_adh_tb_adc, 0)
        f = r.random(n)
        f = np.where(PI_REG[reg], f/10, f)
        adh -= np.where(f < 0.010, 0.6, 0)
        adh = np.clip(np.round(adh, 3), 0, 1) # Missing (SAS second line) → 0, as SAS's `if adh lt 0`
        adh = np.where(np.isnan(adh), 0.0, adh)
        adh += np.where(NNRTI_REG[reg], p.add_eff_adh_nnrti, 0)
        e, r2 = r.random(n), r.random(n)
        band = np.clip(np.searchsorted(OVR_AGES, age, side='right') - 1, 0, len(OVR_AGES) - 1)
        down = np.where(female, OVR_WOMEN_DOWN[band], OVR_MEN[band])
        dn = (adh > 0.8) & (e < down)
        adh = np.where(dn, np.where(r2 < 0.33, 0.1, 0.65), adh)
        up = female & (age >= 20) & (adh < 0.8) & (e < OVR_WOMEN_UP[band])
        adh = np.where(up, 0.90, adh)
        return np.clip(adh, 0, 1)

    def pt_cd4_rise(self, uids, tcur_tm1):
        """ The person's CD4 rise speed, lower for fast risers after longer on the regimen (L9986-9990) """
        pt = self.patient_cd4_rise_art.raw[uids]
        div = np.select([(tcur_tm1 > 1) & (tcur_tm1 <= 3), (tcur_tm1 > 3) & (tcur_tm1 < 5), tcur_tm1 >= 5], [1.25, 4, 12], 1)
        return np.where(pt > 1, pt/div, pt)

    def cd4_art_adj(self, reg, nactive_tm1, age, female):
        """ Failing NNRTI (or DTG) regimen, age, PI and sex adjustments to the CD4 change on ART (L9993-10012) """
        fail = nactive_tm1 <= 2
        adj = np.where(NNRTI_REG[reg] & fail, self.p.poorer_cd4rise_fail_nn, 0.0)
        if self.p.poorer_cd4rise_fail_ii:
            adj = np.where(ON[reg, DRUGS.index('dol')] & fail, self.p.poorer_cd4rise_fail_nn, adj)
        return adj + (age - 40)*-0.3 + 3*PI_REG[reg] + 2*female

    def new_mutations(self, uids, newmut):
        """ Mutations arising, given the period's risk, on last period's regimen (L11079-11130, reduced) """
        p, r = self.p, self.rng
        hit = r.random(len(uids)) < newmut
        u = uids[hit]
        if not len(u):
            return
        on = ON[self.regimen.raw[u]]
        has = lambda d: on[:, DRUGS.index(d)]
        n = len(u)
        m = has('3tc') & ~self.m184v.raw[u] & (r.random(n) < 0.8)
        self.m184v[u[m]] = True
        pk = np.where(has('zdv'), 0.02, p.rate_res_ten)
        k = has('ten') & ~self.k65r.raw[u] & (r.random(n) < pk)
        self.k65r[u[k]] = True
        free = self.nnrti.raw[u] == 0
        for d in ('nev', 'efa'):
            sel = has(d) & free
            u1, u2 = r.random(n), r.random(n)
            lev = np.where(u1 < NN_P103[d], 1.0, np.where(u2 < NN_POTHER[d], 0.75, 0.0))
            self.nnrti[u[sel]] = np.maximum(self.nnrti.raw[u[sel]], lev[sel])
        ins = has('dol') & (r.random(n) < 1 - (1 - p.pr_res_dol)**5)
        self.insti[u[ins]] = True
        for c in ('m184v', 'k65r', 'insti'):
            getattr(self, f'e_{c}')[u] = getattr(self, f'e_{c}').raw[u] | getattr(self, c).raw[u]
        self.e_nnrti[u] = np.maximum(self.e_nnrti.raw[u], self.nnrti.raw[u])
        return

    def lose_mutations(self, uids):
        """ Acquired mutations lost from the majority virus off the drug (L11261-11290), and transmitted ones (L11317) """
        p, r, now, n = self.p, self.rng, self.now(), len(uids)
        on = ON[self.regimen.raw[uids]]
        on_c = {c: on[:, [DRUGS.index(d) for d in ds]].any(1) for c, ds in CLASSES.items()}
        free = {c: ~on_c[c] & ~(now - getattr(self, f'last_on_{c}').raw[uids] < DT) for c in CLASSES}
        started = now > self.yrart.raw[uids] # NaN (never) is False
        a = r.random((4, n))
        m = started & self.m184v.raw[uids] & free['3tc'] & (a[0] < 0.8)
        self.m184v[uids[m]] = False
        k = started & self.k65r.raw[uids] & free['ten'] & free['3tc'] & (a[1] < 0.6)
        self.k65r[uids[k]] = self.k65r_inf.raw[uids[k]]
        nn = started & (self.nnrti.raw[uids] > 0) & free['nnrti'] & (a[2] < p.rate_loss_acq_nnm_offart)
        self.nnrti[uids[nn]] = self.nnrti_inf.raw[uids[nn]]
        ii = started & self.insti.raw[uids] & free['dol'] & (a[3] < p.rate_loss_acq_iim_offart)
        self.insti[uids[ii]] = self.insti_inf.raw[uids[ii]]
        x = r.random((4, n))
        lp = p.rate_loss_persistence
        for c, cls, q, xi in (('m184v', '3tc', 3*lp, 0), ('k65r', 'ten', lp, 1), ('insti', 'dol', lp, 3)):
            lose = getattr(self, f'{c}_inf').raw[uids] & ~on_c[cls] & getattr(self, c).raw[uids] & (x[xi] < q)
            getattr(self, c)[uids[lose]] = False
        lose = (self.nnrti_inf.raw[uids] > 0) & ~on_c['nnrti'] & (self.nnrti.raw[uids] > 0) & (x[2] < lp)
        self.nnrti[uids[lose]] = 0.0
        return

    # %% After the interventions

    def update_resistance(self, uids):
        """ Regained mutations on the current regimen (L11355-11380), resistance levels and nactive (L12024-12164, reduced) """
        p = self.p
        on = ON[self.regimen.raw[uids]]
        has = lambda d: on[:, DRUGS.index(d)]
        for c, d in (('m184v', '3tc'), ('k65r', 'ten'), ('insti', 'dol')):
            back = getattr(self, f'e_{c}').raw[uids] & has(d)
            getattr(self, c)[uids[back]] = True
        back = (self.e_nnrti.raw[uids] > 0) & (has('efa') | has('nev'))
        self.nnrti[uids[back]] = np.maximum(self.nnrti.raw[uids[back]], self.e_nnrti.raw[uids[back]])
        e65, e184 = self.e_k65r.raw[uids], self.e_m184v.raw[uids]
        r3tc = np.where(e184, 0.75, np.where(e65, 0.25, 0.0))
        if p.zero_3tc_activity_m184:
            r3tc = np.where(e65, 1.0, r3tc) # As L12031: K65R (or Q151M), not M184V
        rten = np.where(e65, 1.0 if p.zero_tdf_activity_k65r else 0.75, 0.0)
        refa, rnev = self.nnrti_levels(self.e_nnrti.raw[uids])
        rdol = np.where(self.e_insti.raw[uids], 0.75, 0.0)
        self.r_nnrti[uids] = refa
        r = dict(zdv=0, **{'3tc': r3tc}, ten=rten, efa=refa, nev=rnev, dol=rdol, taz=0, lpr=0)
        nod = on.sum(1)
        nact = nod - sum(has(d)*r[d] for d in DRUGS)
        nact = nact - p.zdv_potency_p75*has('zdv')*0.25
        nact = nact + p.pir_higher_potency*(has('taz')*(1 - r['taz']) + has('lpr')*(1 - r['lpr']))
        nact = nact + has('dol')*p.dol_higher_potency*(1 - rdol)
        nact = nact + has('efa')*0.5*(1 - refa)
        nact = np.maximum(np.floor(nact/0.25 + 0.5)*0.25 - p.is_red_activity, 0) # SAS round(): halves away from zero
        self.nactive[uids] = np.where(nod > 0, nact, np.nan)
        return

    def nnrti_levels(self, lev):
        """ (r_efa, r_nev) from the NNRTI level: 1 K103N, 0.75 Y181C/G190A (L12059-12100) """
        e = self.p.nnrti_res_no_effect
        if e == 0:
            refa, rnev = np.where(lev >= 1, 1.0, np.where(lev > 0, 0.75, 0.0)), np.where(lev > 0, 1.0, 0.0)
        elif e == 0.25:
            refa, rnev = np.where(lev > 0, 0.75, 0.0), np.where(lev >= 1, 0.75, np.where(lev > 0, 1.0, 0.0))
        elif e == 0.5:
            refa = rnev = np.where(lev > 0, 0.5, 0.0)
        else:
            refa = rnev = np.where(lev > 0, 0.25 if e == 0.75 else 0.0, 0.0)
        return refa, rnev

    def step(self):
        """ Resistance and nactive of the current regimen; WHO3, TB, ADC and HIV death (L12387-12740, collapsed) """
        ppl = self.sim.people
        au = ppl.auids
        inf = au[self.infected.raw[au]]
        self.update_resistance(inf)
        self.who3[au] = self.tb[au] = self.adc[au] = False # Last period's events, read by the cascade before this, end here
        self.new_uids = ss.uids(np.concatenate(self._new)) if self._new else ss.uids()
        self.step_mtct()
        uids = inf[self.ti_infected.raw[inf] < self.ti]
        self.newly_symptomatic = self.dead_uids = ss.uids()
        self.dead_onart = np.zeros(0, bool)
        if not len(uids):
            return
        p, r, n, now = self.p, self.rng, len(uids), self.now()
        cd4, vl, age, on = self.cd4.raw[uids], self.vl.raw[uids], ppl.age.raw[uids], self.onart.raw[uids]
        base = BASE_CD4_RATE[np.clip(np.searchsorted(BASE_CD4_EDGES, cd4, side='right') - 1, 0, None)]
        base = base*BASE_VL_FACTOR[np.searchsorted(BASE_VL_EDGES, vl, side='right')]*(age/38)**1.2*p.fold_change_in_risk_base_rate
        artf = np.where(on, p.ind_effect_art_hiv_disease_death, 1.0)
        pcp = on & bool(p.pcp_p_on_art)
        risk = lambda rate: 1 - np.exp(-DT*rate)
        who3_rate = base*p.fold_incr_who3*artf
        non_tb = r.random(n) <= risk(who3_rate*4/5)
        tb = r.random(n) <= risk(who3_rate/5)
        adc = r.random(n) <= risk(base*artf*np.where(pcp, 0.8, 1.0)) # One hazard for the three ADC kinds (independent hazards add)
        kind = np.searchsorted(np.cumsum([1 - p.prop_adc_crypm - p.prop_adc_sbi, p.prop_adc_crypm]), r.random(n), side='right') # 0 other, 1 crypm, 2 sbi
        early = r.random(n)
        tb_m = np.where(early < 1 - p.tb_base_prob_diag_l, p.incr_death_rate_tb*p.rel_rate_death_tb_diag_e, p.incr_death_rate_tb)
        inc = np.array([p.incr_death_rate_oth_adc, p.incr_death_rate_crypm, p.incr_death_rate_sbi])
        rel = np.array([p.rel_rate_death_oth_adc_diag_e, p.rel_rate_death_crypm_diag_e, p.rel_rate_death_sbi_diag_e])
        diag_l = np.array([p.oth_adc_base_prob_diag_l, p.crypm_base_prob_diag_l, p.sbi_base_prob_diag_l])
        adc_m = inc[kind]*np.where(early < 1 - diag_l[kind], rel[kind], 1)
        death_rate = base*p.fold_decr_hivdeath*np.where(tb & ~adc, tb_m, 1)*np.where(adc, adc_m, 1)*artf*np.where(pcp, p.effect_pcp_p_death_rate, 1.0)
        dead = r.random(n) <= risk(death_rate)
        who4_death = dead & (r.random(n) < 0.85)
        self.who3[uids], self.tb[uids], self.adc[uids] = non_tb | tb, tb, adc
        self.date_most_recent_tb[uids[tb]] = now
        first4 = (adc | who4_death) & ~self.who4.raw[uids]
        self.who4[uids[first4]] = True
        aids = uids[adc & np.isnan(self.dateaids.raw[uids])]
        self.dateaids[aids] = now
        self.dcause[uids[dead]] = np.where(who4_death[dead], 1, 2)
        self.newly_symptomatic = uids[non_tb | tb | adc]
        self.dead_uids = uids[dead]
        self.dead_onart = np.asarray(on[dead], bool) # Status at death (on_death() clears onart)
        if len(self.dead_uids):
            ppl.request_death(self.dead_uids, cause=self)
        return

    # %% Results

    def on_death(self, uids):
        super().on_death(uids)
        self.infected[uids] = False
        self.onart[uids] = False
        return

    def record_states(self):
        super().record_states()
        au = self.sim.people.auids
        inf, on = self.infected.raw[au], self.onart.raw[au]
        self.results.n_infected[self.ti] = np.count_nonzero(inf)
        self.results.n_on_art[self.ti] = np.count_nonzero(on)
        self.results.n_vl1000_on_art[self.ti] = np.count_nonzero(on & (self.vl.raw[au] < 3))
        return

    def record_events(self):
        super().record_events()
        res, ppl = self.results, self.sim.people
        res.new_infections[self.ti] = len(self.new_uids)
        res.hiv_deaths[self.ti] = len(ppl.died_of(self)) if hasattr(ppl, 'died_of') else len(self.dead_uids)
        au = ppl.auids
        res.who3_events[self.ti] = np.count_nonzero(self.who3.raw[au])
        res.tb_events[self.ti] = np.count_nonzero(self.tb.raw[au])
        res.adc_events[self.ti] = np.count_nonzero(self.adc.raw[au])
        res.births_hiv[self.ti], res.mtct_birth[self.ti], res.mtct_bf[self.ti] = self.n_births_hiv, self.n_mtct_birth, self.n_mtct_bf
        self.n_births_hiv = self.n_mtct_birth = self.n_mtct_bf = 0
        return

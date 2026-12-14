"""
Synthesis′ network part (docs/synthesis/core_interfaces.md): HIV Synthesis's sexual behaviour as an `ss.Network`, after
`hiv_synthesis_MLW21Jan25.sas` (UCL, Figshare deposit of the PLoS Med 2026 deaths paper; line numbers below are that
file's). Time step 3 months. Ages and sexes come from the people; HIV, VL and cascade states from the disease (`hiv`)
and, for diagnosis, whichever module has `registd`.

Each step, for people aged 15–64 (Synthesis's section 3B, 3366–4480):
- **New condomless partners `newp`**: a Markov chain on last step's count, by sex (men: 15 sampled 4-category matrices,
  0 / 1–3 / 4–9 / ≥10, with fixed spreads up to 35; women: 15 sampled 2-category matrices, spreads up to 3, or up to 9
  under 25; 3519–3826). The chances of having any are multiplied by `rred`, the product of `newp_factor`, the age
  profile `rred_a` (one of 4, rescaled by the partner-demand feedback below), lifelong low risk `rred_p`, AIDS (×0.2),
  diagnosis (`ch_risk_diag_newp` for 6 months, then its square root), the calendar trend `rred_rc`, the men/women
  balance `rred_balance` (a step function of the previous step's men's minus women's total newp), concurrency with a
  long-term partner (`conc_ep`) and, optionally, poor adherence (3392–3516).
- **Sex work**: women with `life_sex_risk` ≥ 2 start and stop; while selling sex, newp moves between 5 levels (0, 1–3,
  4–20, 21–50, 51–150), capped at 30 over age 30, reduced by trend (3920–4120).
- **The rred_a feedback**: at the end of each step, men's demand for women in each 10-year band (from the men's mixing
  matrix and men's total newp by band) is set against that band's women's own newp, and the reverse; a ratio outside
  0.90–1.11 multiplies that band's rred_a, cumulatively (3392–3414, 21869–21982). In Synthesis the multipliers are
  kept on each person and applied only in steps when the person is 15–64, so someone who turns 15 in 2010 hasn't had
  the 1990–2010 ones; that is reproduced (a cumulative product per step, and each person's step of entry).
- **One age band for all of this step's new partners**, drawn per person from the sampled mixing matrix of their sex
  (5 ten-year bands; 5505–6110).
- **The long-term partner `ep`**, at most one, virtual: ending (3 types, 0.25 / 0.05 / 0.02 per step × trend, more
  after either's diagnosis, men/women band balance) and forming (`eprate`, /2, /3, /5 with age; 4152–4246); the
  partner's infection `epi` (if monogamous, the share for the partner's sex and band with an ep and no new partners,
  only by the person's own VL; otherwise at the incidence among people with an ep and new partners), the balancing
  terms (`ep_incidence_factor`, the forced reset when infected partners outnumber, the 10% reset, dissolution of
  concordant couples by `r_hiv_epi_both`), and the partner's cascade (`epdiag`, `epart`, `epvls`, at population
  shares, throttled by how far partners lag; 4300–4480).
- **The STI cofactor** `sti` (acquired at newp_tm1/20, kept at newp_tm1/5 a step; 3380–3388), read by transmission.

The population totals that feed all of this are those of the previous step (`self.totals`), computed at the end of
each step as Synthesis does (section 5, 21395–21982), over people alive and aged 15–64. Absolute-count thresholds in
the balancing (written for Synthesis's 100,000 people) are applied to counts scaled to 100,000 (`pop_scale`).

Edges (only with `mode='traced'`): one per new partner, one way from the partner (p1) to the person (p2), lasting one
step, `kind` 0. Partners are real agents of the opposite sex in the person's chosen age band, drawn in proportion to
their newp in the previous step (the people the totals count). By default the number of infected partners keeps
Synthesis's distribution, min(Poisson(newp × the band's newp-weighted prevalence), newp) (6116–6119), and those are
drawn from the band's people with HIV, the rest from those without (`cap='poisson'`); `cap='binomial'` draws every
partner from the whole band instead (each infected with the band's prevalence independently).

Deliberate departures (see the report of 13 Dec): MSM and PWID are off; the SW programme, condom-intervention and
COVID branches are off; the ≥10 men's spread uses a fresh uniform where Synthesis reuses the step's earlier `e` (3624; to clarify with UCL); people 65
and over have newp 0 (Synthesis leaves their last value, which only enters some totals).
"""
import numpy as np
import starsim as ss

# Men's newp transition matrices (3519–3612): sex_beh_trans_matrix_m → rows by newp_tm1 category (0, 1–3, 4–9, ≥10),
# columns the weights s1..s4 of newp 0, 1–3, 4–9, ≥10 (s2..s4 are multiplied by rred, then all normalised)
TRANS_M = {
    1: [[0.995, 0.005, 0.005, 5e-05], [0.95, 0.03, 0.02, 5e-05], [0.03, 0.07, 0.9, 0.00025], [0.0, 0.0, 0.05, 0.95]],
    2: [[0.95, 0.03, 0.02, 0.0005], [0.93, 0.05, 0.02, 0.0005], [0.2, 0.2, 0.6, 0.0025], [0.0, 0.0, 0.4, 0.6]],
    3: [[0.995, 0.005, 0.005, 0.0001], [0.95, 0.03, 0.02, 0.0001], [0.03, 0.07, 0.9, 0.0005], [0.04, 0.04, 0.09, 0.83]],
    4: [[0.95, 0.03, 0.02, 0.001], [0.93, 0.05, 0.02, 0.001], [0.2, 0.2, 0.6, 0.005], [0.04, 0.08, 0.21, 0.67]],
    5: [[0.995, 0.005, 0.005, 2.5e-05], [0.95, 0.03, 0.02, 2.5e-05], [0.03, 0.07, 0.9, 0.000125], [0.0, 0.0, 0.05, 0.95]],
    6: [[0.95, 0.03, 0.02, 0.00025], [0.93, 0.05, 0.02, 0.00025], [0.2, 0.2, 0.6, 0.00125], [0.0, 0.0, 0.4, 0.6]],
    7: [[0.9, 0.06, 0.04, 0.0005], [0.99, 0.005, 0.005, 0.0005], [0.2, 0.2, 0.6, 0.0025], [0.0, 0.0, 0.4, 0.6]],
    8: [[0.9, 0.06, 0.04, 0.001], [0.99, 0.005, 0.005, 0.001], [0.2, 0.2, 0.6, 0.005], [0.04, 0.08, 0.21, 0.67]],
    9: [[0.75, 0.15, 0.1, 0.001], [0.93, 0.05, 0.02, 0.001], [0.95, 0.03, 0.01, 0.01], [0.95, 0.03, 0.01, 0.01]],
    10: [[0.75, 0.15, 0.1, 0.00025], [0.93, 0.05, 0.02, 0.00025], [0.8, 0.1, 0.05, 0.05], [0.8, 0.1, 0.05, 0.05]],
    11: [[0.99, 0.01, 0.0, 0.0], [0.05, 0.95, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]],
    12: [[0.95, 0.05, 0.0, 0.0], [0.5, 0.5, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]],
    13: [[0.9, 0.1, 0.0, 0.0], [0.75, 0.25, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]],
    14: [[0.75, 0.25, 0.0, 0.0], [0.95, 0.05, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]],
    15: [[0.75, 0.25, 0.0, 0.0], [0.85, 0.15, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0]],
}
# Women's (3742–3806): rows newp_tm1 0 / ≥1, columns s1 (newp 0), s2 (newp ≥1, × rred)
TRANS_W = {
    1: [[0.995, 0.005], [0.99, 0.01]], 2: [[0.995, 0.005], [0.98, 0.02]], 3: [[0.995, 0.005], [0.95, 0.05]],
    4: [[0.995, 0.005], [0.85, 0.15]], 5: [[0.995, 0.005], [0.75, 0.25]], 6: [[0.99, 0.01], [0.99, 0.01]],
    7: [[0.99, 0.01], [0.98, 0.02]], 8: [[0.99, 0.01], [0.95, 0.05]], 9: [[0.9, 0.1], [0.99, 0.01]],
    10: [[0.99, 0.01], [0.75, 0.25]], 11: [[0.98, 0.02], [0.99, 0.01]], 12: [[0.95, 0.05], [0.99, 0.01]],
    13: [[0.98, 0.02], [0.95, 0.05]], 14: [[0.98, 0.02], [0.85, 0.15]], 15: [[0.99, 0.01], [0.75, 0.25]],
}
# Age mixing of new partners (5505–6110, the per-person draws): sex_age_mixing_matrix → [own 10-year band][partner's band]
MIX_M = {
    1: [[0.865, 0.11, 0.025, 0, 0], [0.47, 0.43, 0.1, 0, 0], [0.3, 0.5, 0.2, 0, 0], [0.43, 0.3, 0.23, 0.03, 0.01], [0.18, 0.18, 0.27, 0.27, 0.1]],
    2: [[0.865, 0.11, 0.025, 0, 0], [0.47, 0.43, 0.1, 0, 0], [0.2, 0.35, 0.4, 0.05, 0], [0.15, 0.23, 0.25, 0.3, 0.07], [0.05, 0.08, 0.25, 0.3, 0.32]],
    3: [[0.9, 0.05, 0.02, 0.02, 0.01], [0.44, 0.43, 0.1, 0.02, 0.01], [0.2, 0.34, 0.4, 0.05, 0.01], [0.15, 0.23, 0.25, 0.3, 0.07], [0.05, 0.08, 0.25, 0.3, 0.32]],
    4: [[0.93, 0.05, 0.01, 0.01, 0], [0.5, 0.4, 0.08, 0.01, 0.01], [0.2, 0.34, 0.41, 0.05, 0], [0.15, 0.2, 0.25, 0.37, 0.03], [0.05, 0.08, 0.2, 0.4, 0.27]],
    5: [[0.94, 0.05, 0.01, 0, 0], [0.5, 0.4, 0.08, 0.01, 0.01], [0.4, 0.4, 0.15, 0.04, 0.01], [0.3, 0.3, 0.25, 0.1, 0.05], [0.3, 0.3, 0.3, 0.05, 0.05]],
    6: [[0.94, 0.05, 0.01, 0, 0], [0.5, 0.4, 0.08, 0.02, 0], [0.5, 0.35, 0.1, 0.05, 0], [0.5, 0.35, 0.1, 0.05, 0], [0.5, 0.3, 0.1, 0.05, 0.05]],
}
MIX_W = {
    1: [[0.43, 0.34, 0.12, 0.1, 0.01], [0.09, 0.49, 0.3, 0.1, 0.02], [0.03, 0.25, 0.34, 0.25, 0.13], [0, 0, 0.05, 0.7, 0.25], [0, 0, 0, 0.1, 0.9]],
    2: [[0.43, 0.415, 0.12, 0.03, 0.005], [0.09, 0.5, 0.35, 0.05, 0.01], [0.03, 0.25, 0.34, 0.25, 0.13], [0, 0, 0.05, 0.7, 0.25], [0, 0, 0, 0.1, 0.9]],
    3: [[0.25, 0.55, 0.15, 0.03, 0.02], [0.09, 0.5, 0.35, 0.05, 0.01], [0.03, 0.25, 0.34, 0.25, 0.13], [0, 0, 0.05, 0.7, 0.25], [0, 0, 0, 0.1, 0.9]],
    4: [[0.05, 0.55, 0.35, 0.03, 0.02], [0.03, 0.52, 0.4, 0.03, 0.02], [0.03, 0.05, 0.57, 0.3, 0.05], [0, 0, 0.05, 0.7, 0.25], [0, 0, 0, 0.1, 0.9]],
    5: [[0.05, 0.45, 0.3, 0.15, 0.05], [0.01, 0.4, 0.39, 0.15, 0.05], [0.01, 0.07, 0.47, 0.3, 0.15], [0, 0, 0.05, 0.7, 0.25], [0, 0, 0, 0.1, 0.9]],
    6: [[0.2, 0.2, 0.2, 0.2, 0.2], [0, 0.25, 0.25, 0.25, 0.25], [0.01, 0.01, 0.32, 0.33, 0.33], [0, 0, 0.05, 0.7, 0.25], [0, 0, 0, 0.1, 0.9]],
}
# The demand used by the rred_a feedback (21869–21968) is the same matrices except one cell: men's matrix 3, men 35–44
# with women 55–64 is 0.01 in the per-person draw (5815ff) and 0 in the demand
MIX_DEMAND_M = {k: [list(r) for r in v] for k, v in MIX_M.items()}
MIX_DEMAND_M[3][2][4] = 0.0
MIX_DEMAND_W = MIX_W

# Age profiles of rred_a (1530–1580): rred_a_p → (men, women) by 5-year band 15–19 … 60–64
RRED_A = {
    1: ([0.30, 0.40, 0.85, 1.00, 0.85, 0.50, 0.40, 0.35, 0.20, 0.15], [1.80, 1.80, 1.00, 0.80, 0.50, 0.35, 0.30, 0.10, 0.03, 0.02]),
    2: ([0.65, 0.65, 1.20, 1.20, 0.65, 0.50, 0.45, 0.40, 0.35, 0.30], [1.10, 1.10, 1.00, 0.85, 0.55, 0.45, 0.35, 0.25, 0.20, 0.20]),
    3: ([0.05, 0.20, 1.00, 1.00, 0.65, 0.50, 0.45, 0.35, 0.25, 0.15], [2.50, 2.50, 1.00, 0.85, 0.55, 0.45, 0.35, 0.03, 0.01, 0.01]),
    4: ([0.05, 0.30, 0.80, 0.70, 0.65, 0.50, 0.45, 0.35, 0.25, 0.15], [3.00, 3.00, 1.00, 0.85, 0.40, 0.30, 0.15, 0.03, 0.01, 0.01]),
}

# Sex work (966–995): sw_trans_matrix → (initial newp level probabilities, level transitions [from level][to level])
SW_TRANS = {
    1: ([0.05, 0.93, 0.01, 0.005, 0.005],
        [[0.75, 0.24, 0.01, 0, 0], [0.22, 0.75, 0.03, 0, 0], [0.01, 0.05, 0.93, 0.005, 0.005], [0, 0, 0.03, 0.95, 0.02], [0, 0, 0, 0.05, 0.95]]),
    2: ([0.20, 0.75, 0.03, 0.01, 0.01],
        [[0.99, 0.01, 0, 0, 0], [0.01, 0.98, 0.01, 0, 0], [0, 0.01, 0.98, 0.01, 0], [0, 0, 0.01, 0.98, 0.01], [0, 0, 0, 0.01, 0.99]]),
    3: ([0.20, 0.75, 0.03, 0.01, 0.01],
        [[0.20, 0.80, 0, 0, 0], [0.09, 0.90, 0.01, 0, 0], [0, 0.01, 0.98, 0.01, 0], [0, 0.01, 0.01, 0.97, 0.01], [0, 0.01, 0.01, 0.08, 0.90]]),
}
SW_INIT_NEWP = np.array([0, 3, 20, 50, 150]) # newp_tm1 given at the start of sex work, by level (3958–3963)

# One run's parameters with their SAS names (199–330, 615–630): the modal or a representative value of each draw. A
# run normally passes pars.sample()'s draw, which overrides these.
DEFAULTS = dict(
    sex_beh_trans_matrix_m=4, sex_beh_trans_matrix_w=8, sex_age_mixing_matrix_m=1, sex_age_mixing_matrix_w=1,
    rred_a_p=3, newp_factor=1, rred_initial=1, p_rred_p=0.3, p_hsb_p=0.08, conc_ep=1, higher_newp_with_lower_adhav=0,
    ch_risk_diag=0.8, ch_risk_diag_newp=0.8, ych_risk_beh_newp=0.8, ych2_risk_beh_newp=1.0, ych_risk_beh_ep=0.9,
    eprate=0.1, rate_sti=1/20, rate_persist_sti=1/5,
    # Which reading of SAS 3321-3323 (the in-loop %sample calls after `*In 2021`, synth_pars.py note 5): 'run' (the
    # run-level ych_risk_beh_newp, ych2_risk_beh_newp, a trend) or 'quarter' (SAS runs the macro calls: each person's
    # values are redrawn each quarter, after rred_rc is computed; ych_risk_beh_newp from the previous quarter's
    # uniform, ych2_risk_beh_newp from a fresh one, so rred_rc uses the draws of one and two quarters before)
    ych_reading='run',
    # Traced mode only, a diagnostic departure: weight partners by their newp of the previous step ('lagged',
    # Synthesis's t_ totals) or of this step ('current')
    pool_newp='lagged',
    rr_sw_age_1519=0.80, rr_sw_age_2534=0.30, rr_sw_age_3549=0.03, rr_sw_life_sex_risk_3=10, rr_sw_prev_sw=10,
    age_effect_stop_sexwork=3, base_rate_sw=0.002, base_rate_stop_sexwork=0.015, sw_trans_matrix=2, p_rred_sw_newp=0.03,
    art_intro_date=2004,
    fold_change_w=2, fold_change_yw=6, fold_change_sti=2, # Also transmission's (transmission.DEFAULTS)
)

# SAS 3322-3323's distributions (synth_pars.IN_LOOP): (values, probabilities) of ych_risk_beh_newp, ych2_risk_beh_newp
IN_LOOP_DISTS = (([0.5, 0.6, 0.7, 0.8, 0.9, 1.0], [0.05, 0.15, 0.30, 0.35, 0.10, 0.05]),
                 ([0.975, 0.990, 0.995, 1, 1/0.995, 1/0.990, 1/0.975], [0.05, 0.05, 0.15, 0.5, 0.15, 0.05, 0.05]))

AGE5 = np.array([15, 25, 35, 45, 55, 65]) # Synthesis's 10-year bands, 1–5 (ageg)


def band5(age):
    """ Synthesis's 10-year band 1–5 of each age (0 outside 15–64) """
    b = np.searchsorted(AGE5, age, side='right')
    return np.where((age >= 15) & (age < 65), b, 0)


def band10(age):
    """ The 5-year band 0–9 of each age 15–64 (rred_a's), clipped """
    return np.clip(((age - 15)//5).astype(int), 0, 9)


def sas_round(x):
    """ SAS round(x, 1): halves away from zero """
    return np.sign(x)*np.floor(np.abs(x) + 0.5)


BAL_EDGES = [-10000, -3000, -500, -400, -300, -200, -100, 100, 200, 300, 400, 500, 3000, 10000]
BAL_M = [10, 1/.7, 1/.7, 1/.75, 1/.8, 1.11, 1.03, 1, 0.97, 0.90, 0.80, 0.75, 0.70, 0.70, 0.10]
BAL_W = [0.10, 0.7, 0.7, 0.75, 0.8, 0.90, 0.97, 1, 1.03, 1.11, 1/.8, 1/.75, 1/.7, 1/.7, 10]


def balance(d):
    """ rred_balance for (men, women) from d_s_newp, men's minus women's total newp (3486–3515); missing counts as
    below −10,000, as in SAS """
    i = 0 if np.isnan(d) else int(np.searchsorted(BAL_EDGES, d, side='right'))
    return BAL_M[i], BAL_W[i]


def lt(x, v):
    """ SAS `x < v` with x possibly missing (NaN): missing is below every number """
    return np.isnan(x) | (x < v)


def between(lo, x, hi, lo_closed=True):
    """ SAS `lo <= x < hi` (or `lo < x < hi`), x possibly missing: false if missing unless lo is missing too """
    x = np.asarray(x, float)
    ok = ~np.isnan(x)
    return ok & ((x >= lo) if lo_closed else (x > lo)) & (x < hi)


def pick(cum, u):
    """ The index of each draw u in rows of cumulative probabilities (normalised by the last column) """
    return (u[:, None]*cum[:, -1:] >= cum).sum(1)


class SynthPartners(ss.Network):
    """
    HIV Synthesis's new partners and virtual long-term partner: see the module docstring

    Args:
        pars (dict): one run's parameters by their SAS names (pars.sample()'s draw); missing ones from DEFAULTS
        mode (str): 'proportional' (no edges: transmission draws partners from the totals, as Synthesis) or 'traced'
        cap (str): in traced mode, 'poisson' (Synthesis's number of infected partners) or 'binomial' (see the docstring)
        pop_scale (float): Synthesis's population (100,000) over this one's, for the absolute thresholds (by default
            100,000 over the cohort of the demographics module that has `n_cohort`, SynthPop, whose people under 15 at
            the start don't exist yet; else over the number of people at the start)
        feedback (bool): Synthesis's balancing of new partners, rred_balance and the rred_a rescaling (False, not in
            Synthesis, holds each person's rred fixed, e.g. to check the transition matrices' stationary behaviour)
    """
    one_way = True
    one_step = True

    def __init__(self, pars=None, mode='proportional', cap='poisson', pop_scale=None, feedback=True, name='synth_partners', seed_offset=3101, **kwargs):
        super().__init__(name=name, **kwargs)
        assert mode in ('proportional', 'traced') and cap in ('poisson', 'binomial')
        self.sp = {**DEFAULTS, **{k: v for k, v in (pars or {}).items() if k in DEFAULTS}}
        assert self.sp['ych_reading'] in ('run', 'quarter') and self.sp['pool_newp'] in ('lagged', 'current')
        self.mode, self.cap, self.pop_scale, self.feedback, self.seed_offset = mode, cap, pop_scale, feedback, seed_offset
        self.meta.kind = np.int8
        self.define_states(
            ss.FloatArr('newp', default=0.0), ss.FloatArr('newp_tm1', default=0.0),
            ss.IntArr('age_band_newp', default=0), # 1–5, the band of this step's new partners; 0 none
            ss.BoolArr('ep', default=False), ss.BoolArr('ep_tm1', default=False), ss.IntArr('ep_type', default=0), # lep: 1–3
            ss.BoolArr('epi', default=False), ss.BoolArr('epi_tm1', default=False),
            ss.BoolArr('epdiag', default=False), ss.BoolArr('epdiag_tm1', default=False), ss.BoolArr('epdiag_tm2', default=False),
            ss.BoolArr('epart', default=False), ss.BoolArr('epart_tm1', default=False),
            ss.BoolArr('epvls', default=False), ss.BoolArr('epvls_tm1', default=False),
            ss.BoolArr('epmono', default=False),
            ss.BoolArr('sw', default=False), ss.BoolArr('ever_sw', default=False), ss.IntArr('life_sex_risk', default=2),
            ss.FloatArr('rred_p', default=1.0), ss.FloatArr('rred', default=1.0),
            ss.BoolArr('sti', default=False),
            ss.BoolArr('registd_tm1', default=False), ss.BoolArr('registd_tm2', default=False),
            ss.FloatArr('ti_registd'), # The step diagnosis was first seen (Synthesis's date1pos)
            ss.IntArr('ti_active', default=-1), # The first step aged 15–64 (for the rred_a feedback); -1 not yet
            ss.FloatArr('ych_now'), ss.FloatArr('ych2_now'), ss.FloatArr('ych_u'), # ych_reading='quarter': each person's draws
        )
        self.totals = {}
        return

    # %% Setup

    def init_pre(self, sim):
        super().init_pre(sim)
        self.rng = np.random.default_rng(sim.pars.rand_seed + self.seed_offset)
        self.rng_partners = np.random.default_rng(sim.pars.rand_seed + self.seed_offset + 1) # Its own, so the behaviour is the same in both modes
        self.rng_ych = np.random.default_rng(sim.pars.rand_seed + self.seed_offset + 2)
        sp = self.sp
        self.trans_m = np.array(TRANS_M[int(sp['sex_beh_trans_matrix_m'])])
        self.trans_w = np.array(TRANS_W[int(sp['sex_beh_trans_matrix_w'])])
        self.mix = {1: np.array(MIX_M[int(sp['sex_age_mixing_matrix_m'])]), 0: np.array(MIX_W[int(sp['sex_age_mixing_matrix_w'])])} # By male
        self.mix_demand = {1: np.array(MIX_DEMAND_M[int(sp['sex_age_mixing_matrix_m'])]), 0: np.array(MIX_DEMAND_W[int(sp['sex_age_mixing_matrix_w'])])}
        m, w = RRED_A[int(sp['rred_a_p'])]
        self.rred_a0 = {1: np.array(m), 0: np.array(w)}
        self.sw_init, self.sw_lev = (np.array(x) for x in SW_TRANS[int(sp['sw_trans_matrix'])])
        self.log_g = {-1: np.zeros((2, 5))} # Cumulative log rred_a multipliers by (female, male) × 10-year band, after each step's rescaling, by step
        self.pool = None
        return

    def init_post(self, add_pairs=False):
        super().init_post(add_pairs=False)
        ppl = self.sim.people
        if self.pop_scale is None:
            cohort = next((d.n_cohort for d in self.sim.demographics() if hasattr(d, 'n_cohort')), None)
            self.pop_scale = 100_000/(cohort or len(ppl))
        self.initial_behaviour(ppl.auids)
        self.compute_totals()
        return

    def initial_behaviour(self, uids):
        """ Risk group, newp, sex work and ep at the start (1505–1729), for people 15–64 then; lifelong risk for all """
        sp, rng, ppl = self.sp, self.rng, self.sim.people
        n = len(uids)
        r = rng.random(n)
        low = r < sp['p_rred_p']
        self.rred_p[uids] = np.where(low, 1e-5, 1.0)
        female = ppl.female.raw[uids]
        lsr = np.where(low, 1, np.where(1 - sp['p_hsb_p'] < r, 3, 2))
        self.life_sex_risk[uids] = np.where(female, lsr, 2)
        age = ppl.age.raw[uids]
        act = (age >= 15) & (age < 65)
        u = uids[act]
        a, f = age[act], female[act]
        male = ~f
        rred = sp['newp_factor']*self.rred_a_now(u, a, f)*self.rred_p[u]*sp['rred_initial']
        newp = np.zeros(len(u))
        # Men: s = 0.85, 0.10, 0.05, 0.003 (1592), with their own spreads
        s = np.column_stack([np.full(len(u), 0.85), 0.10*rred, 0.05*rred, 0.003*rred])
        g = pick(np.cumsum(s, 1), rng.random(len(u)))
        e = rng.random(len(u))
        newp = np.where(g == 1, np.select([e < 0.7, e < 0.9], [1, 2], 3), newp)
        newp = np.where(g == 2, 4 + np.searchsorted([0.22, 0.42, 0.60, 0.76, 0.90], e, side='right'), newp)
        newp = np.where(g == 3, np.array([10, 15, 20, 25, 30, 35])[np.searchsorted([0.22, 0.42, 0.60, 0.76, 0.90], rng.random(len(u)), side='right')], newp)
        # Women: s = 0.97, 0.03 (1620)
        gw = rng.random(len(u)) >= 0.97/(0.97 + 0.03*rred)
        e = rng.random(len(u))
        nw = np.where(e < 0.85, 1, np.where(e < 0.95, 2, 3))
        nw = np.where(a < 25, 1 + np.searchsorted([0.30, 0.50, 0.65, 0.77, 0.86, 0.92, 0.96, 0.98], e, side='right'), nw)
        newp = np.where(male, newp, np.where(gw, nw, 0))
        # Sex work at the start (1645–1690)
        p = np.select([a < 20, a < 25, a < 40, a < 50], [0.04, 0.02, 0.01, 0.002], 0.0)
        p = np.where(self.life_sex_risk[u] == 3, 3*p, p)
        sw = f & (self.life_sex_risk[u] >= 2) & (rng.random(len(u)) < p)
        e = rng.random(len(u))
        lo = np.select([e < 0.5, e < 0.95, e < 0.99], [1, 4, 21], 51)
        hi = np.select([e < 0.5, e < 0.95, e < 0.99], [3, 20, 50], 151)
        q = rng.random(len(u))
        nsw = np.where(e < 0.1, 0, np.where(e < 0.5, np.select([q < 0.7, q < 0.85], [1, 2], 3), sas_round(lo + rng.random(len(u))*(hi - lo))))
        nsw = np.where(a > 30, np.minimum(30, nsw), nsw)
        newp = np.where(sw, nsw, newp)
        self.sw[u] = sw
        self.ever_sw[u] = sw
        # ep (1700–1715)
        b = band5(a)
        u2 = rng.random(len(u))
        ep = u2 < np.array([0, 0.4, 0.5, 0.6, 0.6, 0.6])[b]
        d = rng.random(len(u))
        lep = np.where(d < 0.33, 1, np.where((d < 0.66) | ((b == 4) & (d < 0.80)) | (b == 5), 2, 3))
        self.newp[u] = newp
        self.ep[u] = ep
        self.ep_type[u] = np.where(ep, lep, 0)
        self.ti_active[u] = 0
        return

    # %% Helpers

    @property
    def hiv(self):
        return self.sim.diseases.hiv

    def registd(self, uids):
        """ Diagnosed: from the module that has `registd` (the cascade; or the disease, e.g. a test double) """
        for mod in list(self.sim.interventions()) + [self.hiv]:
            if hasattr(mod, 'registd'):
                return np.asarray(mod.registd.raw[uids], bool)
        return np.zeros(len(uids), bool)

    def year(self):
        return self.t.now('year')

    def rred_rc(self, year, u=None):
        """ The calendar trend in new partners (3311–3319): run-level, or each person's (`u`) with ych_reading='quarter' """
        y1, y2 = self.sp['ych_risk_beh_newp'], self.sp['ych2_risk_beh_newp']
        if u is not None and self.sp['ych_reading'] == 'quarter':
            y1, y2 = self.ych_now.raw[u], self.ych2_now.raw[u]
        if year <= 1995:
            return 1.0 + 0*np.asarray(y1)
        if year <= 2018:
            return y1**(min(year, 2000) - 1995)
        return y1**5*y2**(min(year, 2025) - 2018)

    def redraw_ych(self, u):
        """ ych_reading='quarter': SAS 3322-3323 as executed, after this quarter's rred_rc. The comment `*In 2021` swallows
        only the first statement the macro generates (randvar = rand('uniform')), so ych_risk_beh_newp reads the uniform
        left by the last %sample (the previous quarter's 3323), and ych2_risk_beh_newp gets a fresh one """
        d1, d2 = IN_LOOP_DISTS
        pick_ = lambda d, x: np.asarray(d[0])[np.searchsorted(np.cumsum(d[1])[:-1], x, side='right')]
        self.ych_now[u] = pick_(d1, self.ych_u.raw[u])
        v = self.rng_ych.random(len(u))
        self.ych2_now[u] = pick_(d2, v)
        self.ych_u[u] = v
        return

    def ch_risk_beh_ep(self, year):
        """ The calendar trend in long-term partners (3346–3349) """
        return 1.0 if year <= 1995 else self.sp['ych_risk_beh_ep']**(min(year, 2000) - 1995)

    def rred_a_now(self, uids, age, female):
        """ Each person's rred_a now: the age profile × the rescalings since they turned 15 (see the docstring) """
        male = (~female).astype(int)
        base = np.where(male == 1, self.rred_a0[1][band10(age)], self.rred_a0[0][band10(age)])
        b = band5(np.clip(age, 15, 64.99)) - 1
        now = self.log_g[max(self.log_g)]
        ta = self.ti_active.raw[uids]
        g0 = np.array([self.log_g.get(t - 1, now) for t in range(max(self.log_g) + 2)]) # Before each step of entry
        g0 = g0[np.clip(ta, 0, len(g0) - 1), male, b]
        return base*np.exp(now[male, b] - np.where(ta >= 0, g0, now[male, b]))

    def scaled(self, key):
        """ An absolute count of the totals, scaled to Synthesis's 100,000 people """
        return self.totals.get(key, np.nan)*self.pop_scale

    # %% Step

    def start_step(self):
        """ The states this step reads from the end of the last one (Synthesis's _tm1 values), before anything changes """
        super().start_step()
        ppl, hiv = self.sim.people, self.hiv
        au = ppl.auids
        self.n_start = ppl.uid.len_used
        self.inf0 = np.zeros(self.n_start, bool)
        self.inf0[au] = hiv.infected.raw[au]
        self.adc0 = np.zeros(self.n_start, bool)
        if hasattr(hiv, 'adc'):
            self.adc0[au] = np.asarray(hiv.adc.raw[au], bool)
        self.adhav0 = np.ones(self.n_start)
        if hasattr(hiv, 'adhav'):
            self.adhav0[au] = np.nan_to_num(hiv.adhav.raw[au], nan=1.0)
        return

    def step(self):
        """ This step's behaviour, for people 15–64 alive at its start (see the module docstring) """
        sim, sp, rng = self.sim, self.sp, self.rng
        ppl = sim.people
        year = self.year()
        au = ppl.auids
        au = au[au < self.n_start]
        age = ppl.age.raw[au]
        u = au[(age >= 15) & (age < 65)]
        n = len(u)
        age = ppl.age.raw[u]
        female = ppl.female.raw[u]
        male = ~female
        self.ti_active[u] = np.where(self.ti_active.raw[u] < 0, self.ti, self.ti_active.raw[u])
        # Each infected person's infectiousness per partner per quarter, from their vl_tm1 and primary_tm1, which the
        # disease sets in its step_state() (after start_step(), before this)
        iu = au[self.inf0[au]]
        self.own_inf = np.zeros(self.n_start)
        if len(iu):
            self.own_inf[iu] = self.hiv.infectiousness(ss.uids(iu))

        # Shift last step's values (3366–3372)
        self.epi_tm1[u] = self.epi.raw[u]
        self.epdiag_tm2[u] = self.epdiag_tm1.raw[u]
        self.epdiag_tm1[u] = self.epdiag.raw[u]
        self.epart_tm1[u] = self.epart.raw[u]
        self.epvls_tm1[u] = self.epvls.raw[u]
        self.ep_tm1[u] = self.ep.raw[u]
        newp_tm1 = self.newp.raw[u].copy()
        self.newp_tm1[u] = newp_tm1
        sw_tm1 = self.sw.raw[u].copy()
        T = self.totals

        # STI (3375–3388)
        sti_tm1 = self.sti.raw[u]
        p = newp_tm1*np.where(sti_tm1, sp['rate_persist_sti'], sp['rate_sti'])
        self.sti[u] = rng.random(n) < p

        # The rred_a feedback from last step's demand ratios (3392–3414)
        r = np.vstack([T.get('wr', np.ones(5)), T.get('mr', np.ones(5))]) # (female, male) × band
        r = np.where(np.isnan(r) | (not self.feedback), 1.0, r)
        last = self.log_g[max(self.log_g)]
        self.log_g[self.ti] = last + np.where((r < 0.90) | (r > 1.11), np.log(np.maximum(r, 1e-300)), 0.0)
        rred_a = self.rred_a_now(u, age, female)

        # rred (3466–3512)
        inf0 = self.inf0[u]
        rred_adc = np.where(inf0 & self.adc0[u], 0.2, 1.0)
        rred_adhav = np.where((sp['higher_newp_with_lower_adhav'] == 1) & (self.adhav0[u] < 0.8), 2.0, 1.0)
        reg1 = self.registd(u) # Diagnosed by the end of last step (registd_tm1); the cascade steps after the network
        reg2 = self.registd_tm1.raw[u].copy()
        self.registd_tm2[u] = reg2
        self.registd_tm1[u] = reg1
        newly = reg1 & np.isnan(self.ti_registd.raw[u])
        self.ti_registd[u[newly]] = self.ti - 1 # Diagnosed last step (date1pos)
        since = (self.ti - self.ti_registd.raw[u])*self.t.dt_year
        crd = sp['ch_risk_diag_newp']
        rred_d = np.where(inf0 & (since <= 0.5), crd, np.where(inf0 & (since > 0.5), np.sqrt(crd), 1.0))
        bal = np.where(male, *balance(self.scaled('d_s_newp'))) if self.feedback else 1.0
        rred_ep = np.where(self.ep_tm1.raw[u], sp['conc_ep'], 1.0)
        if sp['ych_reading'] == 'quarter': # Someone's first quarter: the run-level values, and SAS 1806's uniform
            first = u[np.isnan(self.ych_now.raw[u])]
            self.ych_now[first], self.ych2_now[first] = sp['ych_risk_beh_newp'], sp['ych2_risk_beh_newp']
            self.ych_u[first] = self.rng_ych.random(len(first))
        rrc = self.rred_rc(year, u) # Computed once, before the redraw (3311–3323)
        if sp['ych_reading'] == 'quarter':
            self.redraw_ych(u)
        rred = sp['newp_factor']*rred_a*self.rred_p.raw[u]*rred_adc*rred_d*rrc*bal*rred_ep*rred_adhav
        self.rred[u] = rred

        # newp, men (3519–3626)
        newp = np.zeros(n)
        cat = np.select([newp_tm1 == 0, newp_tm1 <= 3, newp_tm1 < 10], [0, 1, 2], 3)
        s = self.trans_m[cat]*np.column_stack([np.ones(n), rred, rred, rred])
        grp = pick(np.cumsum(s, 1), rng.random(n))
        e = rng.random(n)
        nm = np.select([grp == 1, grp == 2], [np.select([e < 0.5, e < 0.8], [1, 2], 3), 4 + np.searchsorted([0.35, 0.56, 0.73, 0.86, 0.95], e, side='right')], 0)
        e10 = rng.random(n) # Synthesis reuses the step's earlier e here (3624)
        nm = np.where(grp == 3, np.array([10, 15, 20, 25, 30, 35])[np.searchsorted([0.60, 0.80, 0.90, 0.95, 0.99], e10, side='right')], nm)
        # newp, women (3742–3826)
        catw = (newp_tm1 >= 1).astype(int)
        sw2 = self.trans_w[catw]
        any_w = rng.random(n) >= sw2[:, 0]/(sw2[:, 0] + sw2[:, 1]*rred)
        e = rng.random(n)
        nw = np.where(age >= 25, np.select([e < 0.70, e < 0.85], [1, 2], 3), 1 + np.searchsorted([0.30, 0.50, 0.65, 0.77, 0.86, 0.92, 0.96, 0.98], e, side='right'))
        newp = np.where(male, nm, np.where(any_w, nw, 0)).astype(float)

        # Sex work: starting (3909–3950), its initial newp_tm1 (3956–3970), stopping (3984–4002), its newp (4022–4062)
        lsr = self.life_sex_risk.raw[u]
        agef = np.select([age < 20, age < 25, age < 35, age < 50], [sp['rr_sw_age_1519'], 1.0, sp['rr_sw_age_2534'], sp['rr_sw_age_3549']], 0.0)
        pstart = sp['base_rate_sw']*np.sqrt(rrc)*agef*np.where(lsr == 3, sp['rr_sw_life_sex_risk_3'], 1)*np.where(self.ever_sw.raw[u], sp['rr_sw_prev_sw'], 1)
        start = female & (lsr >= 2) & ~sw_tm1 & (rng.random(n) < pstart)
        sw = sw_tm1 | start
        lev0 = pick(np.cumsum(np.tile(self.sw_init, (n, 1)), 1), rng.random(n))
        sw_newp_tm1 = np.where(start, SW_INIT_NEWP[lev0], newp_tm1)
        rate_stop = sp['base_rate_stop_sexwork']*np.where(age >= 40, sp['age_effect_stop_sexwork'], 1)
        stop = sw_tm1 & ((rng.random(n) < rate_stop/np.sqrt(rrc)) | (age >= 50))
        sw &= ~stop
        lev = np.select([sw_newp_tm1 == 0, sw_newp_tm1 <= 3, sw_newp_tm1 <= 20, sw_newp_tm1 <= 50], [0, 1, 2, 3], 4)
        to = pick(np.cumsum(self.sw_lev[lev], 1), rng.random(n))
        q = rng.random(n)
        nsw = np.select([to == 0, to == 1, to == 2, to == 3], [0, np.select([q < 0.7, q < 0.85], [1, 2], 3), sas_round(4 + q*16), sas_round(21 + q*29)], sas_round(51 + q*100))
        nsw = np.where(age > 30, np.minimum(30, nsw), nsw)
        red = (nsw >= 1) & (rng.random(n) < (1 - rred)*sp['p_rred_sw_newp'])
        nsw = np.where(red, sas_round(nsw/3), nsw)
        newp = np.where(sw, nsw, newp)
        self.sw[u] = sw
        self.ever_sw[u] = self.ever_sw.raw[u] | sw

        # ep ending (4122–4209) and forming (4211–4238)
        b = band5(age)
        rsep = T.get('r_s_ep', np.full(5, np.nan))[b - 1]
        e = rng.random(n)
        adj = (male & (rsep > 0) & (rsep < 0.95)) | (female & (rsep > 1.05))
        e = np.where(adj, e/(3*np.where(adj, rsep, 1)), e)
        epd1, epd2 = self.epdiag_tm1.raw[u], self.epdiag_tm2.raw[u]
        if self.ti >= 2:
            e = np.where(~reg1 & ~epd2 & epd1, e/sp['ch_risk_diag'], e)
            e = np.where(~reg2 & reg1 & ~epd1, e/sp['ch_risk_diag'], e)
        z = 1/self.ch_risk_beh_ep(year) if year >= 1995 else 1.0
        lep = self.ep_type.raw[u]
        ep_tm1 = self.ep_tm1.raw[u]
        endp = np.array([0, 0.25, 0.05, 0.02])[lep]*z
        ep = ep_tm1 & (e < 1 - endp)
        uu = rng.random(n)
        rmw = T.get('r_ep_mw', np.nan)
        if not np.isnan(rmw):
            uu = np.where(female & (rmw > 1.2), uu/4, uu)
            uu = np.where(female & (1.1 < rmw <= 1.2), uu/2, uu)
            uu = np.where(male & (0.8 <= rmw < 0.9), uu/2, uu)
            uu = np.where(male & (rmw < 0.8), uu/4, uu)
        uu = np.where(reg1, uu/sp['ch_risk_diag'], uu)
        if year >= 1995:
            uu = uu/self.ch_risk_beh_ep(year)
        form = ~ep_tm1 & (uu < sp['eprate']/np.array([1, 1, 1, 2, 3, 5])[b])
        dd = rng.random(n)
        newlep = np.where(dd < 0.30, 1, np.where((dd < 0.60) | ((b == 4) & (dd < 0.80)) | (b == 5), 2, 3))
        ep |= form
        lep = np.where(form, newlep, np.where(ep, lep, 0))

        # Entering at 15: no partners in the first steps (4258–4264)
        young = age <= 15.25 + 1e-9
        newp = np.where(young, 0, newp)
        ep &= ~young
        self.sti[u[young]] = False
        self.newp[u] = newp
        self.ep[u] = ep
        self.ep_type[u] = np.where(ep, lep, 0)

        self.update_epi(u, age, female, ep)

        # One age band of new partners per person (5505–6110)
        own = band5(age)
        ab = np.zeros(n, int)
        uu = rng.random(n)
        for sx in (0, 1):
            m = (male == sx)
            cum = np.cumsum(self.mix[sx][own[m] - 1], 1)
            ab[m] = 1 + np.minimum(pick(cum, uu[m]), 4)
        self.age_band_newp[au] = 0
        self.age_band_newp[u] = ab

        # Leaving 15–64: no partners
        old = au[ppl.age.raw[au] >= 65]
        self.newp[old] = 0
        self.ep[old] = False
        self.epi[old] = False

        if self.mode == 'traced':
            self.draw_partners(u, newp, male, ab)
        return

    def update_epi(self, u, age, female, ep):
        """ The virtual long-term partner's infection and cascade (4296–4480) """
        sp, rng, T = self.sp, self.rng, self.totals
        n = len(u)
        male = ~female
        hiv = self.inf0[u]
        ageg = np.where(ep, band5(age), 0)
        epi = ep & self.epi_tm1.raw[u]
        d_mw, d_wm = self.scaled('d_hiv_epi_mw'), self.scaled('d_hiv_epi_wm')
        if T.get('s_hiv1564', 0) == 0:
            d_mw = d_wm = 0.0
        f = rng.random(n)
        if d_mw > 50:
            epi &= ~(male & (f < 0.1))
        # Infection of a partner not yet infected
        def factor(d):
            if np.isnan(d):
                return 1.0
            if -75 <= d < -20: return 2.5
            if -200 <= d < -75: return 3.5
            if -2000 <= d < -200: return abs(d)/100
            if -5000 <= d < -2000: return abs(d)/50
            if d < -5000: return abs(d)/3
            return 1.0
        fac_m, fac_w = factor(d_wm), factor(d_mw)
        cand = ep & ~epi
        e = rng.random(n)
        e = np.where(male, e/fac_w, e/fac_m) # "yes, it is this way around" (4357)
        s = rng.random(n)
        pm = np.where(female, T.get('prop_mono_m', np.full(5, np.nan))[np.maximum(ageg, 1) - 1], T.get('prop_mono_w', np.full(5, np.nan))[np.maximum(ageg, 1) - 1])
        mono = ep & (s < np.nan_to_num(pm, nan=-1))
        self.epmono[u] = mono
        # Monogamous: only the person infects them, at their own infectiousness (vl_tm1, primary_tm1)
        rep = self.own_inf[u]*np.where(male & (ageg > 1), sp.get('fold_change_w', 1.0), 1.0)
        rep = rep*np.where(male & (ageg == 1), sp.get('fold_change_yw', 1.0), 1.0)
        rep = rep*np.where(self.sti.raw[u], sp.get('fold_change_sti', 1.0), 1.0)
        new_mono = cand & mono & hiv & (rng.random(n) < rep)
        # Not monogamous: at the incidence among people with an ep and new partners, of the partner's sex and band
        inc = np.where(female, T.get('inc_epnewp_m', np.full(5, np.nan))[np.maximum(ageg, 1) - 1], T.get('inc_epnewp_w', np.full(5, np.nan))[np.maximum(ageg, 1) - 1])
        new_other = cand & ~mono & (e < np.nan_to_num(inc, nan=-1))
        new = new_mono | new_other
        new &= ~((female & (d_wm > 0)) | (male & (d_mw > 0))) # Forced back when infected partners outnumber (4412–4413)
        epi |= new
        # Concordant couples dissolved (4417–4420)
        rb = T.get('r_hiv_epi_both', np.nan)
        g = rng.random(n)
        both = hiv & epi
        if not np.isnan(rb):
            gone = both & ((female & (rb > 1) & (g > 1/max(rb, 1e-300))) | (male & (rb < 1) & (g > rb))) # rb > 1 guards 1/rb
            epi &= ~gone
            ep = ep & ~gone
            self.ep[u] = ep
            self.ep_type[u] = np.where(ep, self.ep_type.raw[u], 0)
        # The partner's cascade (4427–4475)
        epd1, epa1, epv1 = self.epdiag_tm1.raw[u], self.epart_tm1.raw[u], self.epvls_tm1.raw[u]
        def throttle(dv, p):
            if np.isnan(dv) or dv < 0 or np.isnan(p):
                return 0.0
            return p/5 if dv < 0.05 else p/2 if dv < 0.1 else p
        jd = np.where(male, throttle(T.get('d_diag_w', np.nan), T.get('p_diag_w', np.nan)), throttle(T.get('d_diag_m', np.nan), T.get('p_diag_m', np.nan)))
        epdiag = epi & (epd1 | (rng.random(n) < jd))
        pdo = T.get('p_diag_onart', np.nan)
        ja = 1.0 if (not np.isnan(pdo) and pdo > 0.95) else throttle(T.get('d_onart', np.nan), pdo)
        f = rng.random(n)
        epart = epdiag & np.where(epa1, f < 0.98, (self.year() >= sp['art_intro_date']) & (f < ja))
        jv = throttle(T.get('d_vls', np.nan), T.get('p_onart_vls', np.nan))
        f = rng.random(n)
        epvls = epart & np.where(epv1, f >= 0.03, f < jv)
        self.epi[u] = epi
        self.epdiag[u] = epdiag
        self.epart[u] = epart
        self.epvls[u] = epvls
        return

    def draw_partners(self, u, newp, male, band):
        """ Traced mode: each person's new partners as edges from agents in their chosen band (see the module docstring) """
        rng, pool = self.rng_partners, self.pool
        if self.sp['pool_newp'] == 'current': # Diagnostic: this step's newp, and HIV at the step's start
            age = self.sim.people.age.raw[u]
            pool = self.make_pool(u, male.astype(int), band5(age), newp, self.inf0[u])
        has = newp > 0
        p1, p2 = [], []
        for sx in (0, 1):
            for b in range(1, 6):
                m = has & (male == sx) & (band == b)
                if not m.any():
                    continue
                who, k = u[m], newp[m].astype(int)
                P = pool[(1 - sx, b)] # Partners of the opposite sex
                if not len(P['w_all']):
                    continue
                if self.cap == 'poisson':
                    pinf = P['w_inf'][-1]/P['w_all'][-1] if len(P['w_inf']) else 0.0
                    ninf = np.minimum(rng.poisson(pinf*k), k)
                    nun = k - ninf
                    for cnt, key, ukey in ((ninf, 'w_inf', 'u_inf'), (nun, 'w_un', 'u_un')):
                        tot = int(cnt.sum())
                        if not tot:
                            continue
                        c = P[key] if len(P[key]) and P[key][-1] > 0 else P['w_all']
                        uu = P[ukey] if len(P[key]) and P[key][-1] > 0 else P['u_all']
                        idx = np.searchsorted(c, rng.random(tot)*c[-1], side='right')
                        p1.append(uu[np.minimum(idx, len(uu) - 1)])
                        p2.append(np.repeat(who, cnt))
                else:
                    tot = int(k.sum())
                    c = P['w_all']
                    idx = np.searchsorted(c, rng.random(tot)*c[-1], side='right')
                    p1.append(P['u_all'][np.minimum(idx, len(c) - 1)])
                    p2.append(np.repeat(who, k))
        cat = lambda x: np.concatenate(x).astype(int) if x else np.zeros(0, int)
        e = self.edges
        e.p1, e.p2 = ss.uids(cat(p1)), ss.uids(cat(p2))
        e.kind = np.zeros(len(e.p1), np.int8)
        e.weight = np.ones(len(e.p1), ss.dtypes.float)
        return

    # %% Totals

    def finish_step(self):
        super().finish_step()
        self.compute_totals()
        return

    def compute_totals(self):
        """ Last step's population totals as Synthesis's section 5 (21395–21982), over people alive and 15–64 """
        ppl, hiv = self.sim.people, self.hiv
        au = ppl.auids
        age = ppl.age.raw[au]
        a = au[(age >= 15) & (age < 65)]
        age = ppl.age.raw[a]
        male = (~ppl.female.raw[a]).astype(int)
        b = band5(age)
        newp = self.newp.raw[a]
        ep = self.ep.raw[a].astype(float)
        np_ = newp + ep
        inf = np.asarray(hiv.infected.raw[a], bool)
        vlb = np.zeros(len(a), int)
        if inf.any():
            vlb[inf] = hiv.vl_band(ss.uids(a[inf]), lag=0) # This step's VL: next step's vl_tm1
        reg = self.registd(a)
        onart = np.asarray(hiv.onart.raw[a], bool) & inf
        naive = np.asarray(hiv.naive.raw[a], bool) | ~inf
        primary = np.asarray(hiv.primary.raw[a], bool) & inf
        T = {}
        def by(w, sel=None, bands=5):
            """ Sums of w by (male, band) """
            sel = np.ones(len(a), bool) if sel is None else sel
            out = np.zeros((2, bands + 1))
            np.add.at(out, (male[sel], b[sel]), w[sel])
            return out[:, 1:]
        S_newp = by(newp) # [female, male] × band
        S_inewp = by(newp, inf)
        with np.errstate(invalid='ignore', divide='ignore'):
            T['prop_newp_i'] = np.where(S_newp > 0, S_inewp/np.where(S_newp > 0, S_newp, 1), 0.0) # Partner prevalence by (sex, band)
            vl = np.zeros((2, 5, 6))
            for k in range(1, 7):
                vl[:, :, k - 1] = by(newp, inf & (vlb == k))
            T['vl_band'] = vl # newp-weighted VL band counts among people with HIV, by (sex, band, band 1–6)
            T['vl_band_sex'] = vl.sum(1)
            T['d_s_newp'] = S_newp[1].sum() - S_newp[0].sum()
            # Demand ratios for the rred_a feedback: men's demand for women by band against women's newp, and the reverse
            dem_for_w = S_newp[1] @ self.mix_demand[1] # ptnewp*_w
            dem_for_m = S_newp[0] @ self.mix_demand[0] # ptnewp*_m
            T['mr'] = np.where(S_newp[1] > 0, dem_for_m/np.where(S_newp[1] > 0, S_newp[1], 1), np.nan)
            T['wr'] = np.where(S_newp[0] > 0, dem_for_w/np.where(S_newp[0] > 0, S_newp[0], 1), np.nan)
            # Source cascade by VL band, weighted by all partners np (14885–14990, 21620–21680)
            k = vlb
            den = np.bincount(k[inf], weights=np_[inf], minlength=7)[1:]
            diag = np.bincount(k[inf & reg], weights=np_[inf & reg], minlength=7)[1:]
            nai = np.bincount(k[inf & reg & naive], weights=np_[inf & reg & naive], minlength=7)[1:]
            st = diag - nai
            ona = np.bincount(k[inf & reg & onart], weights=np_[inf & reg & onart], minlength=7)[1:]
            T['prop_diag'] = np.where(den > 0, diag/np.where(den > 0, den, 1), 0.0)
            T['prop_naive'] = np.where(diag > 0, nai/np.where(diag > 0, diag, 1), 0.0)
            T['p_onart'] = np.where(st > 0, ona/np.where(st > 0, st, 1), 0.0)
            # Transmitted resistance by VL band (the disease's majority mutations, if it has them), weighted as above:
            # for infections whose source is drawn from totals or virtual (Synthesis's t_prop_vlg*_rm, 6555-6672, pooled)
            T['res_band'] = {}
            for c in ('nnrti', 'm184v', 'k65r', 'insti'):
                if hasattr(hiv, c):
                    x = inf & (np.nan_to_num(np.asarray(getattr(hiv, c).raw[a], float)) > 0)
                    num = np.bincount(k[x], weights=np_[x], minlength=7)[1:]
                    T['res_band'][c] = np.where(den > 0, num/np.where(den > 0, den, 1), 0.0)
            # Long-term partners (21407–21437, 21836–21864)
            S_ep = by(ep)
            epnewp = ep*(newp >= 1)
            S_epnewp = by(epnewp)
            S_prim = by(epnewp, primary)
            mono = np.where(S_ep > 0, (S_ep - S_epnewp)/np.where(S_ep > 0, S_ep, 1), np.nan)
            T['prop_mono_w'], T['prop_mono_m'] = mono[0], mono[1]
            inc = np.where(S_epnewp > 0, S_prim/np.where(S_epnewp > 0, S_epnewp, 1), np.nan)
            T['inc_epnewp_w'], T['inc_epnewp_m'] = inc[0], inc[1]
            T['r_s_ep'] = np.where(S_ep[0] > 0, S_ep[1]/np.where(S_ep[0] > 0, S_ep[0], 1), np.nan)
            sep = S_ep.sum(1)
            T['r_ep_mw'] = sep[1]/sep[0] if sep[0] > 0 else np.nan
            epi = self.epi.raw[a] & self.ep.raw[a]
            cnt = lambda sel, sx: float((sel & (male == sx)).sum())
            T['d_hiv_epi_wm'] = cnt(~inf & epi, 0) - cnt(inf & ~epi, 1)
            T['d_hiv_epi_mw'] = cnt(~inf & epi, 1) - cnt(inf & ~epi, 0)
            both_m = cnt(inf & epi, 1)
            T['r_hiv_epi_both'] = cnt(inf & epi, 0)/both_m if both_m > 0 else np.nan
            T['s_hiv1564'] = float(inf.sum())
            hivm, hivw = cnt(inf, 1), cnt(inf, 0)
            T['p_diag_m'] = cnt(reg & inf, 1)/hivm if hivm > 0 else np.nan
            T['p_diag_w'] = cnt(reg & inf, 0)/hivw if hivw > 0 else np.nan
            epim, epiw = cnt(epi, 1), cnt(epi, 0)
            epdiag, epart, epvls = self.epdiag.raw[a], self.epart.raw[a], self.epvls.raw[a]
            p_epdiag_m = cnt(epdiag, 1)/epim if epim > 0 else np.nan
            p_epdiag_w = cnt(epdiag, 0)/epiw if epiw > 0 else np.nan
            T['d_diag_m'] = T['p_diag_m'] - p_epdiag_w
            T['d_diag_w'] = T['p_diag_w'] - p_epdiag_m
            ndiag = float((reg & inf).sum())
            T['p_diag_onart'] = float(onart.sum())/ndiag if ndiag > 0 else np.nan
            ned = float(epdiag.sum())
            p_diag_eponart = float(epart.sum())/ned if ned > 0 else np.nan
            T['d_onart'] = T['p_diag_onart'] - p_diag_eponart
            non = float(onart.sum())
            vl_raw = np.asarray(hiv.vl.raw[a], float)
            T['p_onart_vls'] = float((onart & (vl_raw < 3)).sum())/non if non >= 1 else np.nan
            nea = float(epart.sum())
            p_onart_epvls = float(epvls.sum())/nea if nea > 0 else np.nan
            T['d_vls'] = T['p_onart_vls'] - p_onart_epvls
        self.totals = T
        # The partner pools for traced mode: people by (male, band), weighted by this step's newp
        self.pool = self.make_pool(a, male, b, newp, inf)
        return

    @staticmethod
    def make_pool(a, male, b, newp, inf):
        """ Traced mode's partner pools: people `a` by (male, band), with cumulative newp weights, all / with HIV / without """
        pool = {}
        for sx in (0, 1):
            for bb in range(1, 6):
                m = (male == sx) & (b == bb) & (newp > 0)
                w, uu, ii = newp[m], a[m], inf[m]
                pool[(sx, bb)] = dict(u_all=uu, w_all=np.cumsum(w), u_inf=uu[ii], w_inf=np.cumsum(w[ii]), u_un=uu[~ii], w_un=np.cumsum(w[~ii]))
        return pool

"""
Synthesis′ parameters: the run-level prior of HIV Synthesis at Malawi settings.

Source (read, never run): ``hiv_synthesis_MLW21Jan25.sas`` (UCL, branch
``Deaths-cascade``) and its include ``malawi_parameters.sas``; see
``docs/synthesis/pmed_2026.md``. Line numbers below are of those two files
("SAS 191" = main program, "MW 25" = Malawi include). Names are the SAS names.

What is here
- ``prior()``: every run-level draw of the parameter section (SAS 125-963):
  184 macro draws (``%sample`` / ``%sample_uniform``) and 15 ``rand()`` draws,
  in SAS order. Keyed by SAS name; a name drawn more than once gets the key
  ``name@line`` for the later draws (``tmp`` is keyed ``tmp@line`` every time).
- ``fixed()``: the 190 values set without a draw in SAS 125-963.
- ``MALAWI``: the Malawi include (MW 11-66), three of whose values are redraws.
- ``sample(rng, country='Malawi')``: one run's parameters. Order follows SAS where
  it matters: section-1 draws and their dependencies, then the include, then what
  SAS derives after it (SAS 955-1101, and the run-level tables of 1314-1583).

Not here: the 64 ``_u1.._u64`` uniforms (SAS 141-149; drawn but never used in
this file), ``run`` (SAS 132; a label), costs (SAS 1013-1087), the sexual-behaviour
and age-mixing matrices selected by ``sex_beh_trans_matrix_*`` /
``sex_age_mixing_matrix_*`` (SAS 3519 on; network part), person-level draws.

Ambiguities: points to clarify with the Synthesis team, followed as we read them
(see ``NOTES`` for the list)
1. ``prob_stop_breastfeeding_yr2`` is not assigned a value in the files we have:
   SAS 199 samples into ``..._yr1`` again, so ``yr1`` takes the second draw
   (0.07/0.13/0.20) and ``yr2`` is missing. SAS 4567 compares ``xx < .``, which is
   then false, so nobody stops breastfeeding in year 2 by that route. Followed:
   ``yr2 = nan``. To clarify: is ``yr2`` set elsewhere?
2. The include overrides values after other parameters have been derived from the
   core draws: ``self_test_targeting = test_targeting`` (SAS 406) keeps the core
   draw of ``test_targeting``, not the Malawi redraw; the cap
   ``if circ_inc_rate=0.1 then rel_incr_circ_post_2013 = min(.., 1)`` (SAS 702)
   uses the core draw of ``circ_inc_rate``, which Malawi then fixes at 0.001.
   To clarify: is this order intended?
3. ``* fold_change_in_risk_base_rate = 0.85;`` (MW 39) is a comment: the value stays 1.
   To clarify: is 0.85 meant to apply for Malawi?
4. Draws on branches not taken leave SAS missing values, here ``nan`` (the
   sex-worker programme parameters when ``sw_program = 0``).
5. In-loop redraws (outside the parameter section, so not in ``sample()``): at
   SAS 3321-3323 the lines ``*In 2021`` / ``%sample(ych_risk_beh_newp, ...)`` /
   ``%sample(ych2_risk_beh_newp, ...);`` look commented out, but SAS executes macro
   calls inside ``*`` comments. The comment swallows only the first generated
   statement (``randvar = rand('uniform');``), so, every quarter and for every
   person, ``ych_risk_beh_newp`` is reassigned from the previous ``randvar`` and
   ``ych2_risk_beh_newp`` is redrawn from a 7-point distribution around 1. The
   run-level values below then only act in the first quarter (1984, before
   ``rred_rc`` uses them from 1995). This is our reading of SAS's comment rules and
   we can't check it without SAS; the Figshare (Zimbabwe) deposit, stripped of
   comments, lacks these lines. See ``IN_LOOP``. To clarify: are these lines run,
   and is the run-level trend intended?
"""

import numpy as np

nan = np.nan

__all__ = ['prior', 'fixed', 'sample', 'MALAWI', 'IN_LOOP', 'NOTES']


# --------------------------------------------------------------------------------------
# Distributions
# --------------------------------------------------------------------------------------

def sas_round(x, unit):
    """SAS round(x, unit): nearest multiple of unit, halves away from zero."""
    r = np.sign(x) * unit * np.floor(abs(x) / unit + 0.5)
    return float(np.round(r, 10))


class C:
    """Discrete draw, as %sample: value i if u < cumulative p up to i (last value takes the rest)."""
    src = 'sample'

    def __init__(self, values, probs):
        assert len(values) == len(probs), 'mismatched values and probabilities'
        self.values = [float(v) for v in values]
        self.probs = [float(p) for p in probs]

    def draw(self, rng, draws=None):
        u = rng.random()
        cum = np.cumsum(self.probs)[:-1]
        return self.values[int(np.searchsorted(cum, u, side='right'))]

    def __repr__(self):
        return f'{type(self).__name__}({self.values}, {self.probs})'


class U(C):
    """Discrete uniform draw, as %sample_uniform."""
    src = 'sample_uniform'

    def __init__(self, *values):
        super().__init__(values, [1 / len(values)] * len(values))


class _Cont:
    src = 'rand'
    rnd = None

    def _round(self, x):
        return sas_round(x, self.rnd) if self.rnd else float(x)


class Unif(_Cont):
    """lo + (hi - lo) * rand('uniform'), optionally rounded."""

    def __init__(self, lo, hi, rnd=None):
        self.lo, self.hi, self.rnd = lo, hi, rnd

    def draw(self, rng, draws=None):
        return self._round(self.lo + (self.hi - self.lo) * rng.random())

    def __repr__(self):
        return f'Unif({self.lo}, {self.hi}, rnd={self.rnd})'


class LogN(_Cont):
    """scale * exp(rand('normal') * sigma), optionally rounded. scale may name an earlier draw's key."""

    def __init__(self, scale, sigma, rnd=None):
        self.scale, self.sigma, self.rnd = scale, sigma, rnd

    def draw(self, rng, draws=None):
        scale = draws[self.scale] if isinstance(self.scale, str) else self.scale
        return self._round(scale * np.exp(rng.standard_normal() * self.sigma))

    def __repr__(self):
        return f'LogN({self.scale!r}, {self.sigma}, rnd={self.rnd})'


class Norm(_Cont):
    """mean + sd * rand('normal'), optionally rounded."""

    def __init__(self, mean, sd, rnd=None):
        self.mean, self.sd, self.rnd = mean, sd, rnd

    def draw(self, rng, draws=None):
        return self._round(self.mean + self.sd * rng.standard_normal())

    def __repr__(self):
        return f'Norm({self.mean}, {self.sd}, rnd={self.rnd})'


class Beta(_Cont):
    """rand('beta', a, b), optionally rounded."""

    def __init__(self, a, b, rnd=None):
        self.a, self.b, self.rnd = a, b, rnd

    def draw(self, rng, draws=None):
        return self._round(rng.beta(self.a, self.b))

    def __repr__(self):
        return f'Beta({self.a}, {self.b}, rnd={self.rnd})'


class D:
    """One draw: SAS name, distribution, SAS line, optional condition (a Python expression
    over the parameters drawn so far) and the value set when the condition is false
    (None: leave as is, nan if unset)."""

    def __init__(self, name, dist, line, key=None, when=None, otherwise=None, src=None):
        self.name, self.dist, self.line = name, dist, line
        self.key = key or name
        self.when, self.otherwise = when, otherwise
        self.src = src or dist.src

    def __repr__(self):
        cond = f', when {self.when!r} else {self.otherwise}' if self.when else ''
        return f'<{self.key}: {self.dist!r} (SAS {self.line}, {self.src}){cond}>'


# --------------------------------------------------------------------------------------
# Prior: SAS 125-963, in source order
# --------------------------------------------------------------------------------------

_DRAWS = [
    # POPULATION GROWTH AND DEMOGRAPHY (SAS 167-176)
    D('inc_cat', U(1, 2, 3), 171),  # Malawi: 5 (MW 16)
    D('p_hard_reach_w', Unif(0.05, 0.20, rnd=0.01), 174),
    D('hard_reach_higher_in_men', Unif(0, 0.10, rnd=0.01), 175),

    # PREGNANCY AND BREASTFEEDING (SAS 180-202)
    D('prob_pregnancy_base', Unif(0.06, 0.11), 191),  # rescaled by inc_cat and rounded after the include (955-959)
    D('rate_birth_with_infected_child', C([0.3, 0.4, 0.5, 0.6], [0.05, 0.25, 0.6, 0.1]), 193),
    D('rate_trans_breastfeeding', U(0.05, 0.1), 194),
    D('prob_stop_breastfeeding_yr1', U(0.01, 0.02, 0.05), 196),
    D('prob_stop_breastfeeding_yr1', U(0.07, 0.13, 0.2), 199, key='prob_stop_breastfeeding_yr1@199'),

    # SEXUAL BEHAVIOUR (SAS 205-252)
    D('ch_risk_diag', U(0.7, 0.8, 0.9, 1), 214),
    D('ch_risk_diag_newp', U(0.7, 0.8, 0.9, 1), 215),
    D('ych_risk_beh_newp', C([0.5, 0.6, 0.7, 0.8, 0.9, 1], [0.05, 0.15, 0.3, 0.35, 0.1, 0.05]), 216),
    D('ych2_risk_beh_newp', C([1.05, 1.1], [0.5, 0.5]), 218),
    D('ych_risk_beh_ep', U(0.8, 0.9, 0.95, 1), 220),
    D('prop_redattr_sbcc', U(0.1, 0.3, 0.5), 221),
    D('eprate', LogN(0.1, 0.25, rnd=0.01), 222),
    D('newp_factor', U(0.5, 1, 2), 225),
    D('p_rred_p', C([0.3, 0.5, 0.7], [0.6, 0.3, 0.1]), 227),
    D('p_hsb_p', U(0.05, 0.08, 0.15), 228),
    D('exp_setting_lower_p_vl1000', C([1, 0], [0.20, 0.80]), 233, src='rand'),  # r=rand('uniform'); if r < 0.20
    D('external_exp_factor', Unif(1, 2, rnd=0.01), 235, when='exp_setting_lower_p_vl1000 == 1', otherwise=1),
    D('rate_exp_set_lower_p_vl1000', Unif(0, 0.01, rnd=0.0001), 236, when='exp_setting_lower_p_vl1000 == 1', otherwise=0),
    D('sex_beh_trans_matrix_m', U(*range(1, 16)), 244),
    D('sex_beh_trans_matrix_w', U(*range(1, 16)), 245),
    D('sex_age_mixing_matrix_m', U(*range(1, 7)), 246),
    D('sex_age_mixing_matrix_w', U(*range(1, 7)), 247),
    D('rred_a_p', C([1, 2, 3, 4], [0.15, 0.15, 0.35, 0.35]), 248),
    D('conc_ep', U(1/3, 1, 3), 249),
    D('higher_newp_with_lower_adhav', C([0, 1], [0.8, 0.2]), 251),

    # MSM (SAS 254-263)
    D('msm_rred', U(1.5, 2, 3), 256),
    D('red_chance_ep_msm', U(0.8, 0.6, 0.4), 257),
    D('prop_m_msm', U(0.01, 0.015), 258),
    D('msm_risk_cls', U(0.3, 0.5, 0.7), 259),

    # PWID (SAS 266-273)
    D('fold_tr_pwid', U(3, 5), 271),

    # TRANSMISSION (SAS 277-302)
    D('tr_rate_undetec_vl', C([0, 0.0001, 0.001], [0.7, 0.2, 0.1]), 280),
    D('fold_tr', U(1/1.5, 1, 1.5), 285),
    D('fold_change_w', C([1, 1.5, 2], [0.05, 0.25, 0.7]), 286),
    D('tmp', U(1, 3, 5), 287, key='tmp@287'),
    D('fold_change_sti', U(2, 3), 288),
    D('fold_tr_newp', U(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1/0.8, 1/0.6, 1/0.4), 289),
    D('super_infection_pop', U(0, 1), 290),
    D('res_trans_factor_nn', U(0.5, 0.7, 0.8, 0.9, 1), 291),
    D('res_trans_factor_ii', C([0.2, 0.4, 0.6, 0.8], [0.25, 0.25, 0.25, 0.25]), 293),
    D('super_inf_res', C([0.2, 0.8], [0.9, 0.1]), 295),
    D('rate_loss_persistence', C([0, 0.005, 0.01, 0.015, 0.02], [0.1, 0.1, 0.1, 0.4, 0.3]), 297),

    # NATURAL PROGRESSION AND RISK OF HIV RELATED CONDITIONS (SAS 305-358)
    D('incr_death_rate_oth_adc', U(1.5, 2, 3), 320),
    D('incr_death_rate_crypm', U(3, 5, 10), 321),
    D('incr_death_rate_sbi', U(1.5, 2, 3), 322),
    D('incr_death_rate_tb', U(1.5, 2, 3), 323),
    D('rr_non_aids_death_hiv_off_art', U(1.5, 2, 3), 326),
    D('rr_non_aids_death_hiv_on_art', U(1.1, 1.3, 1.5), 328),
    D('tb_base_prob_diag_l', U(0.25, 0.5, 0.75), 343),
    D('crypm_base_prob_diag_l', U(0.25, 0.5, 0.75), 344),
    D('sbi_base_prob_diag_l', U(0.25, 0.5, 0.75), 345),
    D('oth_adc_base_prob_diag_l', U(0.25, 0.5, 0.75), 346),
    D('rel_rate_death_tb_diag_e', U(0.5, 0.67, 0.8), 347),
    D('rel_rate_death_oth_adc_diag_e', U(0.5, 0.67, 0.8), 349),
    D('rel_rate_death_crypm_diag_e', U(0.5, 0.67, 0.8), 351),
    D('rel_rate_death_sbi_diag_e', U(0.5, 0.67, 0.8), 353),
    D('effect_visit_prob_diag_l', U(0.5, 0.67, 0.8), 354),
    D('fx', U(0.70, 0.85, 1.00, 1/0.85, 1/0.70), 356),
    D('gx', U(1, 1.5, 2), 358),

    # HIV TESTING (SAS 362-417)
    D('sens_primary_testtype3', U(0.5, 0.75), 376),
    D('rate_anc_inc', U(0.005, 0.01, 0.03, 0.05, 0.1), 384),
    D('prob_test_2ndtrim', U(0.7, 0.8, 0.9, 1), 385),
    D('test_targeting', C([1, 1.25, 1.5], [0.2, 0.6, 0.2]), 387),
    D('max_freq_testing', C([1, 2], [0.8, 0.2]), 388),
    D('an_lin_incr_test', C([0.0001, 0.0005, 0.003, 0.01, 0.02, 0.03], [0.2, 0.25, 0.35, 0.1, 0.05, 0.05]), 389),
    D('date_test_rate_plateau', C([2011.5, 2013.5, 2015.5, 2017.5, 2019.5], [0.1, 0.1, 0.2, 0.3, 0.3]), 392),
    D('fold_rate_decr_test_future', U(0.25, 0.33, 0.5), 396),
    D('incr_test_rate_sympt', U(1.05, 1.1, 1.15, 1.2, 1.25), 399),

    # LINKAGE, RETENTION, MONITORING, LOSS, RETURN, INTERRUPTION OF ART AND RESTARTING, ART (SAS 421-620)
    D('reg_option_104', C([0, 1], [0.05, 0.95]), 426),
    D('dol_higher_potency', C([0.5, 1], [0.25, 0.75]), 461),
    D('prob_loss_at_diag', C([0.02, 0.05, 0.15, 0.35, 0.5], [0.6, 0.3, 0.05, 0.04, 0.01]), 520),
    D('prob_lossdiag_adctb', Beta(5, 95, rnd=0.01), 526),
    D('prob_lossdiag_non_tb_who3e', Beta(15, 85, rnd=0.01), 528),
    D('rate_lost', U(0.2, 0.35, 0.5), 529),
    D('prob_lost_art', U(0.5, 0.6, 0.7, 0.8, 0.9), 531),
    D('rate_return', C([0.05, 0.1, 0.3, 0.6], [0.25, 0.25, 0.25, 0.25]), 534),
    D('rate_restart', U(0.8, 0.85, 0.9, 0.95), 539),
    D('pr_art_init', U(0.5, 0.7, 0.9, 0.95, 1), 541),
    D('fold_change_mut_risk', C([0.5, 1, 2], [0.1, 0.8, 0.1]), 543),
    D('pr_switch_line', C([0.1, 0.2, 0.5, 0.75], [0.25, 0.25, 0.25, 0.25]), 544),
    D('adh_pattern', C([1, 2, 3, 4, 5, 6, 7], [0.05, 0.75, 0.1, 0.05, 0.03, 0.01, 0.01]), 546),
    D('red_adh_tb_adc', LogN(0.1, 0.5, rnd=0.01), 549),
    D('tmp', U(0.05, 0.1), 551, key='tmp@551'),
    D('red_adh_tox_pop', LogN('tmp@551', 0.5, rnd=0.01), 551),
    D('add_eff_adh_nnrti', LogN(0.10, 0.30, rnd=0.01), 553),
    D('adh_effect_of_meas_alert', C([0.35, 0.7, 0.9], [0.15, 0.7, 0.15]), 556),
    D('poorer_cd4rise_fail_nn', Norm(-6, 3, rnd=1), 557),
    D('rate_int_choice', C([0.002, 0.004, 0.008, 0.02, 0.05], [0.35, 0.4, 0.2, 0.04, 0.01]), 560),
    D('clinic_not_aw_int_frac', U(0.1, 0.3, 0.5, 0.7, 0.9), 563),
    D('prob_vl_meas_done', C([0, 0.1, 0.7, 1], [0.05, 0.3, 0.5, 0.15]), 565),
    D('red_int_risk_poc_vl', U(0.7, 0.8, 0.9), 569),
    D('incr_adh_poc_vl', U(0.1, 0.2, 0.3, 0.4), 571),
    D('incr_rate_int_low_adh', C([1, 2, 5], [0.5, 0.25, 0.25]), 574),
    D('prob_return_adc', C([0.7, 0.8, 0.9], [0.05, 0.15, 0.8]), 575),
    D('switch_for_tox', C([0, 1], [0.8, 0.2]), 576),
    D('higher_newp_less_engagement', C([0, 1], [0.8, 0.2]), 578),
    D('rel_dol_tox', C([1, 2], [0.8, 0.2]), 582),
    D('zero_3tc_activity_m184', C([0, 1], [0.8, 0.2]), 584),
    D('zero_tdf_activity_k65r', C([0, 1], [0.8, 0.2]), 585),
    D('poorer_cd4rise_fail_ii', U(0, 1), 587),
    D('rate_res_ten', U(0.1, 0.2, 0.3), 589),
    D('pr_res_dol', U(0.005, 0.01, 0.015), 591),
    D('rr_res_cab_dol', U(1, 1.5, 2), 592),
    D('cd4_monitoring', C([1, 0], [0.5, 0.5]), 593, src='rand', when='prob_vl_meas_done == 0', otherwise=0),  # r < 0.5
    D('tmp', U(0.05, 0.1, 0.15), 594, key='tmp@594'),
    D('red_adh_multi_pill_pop', LogN('tmp@594', 0.5, rnd=0.01), 594),
    D('greater_disability_tox', U(0, 1), 595),
    D('rr_int_tox', U(1.5, 3, 10), 596),
    D('greater_tox_zdv', U(0, 1, 2), 597),
    D('zdv_potency_p75', U(0, 1), 604),
    D('double_rate_gas_tox_taz', U(1, 2), 605),
    D('tox_weightg_dol', U(0, 1), 606),
    D('incr_mort_risk_dol_weightg', C([1, 1.1, 2, 2.1, 2.2, 3, 4], [0.01, 0.16, 0.17, 0.17, 0.17, 0.17, 0.15]), 608),
    D('oth_dol_adv_birth_e_risk', C([0.0005, 0.0015, 0.002, 0.003], [0.2, 0.4, 0.2, 0.2]), 611),
    D('prop_bmi_ge23', U(0.5, 0.75), 614),
    D('nnrti_res_no_effect', C([0, 0.25, 0.5], [0.75, 0.2, 0.05]), 615),
    D('res_level_dol_cab_mut', C([0.75, 1], [0.8, 0.2]), 616),
    D('lower_future_art_cov', C([0, 1], [0.97, 0.03]), 617),

    # SEX WORKERS (SAS 622-680)
    D('base_rate_sw', C([0.0015, 0.002, 0.0025], [0.2, 0.6, 0.2]), 625),
    D('base_rate_stop_sexwork', U(0.01, 0.015, 0.03), 627),
    D('sw_trans_matrix', C([1, 2, 3], [0.1, 0.8, 0.1]), 629),
    D('p_rred_sw_newp', U(0.01, 0.03, 0.1), 630),
    D('sw_art_disadv', C([0, 1], [0.15, 0.85]), 633),
    D('sw_higher_int', U(2, 3), 637, when='sw_art_disadv == 1', otherwise=1),
    D('rel_sw_lower_adh', U(0.8, 0.9), 638, when='sw_art_disadv == 1', otherwise=1),
    D('sw_higher_prob_loss_at_diag', U(2, 3), 639, when='sw_art_disadv == 1', otherwise=1),
    D('sw_program', C([0, 1], [0.1, 0.9]), 643),
    D('sw_prog_intensity', C([1, 2], [0.8, 0.2]), 647, when='sw_program == 1', otherwise=nan),
    D('rate_engage_sw_program', U(0.05, 0.1), 650, when='sw_program == 1', otherwise=nan),
    D('rate_disengage_sw_program', U(0.02, 0.04), 651, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_newp', U(0.05, 0.1), 652, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_6mtest', U(0.2, 0.35, 0.5), 653, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_int', U(0.3, 0.5, 0.7), 654, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_adh', U(0.1, 0.15, 0.25), 655, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_lossdiag', U(0.3, 0.5, 0.7), 656, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_prep_any', U(0.05, 0.1), 657, when='sw_program == 1', otherwise=nan),
    D('effect_sw_prog_pers_sti', U(0.1, 0.2), 658, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_newp', U(2, 3), 661, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_6mtest', U(1.5, 2), 662, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_int', U(1.5, 2, 3), 663, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_adh', U(2, 3, 4), 664, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_lossdiag', U(1.5, 2, 3), 665, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_prep', U(2, 2.5), 666, when='sw_program == 1', otherwise=nan),
    D('fold_hi_sw_prog_sti', U(3, 4), 667, when='sw_program == 1', otherwise=nan),
    D('rate_engage_sw_program', U(0.1, 0.2, 0.3), 670, key='rate_engage_sw_program@670', when='sw_program == 1 and sw_prog_intensity == 2'),
    D('rate_disengage_sw_program', U(0.01, 0.03), 671, key='rate_disengage_sw_program@671', when='sw_program == 1 and sw_prog_intensity == 2'),

    # CIRCUMCISION (SAS 684-708)
    D('circ_inc_rate', C([0.0001, 0.001, 0.003, 0.01, 0.1], [0.1, 0.3, 0.4, 0.1, 0.1]), 691),
    D('circ_red_10_14', U(0.1, 0.2, 0.3), 695),
    D('circ_inc_15_19', U(1.5, 2, 3), 696),
    D('circ_red_20_30', U(0.3, 0.4, 0.5), 697),
    D('circ_red_30_50', U(0.15, 0.25, 0.35), 698),
    D('rel_incr_circ_post_2013', C([0.8, 1, 3, 7], [0.1, 0.25, 0.25, 0.4]), 699),
    D('prob_birth_circ', C([0.05, 0.1, 0.4, 0.9], [0.3, 0.4, 0.2, 0.1]), 705),

    # ALL PREP (SAS 710-734)
    D('prep_any_strategy', U(4, 8, 14), 714),
    D('prep_dependent_prev_vg1000', C([0, 1], [0.33, 0.67]), 723),
    D('prep_vlg1000_threshold', C([0.005, 0.01], [0.5, 0.5]), 724),
    D('rate_test_startprep_any', U(0.25, 0.5, 0.75), 726),
    D('prob_prep_any_restart_choice', U(0.05, 0.1, 0.2), 730),

    # ORAL PREP (SAS 737-776)
    D('prob_prep_oral_b', U(0.1, 0.3), 749),
    D('prep_oral_efficacy', C([0.9, 0.95], [0.2, 0.8]), 757),
    D('rate_choose_stop_prep_oral', U(0.02, 0.1, 0.3), 759),
    D('higher_future_prep_oral_cov', C([0, 1], [1, 0]), 762),
    D('pref_prep_oral_beta_s1', U(1.1, 1.3, 1.5), 765),
    D('rr_mort_tdf_prep', C([1.005, 1.01, 1.03], [0.65, 0.3, 0.05]), 771),
    D('oral_prep_eff_3tc_ten_res', U(0.25, 0.5), 776),

    # INJECTABLE CABOTEGRAVIR PREP (SAS 779-835)
    D('prep_inj_efficacy', C([0.9, 0.95, 0.98], [0.2, 0.4, 0.4]), 789),
    D('rate_choose_stop_prep_inj', C([0.05, 0.15, 0.3], [0.8, 0.1, 0.1]), 790),
    D('prep_inj_effect_inm_partner', U(0, 0.25, 0.5), 793),
    D('cab_time_to_lower_threshold_g', U(1, 2), 795),
    D('pr_inm_inj_prep_primary', U(0.1, 0.2, 0.3, 0.5), 797),
    D('rel_pr_inm_inj_prep_tail_primary', U(0.25, 0.5, 0.75, 1, 1.33), 798),
    D('incr_res_risk_cab_inf_3m', U(1, 3, 5, 10, 20, 50), 800),
    D('hivtest_type_1_init_prep_inj', C([0, 1], [0.95, 0.05]), 806),
    D('hivtest_type_1_prep_inj', C([0, 1], [0.5, 0.5]), 808, when='hivtest_type_1_init_prep_inj == 1', otherwise=0),
    D('testt1_prep_inj_eff_on_res_prim', U(0.25, 0.5, 0.75), 809),
    D('sens_tests_prep_inj', U(1, 2, 3, 4), 814),
    D('sens_ttype3_prep_inj_primary', U(0, 0.1), 817),
    D('sens_ttype3_prep_inj_inf3m', U(0, 0.2), 817),
    D('sens_ttype3_prep_inj_infge6m', U(0.1, 0.25, 0.5), 818),
    D('sens_vct_testtype3_cab_tail', U(0.5, 0.8, 0.98), 833),
    D('reg_option_107_after_cab', C([0, 1], [0.8, 0.2]), 835),

    # DAPIVIRINE VAGINAL RING PREP (SAS 838-855)
    D('rate_choose_stop_prep_vr', C([0.05, 0.15, 0.3], [0.8, 0.1, 0.1]), 851),

    # POP WIDE TLD (SAS 860-896)
    D('rr_return_pop_wide_tld', U(1.5, 2, 3, 5), 863),
    D('rr_interrupt_pop_wide_tld', U(1/1.5, 1/2, 1/3, 1/5), 865),
    D('prob_tld_hiv_concern', U(0, 0.0001, 0.001), 867),
    D('prob_onartvis0_0_to_1', U(0.02, 0.05, 0.1), 869),
    D('prob_onartvis0_1_to_0', U(0.005, 0.01, 0.03, 0.05), 870),
    D('prob_test_pop_wide_tld_prep', U(0.1, 0.25), 872),
    D('pop_wide_tld_selective_hiv', U(10, 30, 100), 874),
    D('death_r_iris_pop_wide_tld', U(0.01, 0.03, 0.05), 879),
    D('prop_pep', U(0.5, 0.7, 0.9), 882),
    D('pep_efficacy', C([0.9, 0.95], [0.8, 0.2]), 883),
    D('artvis0_lower_adh', C([0, 1], [0.8, 0.2]), 885),
    D('pop_wide_prep_adh_effect', C([1, 0.75, 0.9, 1/0.9, 1/0.75], [0.6, 0.1, 0.1, 0.1, 0.1]), 889),
    D('prob_prep_pop_wide_tld', C([0.05, 0.1], [0.5, 0.5]), 892),
    D('inc_oral_prep_pref_pop_wide_tld', C([0.1, 0.3, 0.5], [0.33, 0.34, 0.33]), 894),

    # COVID-19 (SAS 899-902)
    D('cov_death_risk_mult', C([1, 2, 3], [0.8, 0.1, 0.1]), 902),
]


# --------------------------------------------------------------------------------------
# Fixed values: SAS 125-963, set without a draw (before any derivation or override)
# --------------------------------------------------------------------------------------

_FIXED = {
    'caldate1': 1989,  # 138
    'caldate_never_dot': 1989,  # 139
    'startyr': 1989.25,  # 153
    'newp_seed': 7,  # 160
    'hard_reach': 0,  # 173
    'can_be_pregnant': 0.95,  # 182
    'fold_preg1524': 2,  # 183
    'fold_preg2534': 1.9,  # 184
    'fold_preg4554': 0.2,  # 185
    'fold_preg5564': 0,  # 186
    'rate_want_no_more_children': 0.005,  # 188
    'condom_change_year_i': 0,  # 207
    'rr_sw_age_1519': 0.8,  # 208
    'rr_sw_age_2534': 0.3,  # 209
    'rr_sw_age_3549': 0.03,  # 210
    'rr_sw_life_sex_risk_3': 10,  # 211
    'rr_sw_prev_sw': 10,  # 212
    'rred_initial': 1,  # 226
    'msm_tr_factor': 3,  # 260
    'prob_prep_elig_msm': 0.2,  # 262
    'msm_rr_loss_at_diag': 3,  # 263
    'prob_start_pwid': 0.0003,  # 268
    'prob_stop_pwid': 0.2,  # 269
    'rr_pwid_female': 0.25,  # 270
    'prob_prep_elig_pwid': 0.3,  # 272
    'pwid_rr_loss_at_diag': 10,  # 273
    'tr_rate_primary': 0.16,  # 279
    'rate_loss_nnres_pmtct_maj': 0.75,  # 281
    'mean_sqrtcd4_inf': 27.5,  # 307
    'fold_incr_who3': 5,  # 309
    'fold_decr_hivdeath': 0.25,  # 310
    'fold_change_in_risk_base_rate': 1,  # 312
    'rate_sti': 0.05,  # 315
    'rate_persist_sti': 0.2,  # 317
    'fold_change_ac_death_rate_w': 1,  # 324
    'fold_change_ac_death_rate_m': 1,  # 324
    'prop_adc_crypm': 0.15,  # 330
    'prop_adc_sbi': 0.15,  # 331
    'rate_crypm_proph_init': 0,  # 334
    'rate_tb_proph_init': 0,  # 335
    'rate_sbi_proph_init': 0,  # 336
    'effect_tb_proph': 0.5,  # 337
    'effect_crypm_proph': 0.5,  # 338
    'effect_sbi_proph': 0.5,  # 339
    'tblam_eff_prob_diag_l': 0.5,  # 340
    'crag_eff_prob_diag_l': 0.5,  # 341
    'date_start_testing': 2003.5,  # 364
    'initial_rate_1sttest': 0,  # 365
    'initial_rate_reptest': 0,  # 366
    'test_rate_who4': 0.1,  # 367
    'test_rate_tb': 0.1,  # 368
    'test_rate_non_tb_who3': 0.05,  # 369
    'hivtest_type': 3,  # 370
    'date_pmtct': 2004,  # 371
    'pmtct_inc_rate': 0.2,  # 372
    'incr_test_year_i': 3,  # 373
    'sw_test_6mthly': 0,  # 374
    'rate_non_hiv_symptoms': 0.01,  # 378
    'np_lasttest': 0,  # 381
    'newp_lasttest': 0,  # 382
    'prob_test_postdel': 0.95,  # 386
    'rr_testing_female': 1.5,  # 402
    'prob_self_test_hard_reach': 0,  # 404
    'rate_self_test': 0,  # 408
    'self_test_sens': 0.93,  # 410
    'prob_pos_self_test_conf': 0.8,  # 412
    'secondary_dist_self_test': 0,  # 414
    'secondary_self_test_targeting': 1,  # 417
    'art_monitoring_strategy': 8,  # 423
    'base_res_test': 0,  # 424
    'flr': 0,  # 425
    'third_line': 1,  # 427
    'art_intro_date': 2004,  # 428
    'v_min_art': 1,  # 429
    'sd_v_art': 0.5,  # 430
    'sd_cd4': 1.2,  # 431
    'sd_measured_cd4': 1.7,  # 432
    'prob_supply_interrupted': 0.003,  # 433
    'prob_supply_resumed': 0.8,  # 434
    'rate_loss_acq_nnm_offart': 0.05,  # 435
    'prob_nnresmaj_sd_nvp': 0.35,  # 437
    'prob_nnresmaj_dual_nvp': 0.045,  # 438
    'fold_change_tams_risk': 1,  # 441
    'fold_change_151_risk': 1,  # 442
    'is_red_activity': 0,  # 443
    'sd_patient_cd4_rise_art': 0.2,  # 444
    'prob_cd4_meas_done': 0.85,  # 445
    'cm_1stvis_return_vlmg1000': 1,  # 446
    'crag_cd4_l100': 0,  # 447
    'crag_cd4_l200': 0,  # 448
    'tblam_cd4_l100': 0,  # 449
    'tblam_cd4_l200': 0,  # 450
    'prob_who3_diagnosed': 0.5,  # 451
    'prob_who4_diagnosed': 0.8,  # 452
    'res_test_6m_if_vlg1000': 0,  # 453
    'sd_vl_whb': 0.5,  # 454
    'decr_sd_vl_whb': 0.05,  # 455
    'vl_whb_offset': 0,  # 456
    'sv_secondline': 1,  # 457
    'ntd_risk_dol': 0,  # 460
    'pir_higher_potency': 1,  # 465
    'rate_ch_art_init_str_4': 0.4,  # 469
    'rate_ch_art_init_str_9': 0.4,  # 469
    'rate_ch_art_init_str_10': 0.4,  # 469
    'rate_ch_art_init_str_3': 0.4,  # 469
    'r_swi_efa_cns': 0.02,  # 474
    'r_swi_efa_ras': 0.05,  # 475
    'r_swi_nev_hep': 0.1,  # 476
    'r_swi_nev_ras': 0.15,  # 477
    'r_swi_zdv_nau': 0.08,  # 478
    'r_swi_zdv_head': 0.02,  # 479
    'r_swi_zdv_lip': 0.01,  # 480
    'r_swi_zdv_ane': 0.05,  # 481
    'r_swi_zdv_lac': 1,  # 482
    'r_swi_ten_neph': 0.2,  # 483
    'r_swi_lpr_nau': 0.05,  # 484
    'r_swi_lpr_dia': 0.05,  # 485
    'r_swi_taz_nau': 0.05,  # 486
    'r_swi_taz_dia': 0.05,  # 487
    'r_swi_dol_cns': 0.02,  # 488
    'rate_loss_acq_pim_offart': 0.2,  # 489
    'rate_loss_acq_iim_offart': 0.2,  # 490
    'r_otx_start': 0.03,  # 493
    'r_ane_start_zdv': 0.03,  # 494
    'p_ane_stops_zdv': 0.8,  # 495
    'r_lip_start_zdv': 0.015,  # 496
    'r_lac_start_zdv': 0.0002,  # 497
    'r_head_start_zdv': 0.1,  # 498
    'p_head_stops_zdv': 0.6,  # 499
    'r_nau_start_zdv_lpr': 0.03,  # 500
    'p_nau_stops_zdv_lpr': 0.5,  # 501
    'r_dia_start_lpr': 0.02,  # 502
    'p_dia_stops_lpr': 0.5,  # 503
    'r_dia_start_taz_dar': 0.01,  # 504
    'p_dia_stops_taz_dar': 0.5,  # 505
    'r_res_start_nev': 0.1,  # 506
    'r_hep_start_nev': 0.02,  # 507
    'r_weightg_start_dol': 0.01,  # 508
    'r_cns_start_dol': 0.05,  # 509
    'p_cns_stops_dol': 0.6,  # 510
    'r_cns_start_efa': 0.1,  # 511
    'p_cns_stops_efa': 0.2,  # 512
    'r_ras_start_efa': 0.03,  # 513
    'r_neph_start_ten': 0.0035,  # 514
    'p_neph_stops_ten': 0,  # 515
    'p_neph_stops_after_ten': 0.1,  # 516
    'effect_pcp_p_death_rate': 0.8,  # 619
    'ind_effect_art_hiv_disease_death': 0.6,  # 620
    'age_effect_stop_sexwork': 3,  # 623
    'date_sw_prog_intro': 2010,  # 642
    'mc_int': 2008,  # 687
    'test_link_circ': 1,  # 688
    'test_link_circ_prob': 0.05,  # 689
    'rel_incr_circ_post_2023': 0,  # 703
    'abs_decr_birth_circ': 0,  # 708
    'prob_prep_any_visit_counsel': 0,  # 717
    'rate_test_onprep_any': 1,  # 718
    'prep_willingness_threshold': 0.2,  # 721
    'add_prep_any_uptake_sw': 0,  # 733
    'date_prep_oral_intro': 2018.25,  # 747
    'dur_prep_oral_scaleup': 4,  # 748
    'annual_testing_prep_oral': 0.25,  # 752
    'rel_prep_oral_adh_younger': 0.8,  # 754
    'pop_wide_tld_prob_egfr': 0,  # 767
    'pr_184m_oral_prep_primary': 0.3,  # 773
    'pr_65m_oral_prep_primary': 0.1,  # 774
    'date_prep_inj_intro': 2027,  # 781
    'dur_prep_inj_scaleup': 5,  # 782
    'annual_testing_prep_inj': 0.25,  # 786
    'date_prep_vr_intro': 2100,  # 842
    'prep_vr_efficacy': 0.31,  # 843
    'dur_prep_vr_scaleup': 2,  # 846
    'prob_sbp_increase': 0.1,  # 911
    'prob_test_sbp_undiagnosed': 0.01,  # 913
    'measurement_error_var_sbp': 7,  # 915
    'prob_test_sbp_diagnosed': 0.1,  # 918
    'prob_imm_anti_hypertensive': 0.9,  # 920
    'prob_start_anti_hyptertensive': 0.01,  # 923
    'prob_visit_hypertension': 0.7,  # 925
    'interval_visit_hypertension': 1,  # 927
    'prob_stop_anti_hypertensive': 0.03,  # 930
    'prob_intensify_1_2': 0.1,  # 932
    'prob_intensify_2_3': 0.1,  # 934
    'effect_sbp_cvd_death': 0.05,  # 936
    'effect_gender_cvd_death': 0.4,  # 938
    'effect_age_cvd_death': 0.03,  # 940
    'base_cvd_death_risk': 2e-05,  # 942
    'non_hiv_tb_risk': 0.0005,  # 946
    'non_hiv_tb_death_risk': 0.3,  # 947
    'non_hiv_tb_prob_diag_e': 0.5,  # 948
}


# --------------------------------------------------------------------------------------
# Malawi include: malawi_parameters.sas (MW), applied at SAS 951
# --------------------------------------------------------------------------------------

MALAWI = {
    'country': 'Malawi',                # MW 11
    'caldate1': 1984,                   # MW 12 (core 1989); startyr stays 1989.25
    'caldate_never_dot': 1984,          # MW 13
    'inc_cat': 5,                       # MW 16: core draw of inc_cat (SAS 171) discarded
    'date_start_testing': 2005,         # MW 23
    'test_targeting': C([1, 1.25, 1.5], [0.5, 0.3, 0.2]),                            # MW 25, redrawn
    'an_lin_incr_test': C([0.002, 0.003, 0.005, 0.01], [0.10, 0.25, 0.35, 0.30]),    # MW 27-29, redrawn
    'date_test_rate_plateau': 2019,     # MW 31
    # MW 37-40: fold_change_in_risk_base_rate = 0.85 is commented out; stays 1
    'fold_decr_hivdeath': 0.15,         # MW 42
    'fx': 0.85,                         # MW 44 (replaces the draw at SAS 356)
    'prob_loss_at_diag': 0.05,          # MW 50 (replaces SAS 520)
    'reg_option_104': 1,                # MW 52 (replaces SAS 426)
    'rate_ch_art_init_str_9': 0.1,      # MW 54
    'rate_int_choice': 0.003,           # MW 56 (replaces SAS 560)
    'circ_inc_rate': 0.001,             # MW 62 (replaces SAS 691, after its use at SAS 702)
    'prob_birth_circ': 0.2,             # MW 64 (replaces SAS 705)
    'prep_any_strategy': U(1, 3),       # MW 66, redrawn (core 4/8/14 at SAS 714)
}


# --------------------------------------------------------------------------------------
# Draws inside the time loop that look commented out (note 5); for the network part
# --------------------------------------------------------------------------------------

IN_LOOP = {
    # SAS 3322: generated code runs without its own randvar = rand('uniform'), so it
    # reads the randvar left by the previous %sample for that person (the SAS 3323 draw
    # of the previous quarter; SAS 1806 in the first quarter).
    'ych_risk_beh_newp': dict(line=3322, dist=C([0.5, 0.6, 0.7, 0.8, 0.9, 1.0], [0.05, 0.15, 0.30, 0.35, 0.10, 0.05]),
                              randvar='stale'),
    # SAS 3323: a fresh draw per person per quarter.
    'ych2_risk_beh_newp': dict(line=3323, dist=C([0.975, 0.990, 0.995, 1, 1/0.995, 1/0.990, 1/0.975],
                                                 [0.05, 0.05, 0.15, 0.5, 0.15, 0.05, 0.05]), randvar='fresh'),
}


NOTES = __doc__[__doc__.index('Ambiguities'):]


# --------------------------------------------------------------------------------------
# Derivations
# --------------------------------------------------------------------------------------

def _derive_section1(p, draws):
    """Dependencies inside SAS 125-949, before the include."""
    p['p_hard_reach_m'] = p['p_hard_reach_w'] + p['hard_reach_higher_in_men']             # SAS 176
    p['prob_stop_breastfeeding_yr2'] = nan                                                # SAS 198-199: not assigned (note 1)
    p['rate_loss_nnres_pmtct_min'] = p['rate_loss_nnres_pmtct_maj']                       # SAS 281
    p['fold_change_yw'] = draws['tmp@287'] * p['fold_change_w']                           # SAS 287
    p['self_test_targeting'] = p['test_targeting']                                        # SAS 406 (core draw, note 2)
    p['efa_higher_potency'] = p['dol_higher_potency']                                     # SAS 463
    for f, g in ((1, 2), (2, 4)):                                                         # SAS 597-603
        if p['greater_tox_zdv'] == f:
            for k in ('r_nau_start_zdv_lpr', 'r_lip_start_zdv', 'r_ane_start_zdv', 'r_head_start_zdv', 'r_lac_start_zdv'):
                p[k] = g * p[k]
    if p['sw_program'] == 1 and p['sw_prog_intensity'] == 2:                              # SAS 669-679
        p['effect_sw_prog_newp'] *= p['fold_hi_sw_prog_newp']
        p['effect_sw_prog_6mtest'] *= p['fold_hi_sw_prog_6mtest']
        p['effect_sw_prog_int'] /= p['fold_hi_sw_prog_int']
        p['effect_sw_prog_adh'] *= p['fold_hi_sw_prog_adh']
        p['effect_sw_prog_lossdiag'] /= p['fold_hi_sw_prog_lossdiag']
        p['effect_sw_prog_prep_any'] *= p['fold_hi_sw_prog_prep']
        p['effect_sw_prog_pers_sti'] *= p['fold_hi_sw_prog_sti']
    if p['circ_inc_rate'] == 0.1:                                                         # SAS 702 (core draw, note 2)
        p['rel_incr_circ_post_2013'] = min(p['rel_incr_circ_post_2013'], 1)
    if p['lower_future_art_cov'] == 1:                                                    # SAS 762
        p['higher_future_prep_oral_cov'] = 0
    p['prob_prep_inj_b'] = p['prob_prep_oral_b']                                          # SAS 783
    p['pref_prep_inj_beta_s1'] = p['pref_prep_oral_beta_s1'] + 0.3                        # SAS 804
    if p['hivtest_type_1_prep_inj'] == 1:                                                 # SAS 810-812
        p['pr_inm_inj_prep_primary'] *= p['testt1_prep_inj_eff_on_res_prim']
    sens = {1: (0.7, 0.85, 0.95), 2: (0.5, 0.7, 0.80), 3: (0.3, 0.5, 0.70), 4: (0.2, 0.3, 0.5)}  # SAS 820-831
    (p['sens_ttype1_prep_inj_primary'], p['sens_ttype1_prep_inj_inf3m'],
     p['sens_ttype1_prep_inj_infge6m']) = sens[int(p['sens_tests_prep_inj'])]
    p['prob_prep_vr_b'] = p['prob_prep_oral_b']                                           # SAS 847
    p['annual_testing_prep_vr'] = p['annual_testing_prep_oral']                           # SAS 849
    p['pref_prep_vr_beta_s1'] = p['pref_prep_oral_beta_s1'] - 0.1                         # SAS 855


# SAS 965-994: sex-worker newp category start shares and transitions, by sw_trans_matrix
_SW_INIT = {1: (0.05, 0.93, 0.01, 0.005, 0.005), 2: (0.20, 0.75, 0.03, 0.01, 0.01), 3: (0.20, 0.75, 0.03, 0.01, 0.01)}
_SW_LEV = {
    1: ((0.75, 0.24, 0.01, 0.000, 0.000), (0.22, 0.75, 0.03, 0.000, 0.000), (0.01, 0.05, 0.93, 0.005, 0.005),
        (0.00, 0.00, 0.030, 0.950, 0.020), (0.00, 0.00, 0.000, 0.050, 0.95)),
    2: ((0.99, 0.01, 0.000, 0.000, 0.000), (0.01, 0.98, 0.010, 0.000, 0.000), (0.00, 0.01, 0.98, 0.010, 0.000),
        (0.000, 0.000, 0.010, 0.98, 0.010), (0.000, 0.000, 0.000, 0.01, 0.99)),
    3: ((0.20, 0.80, 0.000, 0.000, 0.000), (0.09, 0.90, 0.010, 0.000, 0.000), (0.00, 0.01, 0.98, 0.010, 0.000),
        (0.00, 0.01, 0.01, 0.97, 0.010), (0.00, 0.01, 0.01, 0.08, 0.90)),
}

# SAS 1532-1583: relative rate of new partners by age band (15-19 ... 60-64), men and women, by rred_a_p
_RRED_A = {
    1: ((0.30, 0.40, 0.85, 1.00, 0.85, 0.50, 0.40, 0.35, 0.20, 0.15),
        (1.80, 1.80, 1.00, 0.80, 0.50, 0.35, 0.30, 0.10, 0.03, 0.02)),
    2: ((0.65, 0.65, 1.20, 1.20, 0.65, 0.50, 0.45, 0.40, 0.35, 0.30),
        (1.10, 1.10, 1.00, 0.85, 0.55, 0.45, 0.35, 0.25, 0.20, 0.20)),
    3: ((0.05, 0.20, 1.00, 1.00, 0.65, 0.50, 0.45, 0.35, 0.25, 0.15),
        (2.50, 2.50, 1.00, 0.85, 0.55, 0.45, 0.35, 0.03, 0.01, 0.01)),
    4: ((0.05, 0.30, 0.80, 0.70, 0.65, 0.50, 0.45, 0.35, 0.25, 0.15),
        (3.00, 3.00, 1.00, 0.85, 0.40, 0.30, 0.15, 0.03, 0.01, 0.01)),
}

# SAS 1314-1415: shares of the cohort by entry band (inc1..), core inc_cat 1-3 (caldate1 1989) and Malawi
_INC = {
    1: (0.1800, 0.1650, 0.1440, 0.1140, 0.0900, 0.0800, 0.0680, 0.0470, 0.036, 0.027, 0.021, 0.016, 0.012),
    2: (0.1500, 0.1300, 0.1200, 0.1100, 0.1000, 0.0900, 0.0800, 0.0650, 0.048, 0.040, 0.030, 0.021, 0.016),
    3: (0.1280, 0.1190, 0.1130, 0.1040, 0.0970, 0.0900, 0.0810, 0.074, 0.060, 0.050, 0.038, 0.026, 0.020),
    'Malawi': (0.17252, 0.15514, 0.13775, 0.12036, 0.10316, 0.09117, 0.06499, 0.04829, 0.03753, 0.02350,
               0.01554, 0.01205, 0.00821, 0.00979),  # SAS 1400-1415; bands -75..-65, ..., 55..65 (SAS 1453-1469)
}


def _derive_after_include(p):
    """SAS 955-1101 and the run-level tables of the person section."""
    f = {1: 1.75, 3: 1 / 1.75, 4: 1 / 1.25}.get(int(p['inc_cat']), 1)                    # SAS 955-958
    p['prob_pregnancy_base'] = sas_round(p['prob_pregnancy_base'] * f, 0.001)             # SAS 959
    m = int(p['sw_trans_matrix'])                                                         # SAS 965-994
    for g in range(5):
        p[f'p_sw_init_newp_g{g + 1}'] = _SW_INIT[m][g]
        for h in range(5):
            p[f'sw_newp_lev_{g + 1}_{h + 1}'] = _SW_LEV[m][g][h]
    if p['hivtest_type'] == 1:                                                            # SAS 1002-1004
        p['sens_primary'], p['sens_vct'], p['spec_vct'] = 0.86, 0.98, 1
    elif p['hivtest_type'] == 3:
        p['sens_primary'], p['sens_vct'], p['spec_vct'] = p['sens_primary_testtype3'], 0.98, 0.992
    elif p['hivtest_type'] == 4:
        p['sens_primary'], p['sens_vct'], p['spec_vct'] = 0.75, 0.98, 1
    # SAS 1092-1097: constants on the same line follow the beta draws, so the constants are used
    p['util_hiv'] = 0.98
    p['util_tox'] = 0.75 if p['greater_disability_tox'] == 1 else 0.95
    p['util_non_tb_who3'], p['util_tb'], p['util_adc'] = 0.78, 0.60, 0.46
    for i, a in enumerate(range(15, 65, 5)):                                              # SAS 1532-1583
        p[f'rred_a_{a}m'] = _RRED_A[int(p['rred_a_p'])][0][i]
        p[f'rred_a_{a}w'] = _RRED_A[int(p['rred_a_p'])][1][i]
    inc = _INC.get(p.get('country')) or _INC.get(int(p['inc_cat']))                      # SAS 1314-1415
    if inc is not None:
        for i, v in enumerate(inc):
            p[f'inc{i + 1}'] = v


# --------------------------------------------------------------------------------------
# Public interface
# --------------------------------------------------------------------------------------

def prior():
    """Every run-level draw of SAS 125-963, in source order: key -> D (name, dist, line, condition)."""
    return {d.key: d for d in _DRAWS}


def fixed():
    """Values set without a draw in SAS 125-963 (as first assigned; derivations and overrides not applied)."""
    return dict(_FIXED)


def sample(rng=None, country='Malawi'):
    """One run's parameters. rng: numpy Generator or seed. country: 'Malawi' or None (core, no include)."""
    rng = rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)
    p = fixed()
    draws = {}
    for d in _DRAWS:
        if d.when and not eval(d.when, {'nan': nan}, p):  # conditions are this module's own strings
            if d.otherwise is not None:
                p[d.name] = d.otherwise
            else:
                p.setdefault(d.name, nan)
            continue
        draws[d.key] = p[d.name] = d.dist.draw(rng, draws)
    _derive_section1(p, draws)
    if country == 'Malawi':
        for k, v in MALAWI.items():
            p[k] = v.draw(rng) if isinstance(v, C) else v
    elif country is not None:
        raise ValueError(f'no parameters for country {country!r}')
    _derive_after_include(p)
    return p

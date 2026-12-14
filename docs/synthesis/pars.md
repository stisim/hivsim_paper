# Synthesis′ parameters (`models/synthesis/v4/pars.py`)

*13 Dec 2026, branch `synth-pars` (exploration). Built from `hiv_synthesis_MLW21Jan25.sas` + `malawi_parameters.sas` by a static reader (`sas_parse.py`). The SAS was read, not run. Line numbers are those files' ("SAS n", "MW n").*

## What's covered

- **Prior (`prior()`): 199 run-level draws** in the parameter section (SAS 125–963), in SAS order:
  - 184 macro draws: 62 `%sample`, 122 `%sample_uniform`. That's 179 distinct names: `tmp` is drawn 3 times, and `prob_stop_breastfeeding_yr1`, `rate_engage_sw_program` and `rate_disengage_sw_program` twice each.
  - 15 `rand()` draws (uniform, lognormal, normal, beta).
  - 26 of them are conditional (sex-work disadvantage and programme, external exposure, CD4 monitoring, CAB-LA test type), with the value set on the other branch.
- **Fixed (`fixed()`):** 190 constants of SAS 125–963.
- **Malawi (`MALAWI`):** all 17 statements of the include. Of those:
  - 3 are redraws (`test_targeting`, `an_lin_incr_test`, `prep_any_strategy`);
  - 1 statement looks like an override but is a comment (`fold_change_in_risk_base_rate`).
- **Derived (in `sample()`):**
  - the section-1 dependencies;
  - fertility by `inc_cat` (955–959);
  - the sex-worker tables (965–994), test sensitivity (1002–1004) and utilities (1092–1097);
  - the run-level tables of the person section: `rred_a_*` by `rred_a_p` (1532–1583) and `inc*` (1314–1415, core and Malawi).
- **Not covered:**
  - the 64 unused `_u*` uniforms (141–149);
  - costs (1013–1087);
  - the sexual-behaviour and age-mixing matrices chosen by `sex_beh_trans_matrix_*` and `sex_age_mixing_matrix_*` (3519 on; for the network part);
  - person-level draws;
  - options after 2024.

The tests check every draw (name, line, values, probabilities, order) and every constant against the parser's reading of the source. They also check the Malawi include and empirical frequencies, including the dependencies.

## Points to clarify with the Synthesis team (followed here as we read them)

1. **`prob_stop_breastfeeding_yr2` is not assigned a value in the files we have.** SAS 199 samples into `_yr1` again, so `_yr1` ∈ {0.07, 0.13, 0.20} and `_yr2` is missing. SAS 4567 tests `xx < .`, which is then false, so nobody stops breastfeeding in year 2 by that route. To clarify: is `_yr2` set elsewhere, or is line 199 meant to sample `_yr2`?
2. **The include comes after derivations from core draws.**
   - `self_test_targeting` copies the core `test_targeting` (P = 0.2/0.6/0.2), not the Malawi redraw (0.5/0.3/0.2).
   - The cap on `rel_incr_circ_post_2013` (SAS 702) fires when the core draw of `circ_inc_rate` is 0.1 (10% of runs), although Malawi then fixes `circ_inc_rate` at 0.001.
   - To clarify: is this order intended?
3. **Core draws replaced by Malawi** have no effect: `inc_cat`, `fx`, `prob_loss_at_diag`, `reg_option_104`, `rate_int_choice`, `circ_inc_rate`, `prob_birth_circ`, the core `prep_any_strategy`, `an_lin_incr_test` and `date_test_rate_plateau`. They stay in `prior()` because SAS draws them.
4. **SAS missing becomes `nan`.** Example: the sex-worker programme parameters when `sw_program = 0`.
5. **The in-loop redraw that looks commented out (SAS 3321–3323), probably the most consequential point.** Our reading of SAS's comment rules:
   - The text is `*In 2021` / `%sample(ych_risk_beh_newp, …)` / `%sample(ych2_risk_beh_newp, 0.975 … 1/0.975, …);`.
   - SAS runs macro calls inside `*` comments. The comment swallows only the first generated statement, `randvar = rand('uniform');`. So each quarter, for each person:
     - `ych_risk_beh_newp` is reassigned from the previous quarter's `randvar`;
     - `ych2_risk_beh_newp` is redrawn around 1.
   - The run-level values (216, 218) then act only in the first quarter, in 1984; `rred_rc` uses them only from 1995.
   - This changes the post-1995 trend in risk behaviour from one run-level factor into per-person, per-quarter noise.
   - We can't confirm this without SAS and may have misread it. The Figshare Zimbabwe deposit, stripped of comments, has no such lines, and its header says the cleaned file wasn't run. `pars.IN_LOOP` records both distributions for the network part.
   - It is the only `%sample` inside a `*` comment in the file (`sas_parse.star_comment_calls`).
   - To clarify: are these lines run in UCL's runs, and is the intended post-1995 trend the run-level factor or the per-quarter redraw?
6. **Smaller points:**
   - Rounding follows SAS `round(x, unit)`: halves away from zero.
   - `%sample` uses cumulative thresholds, so the last value takes the remainder; all lists here sum to 1.
   - The random streams don't match SAS's; only distributions do (as in the contract).

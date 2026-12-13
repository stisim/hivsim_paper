"""Tests for Synthesis′ synth_pars.py against the SAS source it transcribes."""

import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import synth_pars as pars  # noqa: E402
import sas_parse  # noqa: E402

EXT = os.path.expanduser('~/ext/synthesis_figshare')
MAIN = os.path.join(EXT, 'hiv_synthesis_MLW21Jan25.sas')
MW = os.path.join(EXT, 'malawi_parameters.sas')
needs_sas = pytest.mark.skipif(not os.path.exists(MAIN), reason='SAS source not available')

nan = float('nan')
PARAM_SECTION = (125, 963)  # "PARAMETER VALUES" heading to "END OF PARAMETER LIST"


@pytest.fixture(scope='module')
def sas_items():
    return sas_parse.parse(MAIN, *PARAM_SECTION)


@needs_sas
def test_prior_matches_every_draw_in_source(sas_items):
    """Catches a dropped, duplicated, reordered or mistyped draw."""
    src = [i for i in sas_items if i.kind.startswith('sample')]
    ours = [d for d in pars.prior().values() if d.src.startswith('sample')]
    assert len(ours) == len(src) == 184
    for d, s in zip(ours, src):
        assert (d.name, d.line, d.src) == (s.name, s.line, s.kind)
        np.testing.assert_allclose(d.dist.values, s.values, err_msg=d.key)
        np.testing.assert_allclose(d.dist.probs, s.probs, err_msg=d.key)
    # continuous rand() draws (excluding the run label and the unused _u1.._u64)
    rand_src = [i for i in sas_items if i.kind == 'rand' and i.name != 'run' and not i.name.startswith('_u')]
    rand_ours = [d for d in pars.prior().values() if d.src == 'rand']
    assert len(rand_ours) == len(rand_src) == 15
    assert sorted(d.line for d in rand_ours) == sorted(i.line for i in rand_src)


@needs_sas
def test_fixed_matches_source(sas_items):
    """Catches a mistyped constant."""
    drawn = {i.name for i in sas_items if i.kind != 'assign'} | {d.name for d in pars.prior().values()}
    src = {i.name: sas_parse.num(i.expr) for i in sas_items
           if i.kind == 'assign' and not i.conds and sas_parse.num(i.expr) is not None
           and i.name not in drawn and not i.name.startswith('_u')}
    assert pars.fixed() == pytest.approx(src)


def test_probabilities_sum_to_one():
    dists = [d.dist for d in pars.prior().values() if isinstance(d.dist, pars.C)]
    dists += [v for v in pars.MALAWI.values() if isinstance(v, pars.C)]
    dists += [v['dist'] for v in pars.IN_LOOP.values()]
    for c in dists:
        assert sum(c.probs) == pytest.approx(1), c


@needs_sas
def test_malawi_include_applied():
    """Every statement of the include is in MALAWI and lands in a Malawi draw."""
    p = pars.sample(3)
    for it in sas_parse.parse(MW):
        v = pars.MALAWI[it.name]
        if it.kind == 'assign':
            expected = it.expr.strip("'") if it.expr.startswith("'") else sas_parse.num(it.expr)
            assert v == expected and p[it.name] == expected
        else:
            np.testing.assert_allclose(v.values, it.values)
            np.testing.assert_allclose(v.probs, it.probs)
            assert p[it.name] in v.values
    assert p['fold_change_in_risk_base_rate'] == 1  # MW 39 is a comment
    assert p['inc_cat'] == 5 and p['inc14'] == 0.00979
    core = pars.sample(3, country=None)
    assert core['caldate1'] == 1989 and core['inc_cat'] in (1, 2, 3)


def same(a, b):
    return a.keys() == b.keys() and all(a[k] == b[k] or (a[k] != a[k] and b[k] != b[k]) for k in a)


def test_reproducible():
    assert same(pars.sample(42), pars.sample(42))
    assert not same(pars.sample(42), pars.sample(43))


def test_empirical_frequencies():
    """Draw frequencies match the declared probabilities, including dependencies and overrides."""
    rng = np.random.default_rng(0)
    n = 3000
    runs = [pars.sample(rng) for _ in range(n)]

    def check(key, values, probs):
        x = np.array([r[key] for r in runs], dtype=float)
        for v, q in zip(values, probs):
            freq = np.mean(np.isnan(x)) if v != v else np.mean(np.isclose(x, v))
            assert abs(freq - q) < 4 * np.sqrt(q * (1 - q) / n) + 1e-9, (key, v, freq, q)

    check('adh_pattern', [1, 2, 3, 4, 5, 6, 7], [0.05, 0.75, 0.10, 0.05, 0.03, 0.01, 0.01])
    check('test_targeting', [1, 1.25, 1.5], [0.5, 0.3, 0.2])        # Malawi redraw (MW 25)
    check('self_test_targeting', [1, 1.25, 1.5], [0.2, 0.6, 0.2])   # copies the core draw (SAS 406)
    check('prep_any_strategy', [1, 3], [0.5, 0.5])                  # MW 66
    check('sw_prog_intensity', [nan, 1, 2], [0.1, 0.9 * 0.8, 0.9 * 0.2])  # only if sw_program = 1
    check('rate_engage_sw_program', [nan, 0.05, 0.10, 0.20, 0.30],
          [0.1, 0.72 / 2, 0.72 / 2 + 0.18 / 3, 0.18 / 3, 0.18 / 3])  # redrawn if intensity 2 (SAS 670)
    check('cd4_monitoring', [1, 0], [0.05 * 0.5, 1 - 0.05 * 0.5])   # SAS 593
    check('rel_incr_circ_post_2013', [0.8, 1, 3, 7], [0.1, 0.25 + 0.1 * 0.65, 0.25 * 0.9, 0.4 * 0.9])  # cap, SAS 702
    x = np.array([r['prob_pregnancy_base'] for r in runs])
    assert 0.06 <= x.min() and x.max() <= 0.11 and abs(x.mean() - 0.085) < 0.002


@needs_sas
def test_star_commented_macro_calls():
    """The only %sample call inside a * comment is the in-loop one documented in pars.IN_LOOP."""
    found = [(i.line, i.name) for i in sas_parse.star_comment_calls(MAIN)]
    assert found == [(3322, 'ych_risk_beh_newp')]
    assert pars.IN_LOOP['ych_risk_beh_newp']['line'] == 3322

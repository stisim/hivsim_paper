"""
Tier 2: the knobs (common/knobs.py) and the refit (common/swaps/refit.py). The fast ones take seconds; the ones that run
EMOD′ and Optima′ about a minute each.

    conda run -n hp_rc3 python -m pytest common/swaps/tests/test_refit.py -v
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pytest

here = Path(__file__).resolve().parent
repo = here.parents[2]
sys.path[:0] = [str(repo / 'models' / 'emod' / 'v4'), str(repo)]
import harness # noqa: E402,F401 (first, as in test_runner.py)
from common import swaps # noqa: E402
from common.swaps import refit, runner # noqa: E402
from common.cascade.params import Params # noqa: E402
from common.outputs import yearly # noqa: E402

TABLES = repo / 'common' / 'cascade' / 'tables'
TOY = dict(models=dict(a='common/swaps/tests/toy_a.py', b='common/swaps/tests/toy_b.py'), stop=2003)


def test_uptake_scales_rates_into_art():
    """ Params(uptake=k): probabilities into ART by their hazard, intervals divided, Optima's testing rates multiplied;
    ANC testing scaled too (decided 3 Dec); nothing else moves (catches a row scaled the wrong way, or a loss or infant testing scaled) """
    E = Params(TABLES / 'malawi_emod_set000_params.csv')
    E2 = E.with_uptake(2)
    assert E.with_uptake(1) is E
    for y in (2005, 2015):
        assert np.isclose(E2.p('hct', 'p_uptake', y), 1 - (1 - E.p('hct', 'p_uptake', y))**2)
        assert np.isclose(E2.p('staging', 'p_link_art', y, 'f'), 1 - (1 - E.p('staging', 'p_link_art', y, 'f'))**2)
        assert E2.p('staging', 'p_lost', y) == E.p('staging', 'p_lost', y)
        assert np.isclose(E2.p('anc', 'p_test', y), 1 - (1 - E.p('anc', 'p_test', y))**2)
        assert E2.p('infant', 'p_test', y) == E.p('infant', 'p_test', y)
    assert np.allclose(E2.delay('hct', 'test_interval')[1], np.array(E.delay('hct', 'test_interval')[1])/2)
    assert E2.delay('art', 'dropout_delay') == E.delay('art', 'dropout_delay')
    O = Params(TABLES / 'malawi_optima_params.csv')
    O2 = O.with_uptake(1.5)
    for a, b in zip(O.records, O2.records):
        ratio = b['fn'](2010)/a['fn'](2010) if a['fn'](2010) else 1
        assert np.isclose(ratio, 1.5 if a['parameter'] in ('hivtest', 'aidstest') else 1), a['parameter']


def test_scores_match_targetfit():
    """ The vectorised score equals targetfit.score() part by part (the scoring is targetfit's) """
    t = refit.targets()
    rng = np.random.default_rng(1)
    V = t.value.values*(1 + 0.2*rng.standard_normal((3, len(t))))
    for v, s in zip(V, refit.scores(V, t)):
        parts = refit.score(dict(zip(t.index, v)), t, by_part=True)
        assert np.allclose(s, [parts[p] for p in refit.PARTS])


def test_optimum_recovers_known_knobs():
    """ From noisy runs on a 3 x 3 design whose outputs hit every target at known knobs, the emulator and grid find
    those knobs (catches swapped axes, a sign, or the prior dominating) """
    t = refit.targets()
    rng = np.random.default_rng(2)
    xstar = np.log([0.7, 1.3])
    J = rng.standard_normal((2, len(t)))*np.maximum(refit.sd(t), 1e-3)*3 # Each target moves by a few sds over the box
    X = np.repeat(refit.design([0, 0], refit.HALF), 3, axis=0)
    V = t.value.values + (X - xstar) @ J + 0.3*refit.sd(t)*rng.standard_normal((len(X), len(t)))
    o = refit.optimum(X, V, t, [0, 0], refit.HALF)
    assert not o['edge']
    assert np.allclose(o['x'], xstar, atol=0.05), o['knobs']


def test_toy_knobs_in_store(tmp_path):
    """ Knobs go with the run: default knobs keep the hybrid's ID, others give their own, and the manifest and load() carry them """
    cfg = dict(TOY, hybrids=[dict(D='a', N='a', V='a')], pairs=dict(a=[0, 1]), seeds=1)
    version = dict(runner.code_version(), **runner.pins())
    h = cfg['hybrids'][0]
    assert runner.hybrid_id(h, cfg, version) == runner.hybrid_id(h, cfg, version, dict(beta=1.0, art_uptake=1))
    assert runner.hybrid_id(h, cfg, version) != runner.hybrid_id(h, cfg, version, dict(beta=1.2))
    swaps.run(cfg, out=tmp_path, cores=1)
    kcfg = dict(cfg, knobs={swaps.name(h): {1: dict(beta=1.2)}})
    rows = swaps.run(kcfg, out=tmp_path, cores=1)
    assert len(rows) == 1 and rows[0]['beta'] == 1.2 # Pair 0's run is the uncompensated one, already stored
    man = pd.read_csv(tmp_path / 'manifest.csv')
    assert len(man) == 3 and man.beta.fillna(1).tolist() == [1, 1, 1.2]
    df = swaps.load(kcfg, out=tmp_path)
    assert sorted(df.groupby('pair').beta.first().tolist()) == [1, 1.2] and df.hybrid.nunique() == 2


@pytest.mark.parametrize('model,knob', [('emod', 'beta'), ('emod', 'art_uptake'), ('optima', 'beta'), ('optima', 'art_uptake')])
def test_knobs_act(model, knob):
    """ Each model's factories apply the knobs where they own them: beta raises new infections in EMOD′ (T) and Optima′'s
    modules (T); art_uptake raises the number diagnosed in EMOD′'s condensed cascade and in Optima's table on Optima′ (C) """
    cfg = dict(models=dict(emod='models/emod/v4/components.py', optima='models/optima/v4/components.py'), stop=2006, pairs=dict(emod=[0], optima=[None]))
    cell = swaps.cells(cfg)[0]
    choice = dict(D='emod', RN='emod', V='emod', C='emod') if model == 'emod' else dict(D='optima', S='optima', T='optima', H='optima', C='optima')
    def run(**knobs):
        return yearly(swaps.build(choice, cell, cfg, knobs=knobs).run().analyzers.outputs).set_index('year')
    base, moved = run(), run(**{knob: 1.5 if knob == 'beta' else 3})
    if knob == 'beta':
        assert moved.loc[1991:2005, 'new_infections'].sum() > 1.2*base.loc[1991:2005, 'new_infections'].sum()
    else:
        assert moved.loc[2005, 'diagnosed'] > 1.2*base.loc[2005, 'diagnosed']

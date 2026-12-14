"""
Synthesis′ assembled (models/synthesis/v4/components.py): the five parts together, at a small cohort.

    pytest tests/test_synth_integration.py    # env hp_v4; seconds
"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'models' / 'synthesis' / 'v4'))
import importlib.util # noqa: E402
_spec = importlib.util.spec_from_file_location('synth_components', Path(__file__).resolve().parents[1] / 'models' / 'synthesis' / 'v4' / 'components.py')
components = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(components) # by path: other models also have a components.py


def test_parts_connect():
    """ Before 2016.25 monitoring is clinical, so first-line failure, and switches to second line, come only from H's
    WHO3/TB/ADC events: switches then show the events reach the cascade (they were once cleared before it read them).
    Every infection SynthT makes is in H's results (SynthT steps before H), seeds included. The regimen substitutions
    (ZDV to TDF, everyone to TLD in 2021) are not failures: on ART at the end, those the cascade never switched to a
    second line are on H's first line """
    sim = components.make_sim(n=30_000, seed=3, par_seed=25, pars=dict(fold_tr=1.5, newp_factor=2, pr_switch_line=0.75), verbose=0)
    sim.run()
    yrs = np.asarray(sim.t.yearvec)
    cas, hiv, t = sim.interventions.cascade, sim.diseases.hiv, sim.diseases.synth_t
    assert np.sum(cas.results.switches[yrs < 2016.25]) > 0
    log = t.log()
    assert len(log) == np.sum(hiv.results.new_infections) and (log.route == 2).sum() > 0
    au = sim.people.auids
    on = au[hiv.onart.raw[au]]
    first = on[~cas.line2.raw[on]]
    assert len(first) > 100 and np.all(hiv.artline.raw[first] == 1)
    return

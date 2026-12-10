"""
Optima′ as modules (models/optima/v4/components.py) with EMOD's per-act infectiousness on ART: OptimaH's factors
for suppressed and unsuppressed (Optima: 1 - efftxsupp = 0 and 1 - efftxunsupp = 0.5 in Malawi) set to EMOD's
ARTMortalityTable multipliers (0.04 suppressive, 0.65 non-suppressive). Optima's mechanism stays (no ramp; its
svl/usvl moves). Analysis 32. In a config, `models: {'optima_artinf': '<this file>'}`.
"""
import sys
import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
OPT = REPO / 'models' / 'optima' / 'v4'
sys.path.insert(0, str(OPT))
_spec = importlib.util.spec_from_file_location('optima_components_artinf', OPT / 'components.py')
oc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(oc)
globals().update({k: v for k, v in vars(oc).items() if not k.startswith('__')})


def emod_multipliers():
    """ (suppressive, non-suppressive) from EMOD's campaign (the same for every parameter set and both sexes) """
    sys.path.insert(0, str(REPO / 'models' / 'emod' / 'v4'))
    import inputs as ei
    import cascade_host as ch
    t = ch.art_tables(ei.load(0, fixes=('mortality', 'reenrol')).events)
    m = {arm: {v['ART_Multiplier_On_Transmission_Prob_Per_Act'] for (a, _), v in t.items() if a == arm} for arm in ('suppressive', 'nonsuppressive')}
    assert all(len(v) == 1 for v in m.values()), m
    return m['suppressive'].pop(), m['nonsuppressive'].pop()


import modules as om # noqa: E402


class OptimaHArtinf(om.OptimaH):
    def init_pre(self, sim):
        super().init_pre(sim)
        s, u = emod_multipliers()
        self.txfactor = self.txfactor.copy()
        self.txfactor[1:] = [s, u]
        return


def make_H(params, ctx):
    """ Optima's natural history and ART biology, with EMOD's infectiousness on ART """
    return dict(diseases=[OptimaHArtinf(host=oc.host_of(ctx))])


oc.make_H = make_H # make_V (and anything else in the base module) builds this H too

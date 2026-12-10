"""
EMOD′ (models/emod/v4/components.py, with the EMOD team's two fixes) with Optima's per-act infectiousness on ART:
the multiplier of each ART arm's ARTMortalityTable (EMOD: 0.04 suppressive, 0.65 non-suppressive) set to Optima's
1 - efftxsupp and 1 - efftxunsupp (0 and 0.5 in Malawi). EMOD's mechanism stays: the 183-day ramp to the multiplier
and full infectiousness once ART fails. Analysis 32. In a config, `models: {'emod_artinf': '<this file>'}`.
"""
import sys
import copy
import importlib.util
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
EMOD = REPO / 'models' / 'emod' / 'v4'
if str(EMOD) not in sys.path:
    sys.path.insert(0, str(EMOD))
_spec = importlib.util.spec_from_file_location('components_emod_artinf', EMOD / 'components.py')
components = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(components)
globals().update({k: v for k, v in vars(components).items() if not k.startswith('_')}) # The slot factories, HOST, SCALE, BURNIN


def optima_multipliers():
    """ {arm: multiplier} from Optima's Malawi inputs """
    sys.path.insert(0, str(REPO / 'models' / 'optima' / 'v4'))
    import optima_prime as opp
    sp = opp.load().simpars
    return dict(suppressive=1 - sp['efftxsupp'], nonsuppressive=1 - sp['efftxunsupp'])


def pars(pid):
    from cascade_host import ARMS
    inp = components.pars(pid)
    inp.events = copy.deepcopy(inp.events)
    mult = optima_multipliers()
    n = 0
    for ev in inp.events:
        ic = ev['Event_Coordinator_Config'].get('Intervention_Config', {})
        act = ic.get('Actual_IndividualIntervention_Config', {})
        if act.get('class') == 'ARTMortalityTable':
            arm, = [a for a, e in ARMS.items() if e in ic['Trigger_Condition_List']]
            act['ART_Multiplier_On_Transmission_Prob_Per_Act'] = mult[arm]
            n += 1
    assert n == 4, n # Two arms × two sexes
    return inp

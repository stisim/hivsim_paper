"""
EMOD′ (models/emod/v4/components.py, with Daniel's two fixes) with EmodS, EmodT and EmodH drawing in turn from one
random stream, as before D15 (`shared_stream` in the parameter set). In a config,
`models: {'emod_shared': 'analyses/27_h_swap/variants/emod_shared_stream.py'}`.
"""
import sys
import importlib.util
from pathlib import Path

EMOD = Path(__file__).resolve().parents[3] / 'models' / 'emod' / 'v4'
if str(EMOD) not in sys.path:
    sys.path.insert(0, str(EMOD))
# EMOD′'s components.py by its path, since another model's file of the same name can already be imported as `components`
_spec = importlib.util.spec_from_file_location('components_emod_base', EMOD / 'components.py')
components = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(components)
globals().update({k: v for k, v in vars(components).items() if not k.startswith('_')}) # The slot factories, HOST, SCALE, BURNIN


def pars(pid):
    inp = components.pars(pid)
    inp.shared_stream = True
    return inp

"""
EMOD′ on the input files as shipped in hivsim_paper PR #1, without Daniel's two fixes (inputs.FIXES `mortality`,
`reenrol`): near-zero background mortality and the ART dropout trap. The model analyses 01-16 ran as EMOD′. In a
config, `models: {'emod_published': 'models/emod/v4/components_published.py'}`.
"""
import importlib.util
from pathlib import Path

# EMOD′'s components.py by its path, since another model's file of the same name can already be imported as `components`
_spec = importlib.util.spec_from_file_location('components_emod_base', Path(__file__).with_name('components.py'))
components = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(components)
globals().update({k: v for k, v in vars(components).items() if not k.startswith('_')}) # The slot factories, HOST, SCALE, BURNIN

FIXES = ()


def pars(pid):
    return components.pars(pid, FIXES)

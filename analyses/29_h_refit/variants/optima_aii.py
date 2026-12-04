"""
Optima′ (models/optima/v4/components.py) with its D's pregnancy record on whatever the C (`PREGNANCY = True`, option
A-ii of docs/pregnancy_options_2026-12-03.md): Optima's own C then draws its PMTCT number per pregnant woman
(`TableCascade(pmtct=True)`), and D's births read it, in place of numpmtct's share in D (A-i, the default). Analysis
29's check that the change of form is within noise.
"""
import sys
import importlib.util
from pathlib import Path

OPT = Path(__file__).resolve().parents[3] / 'models' / 'optima' / 'v4'
sys.path.insert(0, str(OPT))
spec = importlib.util.spec_from_file_location('optima_components_aii', OPT / 'components.py')
oc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(oc)
oc.PREGNANCY = True
globals().update({k: v for k, v in vars(oc).items() if not k.startswith('__')})

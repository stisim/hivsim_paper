"""
No large files in git: every tracked file is under 2 MB (run outputs go in raw_results/, which is ignored; large inputs are
kept out of the repo). The two Optima reference exports are the only exceptions, pending a decision on where to keep them.
"""
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LIMIT = 2_000_000 # bytes
ALLOWED = {
    'models/optima/reference/optima_malawi_ref.obj', # Optima′'s inputs and Optima's calibrated run (6.6 MB, zstd)
    'models/optima/reference/component_refs.obj', # Optima's component references for the acceptance checks (7.1 MB, zstd)
}


def test_no_large_files():
    files = subprocess.run(['git', 'ls-files', '-z'], cwd=REPO, capture_output=True, check=True).stdout.decode().split('\0')
    large = {f: (REPO/f).stat().st_size for f in files if f and (REPO/f).is_file() and (REPO/f).stat().st_size > LIMIT}
    extra = {f: f'{n/1e6:.1f} MB' for f, n in large.items() if f not in ALLOWED}
    assert not extra, f'Tracked files over {LIMIT/1e6:.0f} MB (keep them out of git): {extra}'

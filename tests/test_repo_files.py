"""
No large files in git: every tracked file is under 2 MB (run outputs go in raw_results/, which is ignored; large inputs are
kept out of the repo: Optima's full reference exports are made from the project file, models/optima/reference/export_ref.py).
"""
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LIMIT = 2_000_000 # bytes
ALLOWED = set()


def test_no_large_files():
    files = subprocess.run(['git', 'ls-files', '-z'], cwd=REPO, capture_output=True, check=True).stdout.decode().split('\0')
    large = {f: (REPO/f).stat().st_size for f in files if f and (REPO/f).is_file() and (REPO/f).stat().st_size > LIMIT}
    extra = {f: f'{n/1e6:.1f} MB' for f, n in large.items() if f not in ALLOWED}
    assert not extra, f'Tracked files over {LIMIT/1e6:.0f} MB (keep them out of git): {extra}'

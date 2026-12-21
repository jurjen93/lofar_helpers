import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = sorted(p.relative_to(REPO).as_posix() for p in REPO.rglob('*.py')
                 if not {'.git', '.github', 'tests', 'build'} & set(p.relative_to(REPO).parts)
                 and p.name not in ('__init__.py', 'casa_deconvolve.py'))


@pytest.mark.parametrize('script', SCRIPTS)
def test_help(script, tmp_path):
    optional = {'bdsf', 'joblib', 'numba'}

    result = subprocess.run([sys.executable, '-W', 'ignore', str(REPO / script), '--help'],
                            cwd=tmp_path, capture_output=True, text=True, timeout=300)
    missing = re.search(r"ModuleNotFoundError: No module named '([^'.]+)", result.stderr)
    if result.returncode != 0 and missing and missing.group(1) in optional:
        pytest.skip(f'optional dependency {missing.group(1)} not installed')
    assert result.returncode == 0, result.stderr[-2000:]

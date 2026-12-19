import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from fits_helpers.image_utils.get_rms import get_rms
from conftest import NOISE, write_image

SCRIPT = Path(__file__).parents[1] / 'fits_helpers' / 'image_utils' / 'get_rms.py'


def noise(shape, sigma=NOISE, seed=0):
    return np.random.default_rng(seed).normal(0, sigma, shape).astype(np.float32)


@pytest.mark.parametrize('shape', [(300, 300), (3000, 2000)])
def test_gaussian_noise(shape):
    # small image uses all pixels, large image is sampled on a grid;
    # 3 sigma clipping of pure gaussian noise gives ~0.985 sigma
    assert get_rms(noise(shape)) == pytest.approx(0.985 * NOISE, rel=0.01)


def test_robust_to_sources_and_blanking():
    data = noise((2000, 2000))
    rng = np.random.default_rng(1)
    data[rng.integers(0, 2000, 5000), rng.integers(0, 2000, 5000)] += rng.exponential(100 * NOISE, 5000)
    data[:200] = 0  # blanked
    data[:, -300:] = np.nan
    data[500, 500] = np.inf
    assert get_rms(data) == pytest.approx(0.985 * NOISE, rel=0.02)


def test_degenerate_axes():
    data = noise((1000, 1000))
    assert get_rms(data[None, None]) == get_rms(data)
    assert get_rms(data[None]) == get_rms(data)


def test_sigma():
    data = noise((1000, 1000))
    assert get_rms(data, sigma=5) == pytest.approx(NOISE, rel=0.01)
    assert get_rms(data, sigma=5) > get_rms(data, sigma=3)


@pytest.mark.parametrize('data', [np.zeros((10, 10)), np.full((10, 10), np.nan), np.zeros(0)])
def test_no_valid_pixels(data):
    assert np.isnan(get_rms(data))


def test_returns_float():
    assert isinstance(get_rms(noise((100, 100))), float)


def test_cli(tmp_path):
    files = [write_image(tmp_path / f'im{i}.fits', seed=i) for i in range(2)]
    out = subprocess.run([sys.executable, str(SCRIPT), *map(str, files)],
                         capture_output=True, text=True, check=True).stdout.strip().splitlines()
    assert len(out) == 2
    for line, f in zip(out, files):
        name, value = line.split(': ')
        assert name == str(f)
        assert float(value.split()[0]) == pytest.approx(NOISE * 1e6, rel=0.02)

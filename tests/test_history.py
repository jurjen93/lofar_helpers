import re
from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from fits_helpers.image_utils.history import lofar_helpers_info, history_line
from fits_helpers.image_utils.crop_nan_boundaries import crop_nan_boundaries
from fits_helpers.image_utils.fits_diff import get_fits_diff
from fits_helpers.make_cutouts import MakeImages
from conftest import write_image, assert_header

PYPROJECT = Path(__file__).parents[1] / 'pyproject.toml'
TOOLS = ['make_cutouts', 'cut_fits_with_region', 'crop_nan_boundaries', 'mask_with_region', 'fits_diff']


def test_version_and_author_from_pyproject():
    text = PYPROJECT.read_text()
    version = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M).group(1)
    author = re.search(r'^authors\s*=\s*\[\s*\{\s*name\s*=\s*"([^"]+)"', text, re.M).group(1)
    assert lofar_helpers_info() == (version, author)


@pytest.mark.parametrize('tool', TOOLS)
def test_history_fits_one_card(tool):
    line = history_line(tool)
    version, author = lofar_helpers_info()
    assert tool in line and version in line and author in line
    assert len(line) <= 72


def test_make_cutouts_history(tmp_path, image_4d):
    out = tmp_path / 'out.fits'
    with MakeImages(image_4d) as image:
        image.make_cutout(pos=(500, 400), size=100, pixel=True).make_fits(out)
    assert_header(fits.getheader(image_4d), out, 'make_cutouts', {'NAXIS1', 'NAXIS2', 'CRPIX1', 'CRPIX2'})


def test_crop_nan_boundaries_history(tmp_path, image_4d):
    with fits.open(image_4d, mode='update') as hdul:
        hdul[0].data[..., :50, :] = np.nan
    out = tmp_path / 'out.fits'
    crop_nan_boundaries(image_4d, out)
    assert fits.getdata(out).shape[-2] == 750
    assert_header(fits.getheader(image_4d), out, 'crop_nan_boundaries', {'NAXIS1', 'NAXIS2', 'CRPIX1', 'CRPIX2'})


def test_fits_diff_history(tmp_path):
    a = write_image(tmp_path / 'a.fits', seed=0)
    b = write_image(tmp_path / 'b.fits', seed=1)
    out = tmp_path / 'diff.fits'
    get_fits_diff(a, b, out)
    assert np.allclose(fits.getdata(out), fits.getdata(a) - fits.getdata(b))
    assert_header(fits.getheader(a), out, 'fits_diff')


def test_history_added_again_on_repeated_runs(tmp_path, image_4d):
    first = tmp_path / 'first.fits'
    second = tmp_path / 'second.fits'
    with MakeImages(image_4d) as image:
        image.make_cutout(pos=(500, 400), size=200, pixel=True).make_fits(first)
    with MakeImages(first) as image:
        image.make_cutout(pos=(100, 100), size=50, pixel=True).make_fits(second)
    assert list(fits.getheader(second)['HISTORY']).count(history_line('make_cutouts')) == 2

import subprocess
import sys
from pathlib import Path

import numpy as np
import pyregion
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from fits_helpers.mask_with_region import mask_with_region
from conftest import write_image, assert_header

SCRIPT = Path(__file__).parents[1] / 'fits_helpers' / 'mask_with_region.py'


def sky(fits_file, x, y):
    """
    Sky position (deg) of pixel (x, y), 0-based
    """

    ra, dec = WCS(fits.getheader(fits_file)).celestial.pixel_to_world_values(x, y)
    return float(ra), float(dec)


def write_region(path, text):
    path.write_text(text)
    return path


def reference(fin, region):
    """
    Expected result: full-image pyregion mask, pixels inside set to 0 in all planes
    """

    header = fits.getheader(fin)
    data = np.array(fits.getdata(fin))
    mask = pyregion.open(region).as_imagecoord(header=header).get_mask(shape=data.shape[-2:])
    data[..., mask] = 0
    return data, mask


def check(fin, region, fout):
    expected, mask = reference(fin, region)
    n = mask_with_region(fin, region, fout)
    assert n == mask.sum()
    assert np.array_equal(fits.getdata(fout), expected, equal_nan=True)
    assert_header(fits.getheader(fin), fout, 'mask_with_region')
    return mask


@pytest.mark.parametrize('shape_text', [
    'circle({ra},{dec},60")',
    'box({ra},{dec},90",45",30)',
    'ellipse({ra},{dec},60",30",45)',
    'polygon({ra},{dec},{ra2},{dec},{ra},{dec2})',
])
def test_sky_regions(tmp_path, image_4d, shape_text):
    ra, dec = sky(image_4d, 400.3, 350.7)
    ra2, dec2 = sky(image_4d, 360, 390)
    reg = write_region(tmp_path / 'r.reg', 'fk5\n' + shape_text.format(ra=ra, dec=dec, ra2=ra2, dec2=dec2) + '\n')
    mask = check(image_4d, reg, tmp_path / 'out.fits')
    assert mask.sum() > 100


def test_image_coordinates_and_exclusion(tmp_path, image_4d):
    reg = write_region(tmp_path / 'r.reg', 'image\ncircle(401,351,40.3)\n-circle(401,351,10.3)\n')
    mask = check(image_4d, reg, tmp_path / 'out.fits')
    assert not mask[350, 400]
    assert mask[350, 425]


def test_region_partly_outside(tmp_path, image_4d):
    ra, dec = sky(image_4d, 5, 795)
    reg = write_region(tmp_path / 'r.reg', f'fk5\ncircle({ra},{dec},60")\n')
    check(image_4d, reg, tmp_path / 'out.fits')


def test_region_outside_writes_unchanged(tmp_path, image_4d):
    ra, dec = sky(image_4d, -500, -500)
    reg = write_region(tmp_path / 'r.reg', f'fk5\ncircle({ra},{dec},60")\n')
    out = tmp_path / 'out.fits'
    assert mask_with_region(image_4d, reg, out) == 0
    assert np.array_equal(fits.getdata(out), fits.getdata(image_4d))
    assert_header(fits.getheader(image_4d), out, 'mask_with_region')


@pytest.mark.parametrize('ndim,nfreq', [(2, 1), (3, 1), (3, 3), (4, 4)])
def test_axes_and_cubes(tmp_path, ndim, nfreq):
    fin = write_image(tmp_path / 'in.fits', ndim=ndim, nfreq=nfreq)
    ra, dec = sky(fin, 300, 300)
    reg = write_region(tmp_path / 'r.reg', f'fk5\ncircle({ra},{dec},30")\n')
    check(fin, reg, tmp_path / 'out.fits')


def test_scaled_integer_image(tmp_path):
    header = fits.getheader(write_image(tmp_path / 'tmp.fits', nx=200, ny=200, ndim=2))
    hdu = fits.PrimaryHDU(np.arange(200 * 200, dtype=np.float32).reshape(200, 200) * 0.5 + 10, header=header)
    hdu.scale('int16', bscale=0.5, bzero=10)
    fin = tmp_path / 'scaled.fits'
    hdu.writeto(fin)
    ra, dec = sky(fin, 100, 100)
    reg = write_region(tmp_path / 'r.reg', f'fk5\ncircle({ra},{dec},20")\n')
    out = tmp_path / 'out.fits'
    mask_with_region(fin, reg, out)
    data = fits.getdata(out)
    assert data[100, 100] == 0
    assert data[0, 0] == fits.getdata(fin)[0, 0]
    assert_header(fits.getheader(fin), out, 'mask_with_region')


def test_invalid_region_leaves_no_output(tmp_path, image_4d):
    reg = write_region(tmp_path / 'r.reg', 'fk5\n')
    out = tmp_path / 'out.fits'
    with pytest.raises(ValueError):
        mask_with_region(image_4d, reg, out)
    assert not out.exists()


def test_cli_overwrites_input(tmp_path, image_4d):
    ra, dec = sky(image_4d, 400, 350)
    reg = write_region(tmp_path / 'r.reg', f'fk5\ncircle({ra},{dec},60")\n')
    expected, _ = reference(image_4d, reg)
    input_header = fits.getheader(image_4d)
    subprocess.run([sys.executable, str(SCRIPT), str(image_4d), '--region', str(reg)], check=True,
                   capture_output=True)
    assert np.array_equal(fits.getdata(image_4d), expected)
    assert_header(input_header, image_4d, 'mask_with_region')

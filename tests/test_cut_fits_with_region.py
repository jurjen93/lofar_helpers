import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u

from fits_helpers.cut_fits_with_region import cut_fits_with_region
from conftest import write_image, assert_header

SCRIPT = Path(__file__).parents[1] / 'fits_helpers' / 'cut_fits_with_region.py'
CHANGED_KEYS = {'NAXIS1', 'NAXIS2', 'CRPIX1', 'CRPIX2'}


def sky(fits_file, x, y):
    """
    Sky position (deg) of pixel (x, y), 0-based
    """

    ra, dec = WCS(fits.getheader(fits_file)).celestial.pixel_to_world_values(x, y)
    return float(ra), float(dec)


def write_region(path, text):
    path.write_text(text)
    return path


def assert_header_matches(fin, fout):
    """
    Output header equals input header apart from image size and reference pixel, plus a HISTORY card
    """

    assert_header(fits.getheader(fin), fout, 'cut_fits_with_region', CHANGED_KEYS)


def assert_values_match(fin, fout):
    """
    Every finite output pixel equals the input pixel at the same sky position, in all planes
    """

    src = fits.getdata(fin)
    out = fits.getdata(fout)
    w_in = WCS(fits.getheader(fin)).celestial
    w_out = WCS(fits.getheader(fout)).celestial
    x, y = w_in.world_to_pixel_values(*w_out.pixel_to_world_values(0, 0))
    x0, y0 = int(round(float(x))), int(round(float(y)))
    assert (float(x), float(y)) == pytest.approx((x0, y0), abs=1e-6)  # pixel grids aligned
    ny, nx = out.shape[-2:]
    ref = src[..., y0:y0 + ny, x0:x0 + nx]
    finite = np.isfinite(out)
    assert np.array_equal(out[finite], ref[finite])


def finite_mask(fout):
    data = fits.getdata(fout)
    return np.isfinite(data[(0,) * (data.ndim - 2)])


def test_circle_sky_region(tmp_path, image_4d):
    ra, dec = sky(image_4d, 400.3, 350.7)
    reg = write_region(tmp_path / 'c.reg', f'fk5\ncircle({ra},{dec},60")\n')
    out = tmp_path / 'out.fits'
    cut_fits_with_region(image_4d, reg, out)

    assert_header_matches(image_4d, out)
    assert_values_match(image_4d, out)

    # 60" radius at 1.5"/pixel: 40 pixel radius, cropped to the circle
    mask = finite_mask(out)
    assert mask.shape[0] == pytest.approx(81, abs=1) and mask.shape[1] == pytest.approx(81, abs=1)
    assert mask.mean() == pytest.approx(np.pi / 4, rel=0.03)
    assert mask[0].any() and mask[-1].any() and mask[:, 0].any() and mask[:, -1].any()

    # all kept pixels are inside the circle, pixels outside are NaN
    w = WCS(fits.getheader(out)).celestial
    yy, xx = np.indices(mask.shape)
    sep = SkyCoord(*w.pixel_to_world_values(xx, yy), unit='deg').separation(SkyCoord(ra * u.deg, dec * u.deg))
    assert sep[mask].arcsec.max() <= 60.5
    assert sep[~mask].arcsec.min() >= 59.5


def test_image_coordinate_region(tmp_path, image_4d):
    ra, dec = sky(image_4d, 400, 350)
    # radius of 29.7 pixels (44.55"), so no pixel centre lies exactly on the edge
    sky_reg = write_region(tmp_path / 'sky.reg', f'fk5\ncircle({ra},{dec},44.55")\n')
    # ds9 image coordinates are 1-based
    img_reg = write_region(tmp_path / 'img.reg', 'image\ncircle(401,351,29.7)\n')
    cut_fits_with_region(image_4d, sky_reg, tmp_path / 'sky.fits')
    cut_fits_with_region(image_4d, img_reg, tmp_path / 'img.fits')

    assert_header_matches(image_4d, tmp_path / 'img.fits')
    assert_values_match(image_4d, tmp_path / 'img.fits')
    a, b = finite_mask(tmp_path / 'sky.fits'), finite_mask(tmp_path / 'img.fits')
    assert a.shape == b.shape == (59, 59)
    assert np.array_equal(a, b)


def test_rotated_box_and_polygon(tmp_path, image_4d):
    ra, dec = sky(image_4d, 500, 400)
    ra2, dec2 = sky(image_4d, 600, 450)
    reg = write_region(tmp_path / 'm.reg', f'fk5\nbox({ra},{dec},90",45",30)\n'
                                            f'polygon({ra2},{dec2},{ra2 - 0.01},{dec2},{ra2 - 0.005},{dec2 + 0.01})\n')
    out = tmp_path / 'out.fits'
    cut_fits_with_region(image_4d, reg, out)
    assert_header_matches(image_4d, out)
    assert_values_match(image_4d, out)
    # box area 60x30 pixels, polygon is extra: more than the box, much less than the bounding box
    mask = finite_mask(out)
    assert 60 * 30 * 0.95 < mask.sum() < mask.size * 0.6


def test_exclusion_region(tmp_path, image_4d):
    ra, dec = sky(image_4d, 400, 350)
    reg = write_region(tmp_path / 'e.reg', f'fk5\ncircle({ra},{dec},60")\n-circle({ra},{dec},15")\n')
    out = tmp_path / 'out.fits'
    cut_fits_with_region(image_4d, reg, out)
    mask = finite_mask(out)
    cy, cx = np.array(mask.shape) // 2
    assert not mask[cy - 5:cy + 5, cx - 5:cx + 5].any()
    assert mask.mean() == pytest.approx(np.pi / 4 * (1 - (15 / 60) ** 2), rel=0.05)


def test_region_partly_outside_image(tmp_path, image_4d):
    ra, dec = sky(image_4d, 10, 15)
    # radius of 39.8 pixels: rows 0..54, columns 0..49
    reg = write_region(tmp_path / 'edge.reg', f'fk5\ncircle({ra},{dec},59.7")\n')
    out = tmp_path / 'out.fits'
    cut_fits_with_region(image_4d, reg, out)
    assert_header_matches(image_4d, out)
    assert_values_match(image_4d, out)
    mask = finite_mask(out)
    # cropped at the image edge: no empty rows or columns
    assert mask.any(axis=1).all() and mask.any(axis=0).all()
    assert mask.shape == (55, 50)


def test_region_outside_image(tmp_path, image_4d):
    ra, dec = sky(image_4d, -500, -500)
    reg = write_region(tmp_path / 'out.reg', f'fk5\ncircle({ra},{dec},60")\n')
    with pytest.raises(ValueError, match='does not overlap'):
        cut_fits_with_region(image_4d, reg, tmp_path / 'out.fits')


@pytest.mark.parametrize('ndim,nfreq', [(2, 1), (3, 1), (3, 3), (4, 4)])
def test_axes_and_cubes(tmp_path, ndim, nfreq):
    fin = write_image(tmp_path / 'in.fits', ndim=ndim, nfreq=nfreq)
    ra, dec = sky(fin, 300, 300)
    reg = write_region(tmp_path / 'c.reg', f'fk5\ncircle({ra},{dec},30")\n')
    out = tmp_path / 'out.fits'
    cut_fits_with_region(fin, reg, out)

    assert_header_matches(fin, out)
    assert_values_match(fin, out)
    data = fits.getdata(out)
    assert data.shape[:-2] == fits.getdata(fin).shape[:-2]
    # same mask in every plane, and plane i is (i + 1) x plane 0
    planes = data.reshape(-1, *data.shape[-2:])
    for i, plane in enumerate(planes):
        assert np.array_equal(np.isfinite(plane), np.isfinite(planes[0]))
        assert np.allclose(plane[np.isfinite(plane)], (i + 1) * planes[0][np.isfinite(plane)])


def test_zero_pixels_inside_region_kept(tmp_path):
    fin = write_image(tmp_path / 'in.fits')
    with fits.open(fin, mode='update') as hdul:
        hdul[0].data[0, 0, 340:360, 390:410] = 0
    ra, dec = sky(fin, 400, 350)
    reg = write_region(tmp_path / 'c.reg', f'fk5\ncircle({ra},{dec},60")\n')
    out = tmp_path / 'out.fits'
    cut_fits_with_region(fin, reg, out)
    data = fits.getdata(out)[0, 0]
    cy, cx = np.array(data.shape) // 2
    assert (data[cy - 5:cy + 5, cx - 5:cx + 5] == 0).all()


def test_cli_overwrites_input(tmp_path, image_4d):
    ra, dec = sky(image_4d, 400, 350)
    reg = write_region(tmp_path / 'c.reg', f'fk5\ncircle({ra},{dec},60")\n')
    reference = tmp_path / 'reference.fits'
    cut_fits_with_region(image_4d, reg, reference)

    input_header = fits.getheader(image_4d)
    subprocess.run([sys.executable, str(SCRIPT), str(image_4d), '--region', str(reg)], check=True,
                   capture_output=True)
    assert np.array_equal(fits.getdata(image_4d), fits.getdata(reference), equal_nan=True)
    assert_header(input_header, image_4d, 'cut_fits_with_region', CHANGED_KEYS)
    assert fits.getheader(image_4d) == fits.getheader(reference)

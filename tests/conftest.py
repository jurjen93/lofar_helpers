import numpy as np
import pytest
from astropy.io import fits

from fits_helpers.image_utils.history import history_line

RA0, DEC0 = 270.0, 66.0
PIXSCALE = 1.5 / 3600  # degrees per pixel
NOISE = 1e-4


def lofar_header(nx=1000, ny=800, nfreq=1, ndim=4):
    """
    WSClean-like LOFAR image header (SIN projection, FREQ and STOKES axes, identity BSCALE/BZERO)
    """

    shape = {2: (ny, nx), 3: (nfreq, ny, nx), 4: (1, nfreq, ny, nx)}[ndim]
    header = fits.PrimaryHDU(np.zeros(shape, dtype=np.float32)).header
    header['EXTEND'] = True
    header['BSCALE'] = 1.0
    header['BZERO'] = 0.0
    header['BUNIT'] = 'JY/BEAM'
    header['BMAJ'] = 6 / 3600
    header['BMIN'] = 5 / 3600
    header['BPA'] = 30.0
    header['EQUINOX'] = 2000.0
    header['BTYPE'] = 'Intensity'
    header['TELESCOP'] = 'LOFAR'
    header['CTYPE1'] = 'RA---SIN'
    header['CRPIX1'] = nx / 2 + 1
    header['CRVAL1'] = RA0
    header['CDELT1'] = -PIXSCALE
    header['CUNIT1'] = 'deg'
    header['CTYPE2'] = 'DEC--SIN'
    header['CRPIX2'] = ny / 2 + 1
    header['CRVAL2'] = DEC0
    header['CDELT2'] = PIXSCALE
    header['CUNIT2'] = 'deg'
    if ndim >= 3:
        header['CTYPE3'] = 'FREQ'
        header['CRPIX3'] = 1.0
        header['CRVAL3'] = 1.44e8
        header['CDELT3'] = 1e6
        header['CUNIT3'] = 'Hz'
    if ndim == 4:
        header['CTYPE4'] = 'STOKES'
        header['CRPIX4'] = 1.0
        header['CRVAL4'] = 1.0
        header['CDELT4'] = 1.0
        header['CUNIT4'] = ''
    header['SPECSYS'] = 'TOPOCENT'
    header['HISTORY'] = 'wsclean -size 1000 800 -scale 1.5asec'
    return header


def write_image(path, nx=1000, ny=800, nfreq=1, ndim=4, seed=0):
    """
    Write a noise image (rms NOISE) with a LOFAR header; plane i is scaled by (i + 1)
    """

    header = lofar_header(nx, ny, nfreq, ndim)
    rng = np.random.default_rng(seed)
    plane = rng.normal(0, NOISE, (ny, nx)).astype(np.float32)
    data = np.stack([plane * (i + 1) for i in range(nfreq)])
    data = data.reshape({2: (ny, nx), 3: (nfreq, ny, nx), 4: (1, nfreq, ny, nx)}[ndim])
    hdu = fits.PrimaryHDU(data, header=header)
    # keep EXTEND/BSCALE/BZERO in the file, as WSClean writes them
    for idx, card in enumerate(header.cards):
        if card.keyword in ('EXTEND', 'BSCALE', 'BZERO') and card.keyword not in hdu.header:
            hdu.header.insert(idx, card)
    hdu.writeto(path, overwrite=True)
    return path


def assert_header(input_header, fout, tool, changed_keys=()):
    """
    Output header is the input header (cards, values, comments, order), apart from changed_keys,
    plus one HISTORY card about the lofar_helpers tool; NAXISn describes the written data

    :param input_header: header of the input file (read before running the tool)
    :param fout: output fits file
    :param tool: name of the lofar_helpers tool
    :param changed_keys: keys whose value may differ
    """

    # do not scale the data, astropy would then change BITPIX/BSCALE/BZERO of the header in memory
    with fits.open(fout, do_not_scale_image_data=True) as hdul:
        out_header = hdul[0].header.copy()
        data = hdul[0].data
        hdul.verify('exception')
    card = lambda c: (c.keyword, None if c.keyword in changed_keys else c.value, c.comment)
    expected = [card(c) for c in input_header.cards]
    got = [card(c) for c in out_header.cards]
    new = ('HISTORY', history_line(tool), '')
    assert got.count(new) == expected.count(new) + 1
    # the new card is placed after the existing HISTORY cards
    idx = len(got) - 1 - got[::-1].index(new)
    assert got[:idx] + got[idx + 1:] == expected
    assert all(k != 'HISTORY' for k, _, _ in got[idx + 1:])
    assert out_header['NAXIS'] == data.ndim
    assert [out_header[f'NAXIS{i + 1}'] for i in range(data.ndim)] == list(data.shape[::-1])


@pytest.fixture
def image_4d(tmp_path):
    return write_image(tmp_path / 'image_4d.fits')

import numpy as np
import pytest
from astropy.io import fits
import tables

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


SOURCE_DTYPE = [('name', 'S128'), ('dir', '<f4', (2,))]
SOURCES = np.array([(b'Dir00', [0.10, 1.00]), (b'Dir01', [0.20, 1.05]), (b'Dir02', [6.25, 1.10])], dtype=SOURCE_DTYPE)


def axis_values(axis, n, dir_order=None):
    """
    Realistic h5parm axis values: times in s, frequencies in Hz, antenna and polarization names
    """

    if axis == 'dir':
        return np.array(dir_order, dtype='S128')
    if axis == 'time':
        return 4.9e9 + 10. * np.arange(n)
    if axis == 'freq':
        return 120e6 + 2e6 * np.arange(n)
    if axis == 'ant':
        return np.array([f'ANT{i:02d}' for i in range(n)], dtype='S16')
    if axis == 'pol':
        return np.array({1: ['I'], 2: ['XX', 'YY'], 4: ['XX', 'XY', 'YX', 'YY']}[n], dtype='S2')
    return np.arange(n, dtype=float)


def add_soltab(h5, ss, name, axes, shape, dtype, dir_order=None, filters=None):
    """
    Add a soltab whose values encode the direction (val = direction number, weight = 100 + direction number)
    """

    st = h5.create_group(ss, name, title=name.rstrip('0123456789'))
    for ax, n in zip(axes, shape):
        h5.create_array(st, ax, axis_values(ax, n, dir_order))
    for kind, offset in (('val', 0), ('weight', 100)):
        if 'dir' in axes:
            dir_axis = axes.index('dir')
            dir_values = np.array([int(d[-2:]) for d in dir_order], dtype=float) + offset
            data = np.broadcast_to(np.expand_dims(dir_values, [i for i in range(len(axes)) if i != dir_axis]), shape)
        else:
            data = np.full(shape, offset, dtype=float)
        data = np.ascontiguousarray(data, dtype=dtype)
        if filters:
            arr = h5.create_carray(st, kind, obj=data, filters=filters)
        else:
            arr = h5.create_array(st, kind, obj=data)
        arr.attrs['AXES'] = ','.join(axes).encode()


@pytest.fixture
def multidir_h5(tmp_path):
    path = tmp_path / 'multidir.h5'
    with tables.open_file(path, 'w') as h5:
        for ssname in ('sol000', 'sol001'):
            ss = h5.create_group('/', ssname, title='solset')
            ss._v_attrs['h5parm_version'] = '1.0'
            h5.create_table(ss, 'source', SOURCES, title='Source names and directions')
            h5.create_table(ss, 'antenna', np.array([(b'CS001', [1., 2., 3.])], dtype=[('name', 'S16'), ('position', '<f4', (3,))]))
        # dir axis order differs from the source table order
        add_soltab(h5, h5.root.sol000, 'phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (4, 3, 1, 3, 2), np.float64, ['Dir02', 'Dir00', 'Dir01'])
        add_soltab(h5, h5.root.sol000, 'amplitude000', ['dir', 'time', 'ant', 'freq'], (3, 4, 1, 3), np.float16, ['Dir01', 'Dir02', 'Dir00'],
                   filters=tables.Filters(complevel=5, complib='zlib'))
        add_soltab(h5, h5.root.sol001, 'tec000', ['ant', 'time', 'dir'], (1, 4, 3), np.float32, ['Dir00', 'Dir01', 'Dir02'])
    return path

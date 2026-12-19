from astropy.io import fits

try:
    from write_fits import write_fits
except ImportError:
    from .write_fits import write_fits


def get_fits_diff(fits_file_1, fits_file_2, out_name='diff.fits'):
    """
    Get subtracted difference between two equally sized fits files
    """

    with fits.open(fits_file_1) as f1, fits.open(fits_file_2) as f2:
        header = f1[0].header.copy()
        diff = f1[0].data - f2[0].data

    write_fits(diff, header, out_name, 'fits_diff')

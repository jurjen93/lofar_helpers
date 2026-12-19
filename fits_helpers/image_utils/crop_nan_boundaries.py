from argparse import ArgumentParser

import numpy as np
from astropy.io import fits

try:
    from write_fits import write_fits
except ImportError:
    from .write_fits import write_fits

__author__ = "Jurjen de Jong"


def get_crop_box(image_data):
    """
    Bounding box of the finite (non-NaN/inf) pixels in the last two axes

    :param image_data: image data array (2D or more, extra axes are combined)
    :return: (ymin, ymax, xmin, xmax), inclusive, or None if no finite pixels
    """

    finite = np.isfinite(image_data)
    if finite.ndim > 2:
        finite = finite.any(axis=tuple(range(finite.ndim - 2)))
    rows = np.flatnonzero(finite.any(axis=1))
    if rows.size == 0:
        return None
    cols = np.flatnonzero(finite[rows[0]:rows[-1] + 1].any(axis=0))
    return rows[0], rows[-1], cols[0], cols[-1]


def crop_nan_boundaries(fits_in, fits_out):
    """
    Crop NaN boundaries

    :param fits_in: input fits file
    :param fits_out: output fits file (can be the same as fits_in)
    """

    with fits.open(fits_in, memmap=True) as hdul:
        header = hdul[0].header.copy()
        data = hdul[0].data
        if data is None or data.ndim < 2:
            raise ValueError(f'{fits_in} has no image in the primary HDU')

        box = get_crop_box(data)
        if box is None:
            raise ValueError(f'{fits_in} contains only NaN values')
        ymin, ymax, xmin, xmax = box

        print(f"Original shape {data.shape}")
        cropped = np.array(data[..., ymin:ymax + 1, xmin:xmax + 1])

    header['NAXIS1'] = cropped.shape[-1]
    header['NAXIS2'] = cropped.shape[-2]
    header['CRPIX1'] -= xmin
    header['CRPIX2'] -= ymin

    print(f"New shape {cropped.shape} (x: {xmin}-{xmax}, y: {ymin}-{ymax})")

    write_fits(cropped, header, fits_out, 'crop_nan_boundaries')


def parse_args():
    """
    Command line argument parser
    :return: parsed arguments
    """
    parser = ArgumentParser(description='Crop fits file with nan boundaries')
    parser.add_argument('fits_in', help='fits input file', type=str)
    parser.add_argument('--output_name', help='fits output file (default: overwrite input)', type=str)
    return parser.parse_args()


def main():
    """ Main function"""
    args = parse_args()
    outname = args.fits_in if args.output_name is None else args.output_name
    crop_nan_boundaries(args.fits_in, outname)


if __name__ == '__main__':
    main()

import shutil
from argparse import ArgumentParser
from math import ceil, floor
from pathlib import Path

from astropy.io import fits

try:
    from image_utils.region_utils import region_shapes, region_bbox, region_mask
    from image_utils.history import add_history
except ImportError:
    from .image_utils.region_utils import region_shapes, region_bbox, region_mask
    from .image_utils.history import add_history

__author__ = "Jurjen de Jong"


def mask_with_region(fits_input, region, fits_output):
    """
    Mask fits file with a ds9 region file: set pixels inside the region to 0, in all planes.
    The output is a copy of the input in which only the pixels inside the region change.

    :param fits_input: input fits file
    :param region: ds9 region file
    :param fits_output: output fits file (can be the same as fits_input)
    :return: number of masked pixels per plane
    """

    # parse the region before writing anything
    shapes = region_shapes(region, fits.getheader(fits_input))
    x0, x1, y0, y1 = region_bbox(shapes)

    if Path(fits_output).resolve() != Path(fits_input).resolve():
        shutil.copyfile(fits_input, fits_output)

    with fits.open(fits_output, mode='update', memmap=True, do_not_scale_image_data=True) as hdul:
        header = hdul[0].header
        data = hdul[0].data
        if data is None or data.ndim < 2:
            raise ValueError(f'{fits_input} has no image in the primary HDU')

        # evaluate the region only within its bounding box, clipped to the image
        ny, nx = data.shape[-2:]
        xmin, xmax = max(floor(x0), 0), min(ceil(x1) + 1, nx)
        ymin, ymax = max(floor(y0), 0), min(ceil(y1) + 1, ny)

        n_masked = 0
        if xmin < xmax and ymin < ymax:
            mask = region_mask(shapes, (ymax - ymin, xmax - xmin), xmin, ymin)
            # stored value that corresponds to 0 (data are not scaled on read)
            zero = -header.get('BZERO', 0) / header.get('BSCALE', 1)
            data[..., ymin:ymax, xmin:xmax][..., mask] = zero
            n_masked = int(mask.sum())

        add_history(header, 'mask_with_region')

    if n_masked == 0:
        print(f'WARNING: region {region} does not overlap with {fits_input}, nothing masked')
    print(f'Wrote {fits_output} with {n_masked} masked pixels')
    return n_masked


def parse_args():
    """
    Command line argument parser
    :return: parsed arguments
    """
    parser = ArgumentParser(description='Mask fits file with region file')
    parser.add_argument('fits_input', help='fits input file', type=str)
    parser.add_argument('--output_name', help='fits output file (default: overwrite input)', type=str)
    parser.add_argument('--region', help='region file', required=True, type=str)
    return parser.parse_args()


def main():
    """ Main function"""
    args = parse_args()
    outputfits = args.fits_input if args.output_name is None else args.output_name
    mask_with_region(args.fits_input, args.region, outputfits)


if __name__ == '__main__':
    main()

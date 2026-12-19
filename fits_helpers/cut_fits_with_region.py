from argparse import ArgumentParser

from astropy.nddata import NoOverlapError

try:
    from make_cutouts import MakeImages
    from image_utils.crop_nan_boundaries import get_crop_box
except ImportError:
    from .make_cutouts import MakeImages
    from .image_utils.crop_nan_boundaries import get_crop_box

__author__ = "Jurjen de Jong"


def cut_fits_with_region(fits_input, region, fits_output):
    """
    Cut fits file with a ds9 region file: blank (NaN) pixels outside the region and crop to the region

    :param fits_input: input fits file
    :param region: ds9 region file
    :param fits_output: output fits file (can be the same as fits_input)
    """

    with MakeImages(fits_input) as image:
        try:
            image.make_cutout(region=region)
        except NoOverlapError:
            raise ValueError(f'Region {region} does not overlap with {fits_input}') from None

    box = get_crop_box(image.data)
    if box is None:
        raise ValueError(f'Region {region} does not overlap with {fits_input}')
    ymin, ymax, xmin, xmax = box

    image.crop(ymin, ymax, xmin, xmax).make_fits(fits_output, tool='cut_fits_with_region')

    print(f"Wrote {fits_output} with shape {image.data.shape}")


def parse_args():
    """
    Command line argument parser
    :return: parsed arguments
    """
    parser = ArgumentParser(description='Cut fits file with region file')
    parser.add_argument('fits_input', help='fits input file', type=str)
    parser.add_argument('--output_name', help='fits output file (default: overwrite input)', type=str)
    parser.add_argument('--region', help='region file', required=True, type=str)
    return parser.parse_args()


def main():
    """ Main function"""
    args = parse_args()
    outputfits = args.fits_input if args.output_name is None else args.output_name
    cut_fits_with_region(args.fits_input, args.region, outputfits)


if __name__ == '__main__':
    main()

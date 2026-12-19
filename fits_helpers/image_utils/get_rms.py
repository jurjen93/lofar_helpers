from argparse import ArgumentParser

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clipped_stats

__author__ = "Jurjen de Jong"


def get_rms(image_data, sigma=3.0):
    """
    Sigma-clipped noise estimate with astropy, iterated until convergence (max 20 iterations).
    :param image_data: image data array
    :param sigma: clipping threshold in units of standard deviation
    :return: rms (noise measure)
    """

    data = np.asarray(image_data)
    if data.ndim >= 2:
        step = max(1, round(np.sqrt(data.shape[-2] * data.shape[-1] / 500_000)))
        data = data[..., ::step, ::step]
    data = data.ravel()
    # drop blanked (zero) and NaN/inf pixels
    data = data[np.isfinite(data) & (data != 0)]
    if data.size == 0:
        return np.nan

    rms = sigma_clipped_stats(data[None, :], sigma=sigma, maxiters=20, axis=1)[2][0]
    return float(rms)


def parse_args():
    """
    Command line argument parser
    :return: parsed arguments
    """
    parser = ArgumentParser(description='Get image noise (rms) of fits files')
    parser.add_argument('fits_input', nargs='+', help='fits input file(s)', type=str)
    parser.add_argument('--sigma', default=3.0, help='sigma clipping threshold', type=float)
    return parser.parse_args()


def main():
    """ Main function"""
    args = parse_args()

    for fits_file in args.fits_input:
        with fits.open(fits_file, memmap=True) as hdul:
            rms = get_rms(hdul[0].data, sigma=args.sigma)
        print(f'{fits_file}: {rms * 1e6:.4f} microJy/beam')


if __name__ == '__main__':
    main()

import warnings
from argparse import ArgumentParser
from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS, FITSFixedWarning
from matplotlib.colors import LogNorm, SymLogNorm, PowerNorm
from matplotlib.ticker import MaxNLocator

try:
    from image_utils.get_rms import get_rms
    from image_utils.write_fits import write_fits
    from image_utils.region_utils import region_shapes, region_bbox, region_mask
except ImportError:
    from .image_utils.get_rms import get_rms
    from .image_utils.write_fits import write_fits
    from .image_utils.region_utils import region_shapes, region_bbox, region_mask

__author__ = "Jurjen de Jong"
__all__ = ["MakeImages"]

warnings.filterwarnings("ignore", category=FITSFixedWarning)

NORMS = ['LogNorm', 'SymLogNorm', 'SquareRootNorm', 'SquareNorm', 'Linear']


class MakeImages:
    def __init__(self, fits_file=None):
        """
        Make LOFAR images and cutouts
        ------------------------------------------------------------
        :param fits_file: Fits file name and path (can also put url)
        """

        self.fits_file = fits_file
        self.hdul = fits.open(fits_file, memmap=True)
        self.header = self.hdul[0].header.copy()
        data = self.hdul[0].data
        if data is None or data.ndim < 2:
            raise ValueError(f'{fits_file} has no 2D image in the primary HDU')
        # full data (all Stokes/frequency planes) and the first plane for imaging/rms, as memmap views
        self.data = data
        self.image_data = data[(0,) * (data.ndim - 2)]
        self.wcs = WCS(self.header).celestial

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        self.hdul.close()

    def _to_pixel(self, ra: float = None, dec: float = None):
        """
        To pixel position from RA and DEC in degrees
        ------------------------------------------------------------
        :param ra: Right ascension (degrees)
        :param dec: Declination (degrees)
        :return: Pixel of position (x, y)
        """

        position = SkyCoord(ra * u.deg, dec * u.deg, frame=self.wcs.wcs.radesys.lower() or 'icrs')
        return np.array(position.to_pixel(self.wcs))

    def make_cutout(self, pos: tuple = None, size: tuple = (1000, 1000), region: str = None,
                    pixel: bool = False):
        """
        Make cutout from your image.
        ------------------------------------------------------------
        :param pos: position (RA, DEC) in degrees, or (x, y) in pixels when pixel=True
        :param size: size of the cutout in pixels (ny, nx), or a single integer for a square
        :param region: ds9 region file; cut the bounding box of all shapes and blank (NaN) pixels outside
        :param pixel: interpret pos as pixel coordinates
        """

        if region is not None:
            shapes = region_shapes(region, self.header)
            x0, x1, y0, y1 = region_bbox(shapes)
            pos = ((x0 + x1) / 2, (y0 + y1) / 2)
            size = (int(np.ceil(y1 - y0)) + 2, int(np.ceil(x1 - x0)) + 2)
        elif pos is None:
            raise ValueError('Give a position or a region file')
        elif not pixel:
            pos = self._to_pixel(*pos)

        # Cutout2D on the first plane gives the slices and wcs, which are applied to all planes
        cutout = Cutout2D(data=self.image_data, position=pos, size=size, wcs=self.wcs,
                          mode='partial', fill_value=np.nan, copy=False)
        dtype = np.float32 if self.data.dtype.itemsize <= 4 else np.float64
        data = np.full(self.data.shape[:-2] + cutout.shape, np.nan, dtype=dtype)
        data[(..., *cutout.slices_cutout)] = self.data[(..., *cutout.slices_original)]

        # offset of the cutout pixel grid relative to the original image
        shift = cutout.wcs.wcs.crpix - self.wcs.wcs.crpix

        if region is not None:
            # evaluate the region (in original pixel coordinates) on the cutout pixels only
            data[..., ~region_mask(shapes, cutout.shape, -shift[0], -shift[1])] = np.nan

        # keep the original header, only shift the reference pixel
        self.header['CRPIX1'] += shift[0]
        self.header['CRPIX2'] += shift[1]
        self._set_data(data)
        return self

    def crop(self, ymin: int, ymax: int, xmin: int, xmax: int):
        """
        Crop all planes to a pixel box (inclusive)
        ------------------------------------------------------------
        :param ymin: first row
        :param ymax: last row
        :param xmin: first column
        :param xmax: last column
        """

        self.header['CRPIX1'] -= xmin
        self.header['CRPIX2'] -= ymin
        self._set_data(self.data[..., ymin:ymax + 1, xmin:xmax + 1])
        self.wcs = WCS(self.header).celestial
        return self

    def _set_data(self, data):
        """
        Set new (cutout) data and update the image size in the header and wcs
        """

        self.data = data
        self.image_data = data[(0,) * (data.ndim - 2)]
        self.header['NAXIS1'] = data.shape[-1]
        self.header['NAXIS2'] = data.shape[-2]
        self.header.pop('BLANK', None)
        self.wcs = WCS(self.header).celestial

    def make_fits(self, filename: str = None, tool: str = 'make_cutouts'):
        """
        Write current (cutout) image to a fits file
        ------------------------------------------------------------
        :param filename: name of output fits image
        :param tool: name of the lofar_helpers tool, for the HISTORY card
        """

        write_fits(self.data, self.header, filename, tool)
        return self

    def imaging(self, image_name: str = None, dpi: int = 150, cmap: str = "CMRmap",
                norm: str = 'SquareRootNorm', vmin: float = None, vmax: float = None,
                cbar: bool = True):
        """
        Imaging of your data.
        ------------------------------------------------------------
        :param image_name: name of your output image (shows interactively if None)
        :param dpi: dots per inch
        :param cmap: cmap of your image
        :param norm: imaging norm [LogNorm, SymLogNorm, SquareRootNorm, SquareNorm, Linear]
        :param vmin: vmin image (default: image rms)
        :param vmax: vmax image (default: 20 * vmin)
        :param cbar: colorbar
        """

        if norm not in NORMS:
            raise ValueError(f'Choose norm from {NORMS}')

        if vmin is None:
            vmin = get_rms(self.image_data)
            print(f'Noise : {vmin * 1e6:.4f} microJy/beam')
        if vmax is None:
            vmax = 20 * vmin

        figsize = 12
        ny, nx = self.image_data.shape

        # block-average large images to ~2x the output resolution before plotting
        data, wcs = self.image_data, self.wcs
        factor = int(max(ny, nx) // (2 * figsize * dpi))
        if factor > 1:
            ny_b, nx_b = ny // factor, nx // factor
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                data = np.nanmean(np.asarray(data[:ny_b * factor, :nx_b * factor])
                                  .reshape(ny_b, factor, nx_b, factor), axis=(1, 3))
            wcs = self.wcs[::factor, ::factor]

        norms = {
            'LogNorm': LogNorm(vmin=vmin, vmax=vmax),
            'SymLogNorm': SymLogNorm(vmin=-vmin, vmax=vmax, linthresh=vmin),
            'SquareRootNorm': PowerNorm(gamma=1 / 2, vmin=vmin, vmax=vmax),
            'SquareNorm': PowerNorm(gamma=2, vmin=vmin, vmax=vmax),
            'Linear': None,
        }
        kwargs = {'vmin': vmin, 'vmax': vmax} if norm == 'Linear' else {'norm': norms[norm]}

        fig = plt.figure(figsize=(figsize, figsize * ny / nx + (1.5 if cbar else 0)))
        ax = fig.add_subplot(projection=wcs)
        im = ax.imshow(data, origin='lower', cmap=cmap, interpolation='nearest', **kwargs)

        ax.set_ylabel('Declination', size=16)
        ax.set_xlabel('Right ascension', size=16)
        ax.tick_params(labelsize=16)
        ax.grid(False)

        if cbar:
            cb = fig.colorbar(im, orientation='horizontal')
            cb.set_label(f"Surface brightness [{self.header.get('BUNIT', 'Jy/beam')}]", size=16)
            cb.ax.tick_params(labelsize=16)
            cb.ax.xaxis.set_major_locator(MaxNLocator(5))

        if image_name is None:
            plt.show()
        else:
            fig.savefig(image_name, bbox_inches='tight', dpi=dpi)
        plt.close(fig)

        return self


def parse_args():
    """
    Command line argument parser
    :return: parsed arguments
    """
    parser = ArgumentParser(description='Make cutouts and images from fits files')
    parser.add_argument('fits_input', help='fits input file', type=str)
    pos = parser.add_mutually_exclusive_group()
    pos.add_argument('--radec', nargs=2, type=float, metavar=('RA', 'DEC'), help='cutout centre in degrees')
    pos.add_argument('--pixel', nargs=2, type=float, metavar=('X', 'Y'), help='cutout centre in pixels')
    pos.add_argument('--region', type=str, help='ds9 region file to cut out')
    parser.add_argument('--size', nargs='+', type=int, default=[1000], help='cutout size in pixels (N or NY NX)')
    parser.add_argument('--output_fits', type=str, help='output fits file')
    parser.add_argument('--output_image', type=str, help='output image (png, pdf, ...)')
    parser.add_argument('--norm', type=str, default='SquareRootNorm', choices=NORMS, help='image norm')
    parser.add_argument('--cmap', type=str, default='CMRmap', help='colormap')
    parser.add_argument('--vmin', type=float, help='image vmin (default: rms)')
    parser.add_argument('--vmax', type=float, help='image vmax (default: 20 x vmin)')
    parser.add_argument('--dpi', type=int, default=150, help='image dpi')
    parser.add_argument('--no_cbar', action='store_true', help='no colorbar')
    return parser.parse_args()


def main():
    """ Main function"""
    args = parse_args()

    if len(args.size) > 2:
        raise SystemExit('--size takes one or two values')
    size = args.size[0] if len(args.size) == 1 else tuple(args.size)

    do_cutout = args.radec is not None or args.pixel is not None or args.region is not None
    output_fits = args.output_fits
    if output_fits is None and args.output_image is None:
        if not do_cutout:
            raise SystemExit('Nothing to do: give a cutout position/region or an --output_image')
        output_fits = str(Path(args.fits_input).name).replace('.fits', '') + '_cutout.fits'

    with MakeImages(args.fits_input) as image:
        if args.region is not None:
            image.make_cutout(region=args.region)
        elif args.radec is not None:
            image.make_cutout(pos=args.radec, size=size)
        elif args.pixel is not None:
            image.make_cutout(pos=args.pixel, size=size, pixel=True)

        if output_fits is not None:
            image.make_fits(output_fits)
            print(f'Wrote {output_fits}')
        if args.output_image is not None:
            image.imaging(image_name=args.output_image, dpi=args.dpi, cmap=args.cmap, norm=args.norm,
                          vmin=args.vmin, vmax=args.vmax, cbar=not args.no_cbar)
            print(f'Wrote {args.output_image}')


if __name__ == '__main__':
    main()

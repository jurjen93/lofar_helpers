import numpy as np
from astropy.io import fits

try:
    from history import add_history
except ImportError:
    from .history import add_history

__author__ = "Jurjen de Jong"


def write_fits(data, header, filename, tool):
    """
    Write image data with a header, keeping the header cards and their order as in the input
    (astropy drops EXTEND and identity BSCALE/BZERO, as written by e.g. WSClean),
    and add a HISTORY card about the lofar_helpers tool

    :param data: image data (physical values)
    :param header: header of the input image, with updated NAXISn and CRPIXn
    :param filename: output fits file
    :param tool: name of the lofar_helpers tool, for the HISTORY card
    """

    hdu = fits.PrimaryHDU(data=np.asarray(data), header=header)

    restore = {'EXTEND': True}
    if header.get('BSCALE', 1) == 1 and header.get('BZERO', 0) == 0:
        restore.update({'BSCALE': True, 'BZERO': True})

    # re-insert dropped cards at their original position, in original order
    for idx, card in enumerate(header.cards):
        if restore.get(card.keyword) and card.keyword not in hdu.header:
            hdu.header.insert(idx, card)

    # astropy rewrites the comments of the mandatory cards, keep the original ones
    for key in ('SIMPLE', 'BITPIX', 'NAXIS', *(f'NAXIS{i}' for i in range(1, hdu.header['NAXIS'] + 1))):
        if key in header and key in hdu.header:
            hdu.header.comments[key] = header.comments[key]

    add_history(hdu.header, tool)
    hdu.writeto(filename, overwrite=True, output_verify='silentfix')

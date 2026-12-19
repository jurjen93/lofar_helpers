import numpy as np
import pyregion

__author__ = "Jurjen de Jong"


def region_shapes(region, header):
    """
    Shapes of a ds9 region file in pixel coordinates of the image described by header

    :param region: ds9 region file
    :param header: fits header of the image (sky, image and physical coordinates are supported)
    :return: pyregion ShapeList
    """

    shapes = pyregion.open(region).as_imagecoord(header=header)
    if len(shapes) == 0:
        raise ValueError(f'No shapes found in {region}')
    return shapes


def region_bbox(shapes):
    """
    Pixel bounding box of all region shapes (0-based)

    :param shapes: pyregion ShapeList in image coordinates
    :return: x0, x1, y0, y1
    """

    patches, _ = shapes.get_mpl_patches_texts()
    extents = [p.get_path().transformed(p.get_patch_transform()).get_extents() for p in patches]
    x0 = min(e.x0 for e in extents)
    x1 = max(e.x1 for e in extents)
    y0 = min(e.y0 for e in extents)
    y1 = max(e.y1 for e in extents)
    return x0, x1, y0, y1


def region_mask(shapes, shape, x_offset=0, y_offset=0):
    """
    Boolean mask of the region on a pixel grid, evaluated only on that grid

    :param shapes: pyregion ShapeList in image coordinates
    :param shape: (ny, nx) of the grid
    :param x_offset: x pixel of the grid's first column in the image the shapes refer to
    :param y_offset: y pixel of the grid's first row in the image the shapes refer to
    :return: boolean mask, True inside the region
    """

    y, x = np.indices(shape)
    return shapes.get_filter().inside(x + x_offset, y + y_offset)

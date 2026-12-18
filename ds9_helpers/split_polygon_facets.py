"""
Split a ds9 region file with multiple polygons into separate polygon region files.
The script also returns a polygon_info.csv containing the center of the polygon and the calibrator source direction with a polygon area
and an estimate for how many times you can average based on the measurement sets from a 2.5x2.5 degree wide-field (for long-baselines)

Example:
    python split_polygon_facets.py --reg all_facets.reg --h5 merged.h5 --extra_boundary 0.1

    This example takes a region file 'all_facets.reg' with X-number of polygons and splits into X separate polygon files.
    It loops over the directions from the corresponding h5 solution file with all solution per facet.

"""

from argparse import ArgumentParser
import csv
from glob import glob
import re

from astropy.coordinates import SkyCoord
import numpy as np
from shapely import geometry
import tables

__author__ = "Jurjen de Jong"


def make_utf8(inp):
    """
    Convert input to utf8 instead of bytes

    :param inp: string input
    """
    try:
        inp = inp.decode('utf8')
        return inp
    except (UnicodeDecodeError, AttributeError):
        return inp


def read_polygons(regionfile):
    """
    Read header lines and polygons from a ds9 region file

    :param regionfile: region file
    :return: header lines, list of (coordinate system, prefix, vertices) per polygon
    """

    POLYGON_RE = re.compile(r'polygon\s*\(([^)]*)\)')

    header, polygons = [], []
    coordsys = None
    with open(regionfile) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            match = POLYGON_RE.search(line)
            if match and not line.startswith('#'):
                prefix = line[:match.start()]
                if ';' in prefix:
                    coordsys, prefix = prefix.rsplit(';', 1)
                coords = [float(c) for c in match.group(1).split(',')]
                polygons.append((coordsys, prefix, list(zip(coords[0::2], coords[1::2]))))
            elif line.startswith('#') or line.startswith('global'):
                if not polygons:
                    header.append(line + '\n')
            elif '(' not in line:
                coordsys = line
            else:
                print(f'WARNING: skipping non-polygon region in {regionfile}: {line}')
    return header, polygons


def split_polygons_ds9(regionfile, extra_boundary=0.):
    """
    Split polygons

    :param regionfile: region file
    :param extra_boundary: adding extra boundary layer
    :return:
    """

    header, polygons = read_polygons(regionfile)
    for n, (coordsys, prefix, vertices) in enumerate(polygons):
        poly_geo = geometry.Polygon(vertices)
        if extra_boundary != 0.:
            poly_geo = poly_geo.buffer(extra_boundary, resolution=len(vertices), join_style=2)
        coords = ','.join(str(c) for point in poly_geo.exterior.coords for c in point)
        with open(f'poly_{n}.reg', 'w') as poly_file:
            poly_file.writelines(header)
            if coordsys:
                poly_file.write(coordsys + '\n')
            poly_file.write(f'{prefix}polygon({coords})\n')


def distance(c1, c2):
    """
    Get distance based on coordiantes in degrees

    :param c1: coordinate 1
    :param c2: coordinate 2
    :return:
    """
    c1 = SkyCoord(f'{c1[0]}deg', f'{c1[1]}deg', frame='icrs')
    c2 = SkyCoord(f'{c2[0]}deg', f'{c2[1]}deg', frame='icrs')
    return c1.separation(c2).value


def point_in_polygon(point, poly_reg):
    """
    Is point in polygon region file

    :param point: list or tuple with 2D coordinate
    :param poly_reg: polygon region file
    :return: point in geo, polygon area
    """
    _, polygons = read_polygons(poly_reg)
    poly_geo = geometry.Polygon(polygons[0][2])
    point_geo = geometry.Point(point)
    if poly_geo.contains(point_geo):
        # Extract coordinates of the bounding box
        bounds = poly_geo.bounds
        min_ra, min_dec, max_ra, max_dec = bounds
        bbox_cx = (min_ra + max_ra) / 2
        bbox_cy = (min_dec + max_dec) / 2
        width = distance([max_ra, min_dec], [min_ra, min_dec])
        height = distance([min_ra, min_dec], [min_ra, max_dec])

        # calculate averaging based on extended area (larger than 2.5) to extend averaging without additional smearing
        avg = int(max(2.5/max(width, height),0))

        print(bbox_cx, bbox_cy, max(width, height), avg)
        return poly_geo.contains(point_geo), max(width, height), [bbox_cx, bbox_cy], avg

    else:
        return False, None, None, None


def parse_args():
    """Argument parser"""

    parser = ArgumentParser(description='Split multi-facet region file with polygon regions out into multiple region files.')
    parser.add_argument('--reg', help='region file', type=str, required=True)
    parser.add_argument('--h5', help='h5 file to write directions from', type=str, required=True)
    parser.add_argument('--extra_boundary', help='make polygons with extra boundaries', type=float, default=0.0)
    return parser.parse_args()


def main():
    """Main function"""

    args = parse_args()

    reg = args.reg
    solutionfile = args.h5

    split_polygons_ds9(regionfile=reg, extra_boundary=0)

    H = tables.open_file(solutionfile)
    dirs = H.root.sol000.source[:]['dir']
    dirname = H.root.sol000.source[:]['name']
    H.close()

    # H5parm directions are in radians; only values impossible in radians are taken as degrees
    if np.all(np.abs(dirs[:, 0]) <= 2 * np.pi) and np.all(np.abs(dirs[:, 1]) <= np.pi / 2):
        dirs = np.degrees(dirs)
    else:
        print(f'WARNING: directions in {solutionfile} out of radian range, assuming degrees')
    dirs[:, 0] = np.mod(dirs[:, 0], 360)

    f = open('polygon_info.csv', 'w')
    writer = csv.writer(f)
    writer.writerow(['idx', 'dir_name', 'polygon_file', 'dir', 'poly_center', 'size_deg', 'avg'])
    for n, dir in enumerate(dirs):
        for polygonregion_file in glob('poly_*.reg'):
            point_in_poly, poly_size, poly_center, avg = point_in_polygon(dir, polygonregion_file)
            if point_in_poly:
                print(n, make_utf8(dirname[n]), polygonregion_file)
                writer.writerow([n,
                                 make_utf8(dirname[n]),
                                 polygonregion_file,
                                 '['+str(dir[0])+'deg'+','+str(dir[1])+'deg'+']',
                                 '['+str(round(poly_center[0], 5))+'deg'+','+str(round(poly_center[1], 5))+'deg'+']',
                                 poly_size,
                                 avg])

    f.close()

    if args.extra_boundary > 0:
        split_polygons_ds9(regionfile=reg, extra_boundary=args.extra_boundary)

if __name__ == "__main__":
    main()

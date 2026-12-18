"""
Split a ds9 multi-polygon region file into separate polygon region files.
The script also returns a polygon_info.csv containing the center of the polygon and the calibrator source direction with a polygon area
and an estimate for how many times you can average based on the measurement sets from a --fov x --fov degree wide-field (default 2.5, for long-baselines)

Example:
    python split_polygon_facets.py --reg all_facets.reg --h5 merged.h5 --extra_boundary 0.1

    This example takes a region file 'all_facets.reg' with X-number of polygons and splits into X separate polygon files.
    It loops over the directions from the corresponding h5 solution file with all solution per facet.

    Without --h5, the polygons are only split and polygon_info.csv has one row per polygon (no calibrator directions).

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


def unwrap_ra(vertices):
    """
    Make polygon RAs continuous across RA=0/360

    :param vertices: list of (ra, dec) in degrees
    :return: vertices with RA within 180 degrees of the first vertex
    """
    ra_ref = vertices[0][0]
    return [(ra + 360 * round((ra_ref - ra) / 360), dec) for ra, dec in vertices]


def split_polygons_ds9(regionfile, extra_boundary=0.):
    """
    Split polygons

    :param regionfile: region file
    :param extra_boundary: adding extra boundary layer
    :return: written polygon region files
    """

    header, polygons = read_polygons(regionfile)
    poly_files = []
    for n, (coordsys, prefix, vertices) in enumerate(polygons):
        poly_geo = geometry.Polygon(unwrap_ra(vertices))
        if extra_boundary != 0.:
            poly_geo = poly_geo.buffer(extra_boundary, resolution=len(vertices), join_style=2)
        coords = ','.join(f'{ra % 360},{dec}' for ra, dec in poly_geo.exterior.coords)
        with open(f'poly_{n}.reg', 'w') as poly_file:
            poly_file.writelines(header)
            if coordsys:
                poly_file.write(coordsys + '\n')
            poly_file.write(f'{prefix}polygon({coords})\n')
        poly_files.append(f'poly_{n}.reg')
    return poly_files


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


def read_polygon_geo(poly_reg):
    """
    Read the polygon from a single polygon region file

    :param poly_reg: polygon region file
    :return: shapely polygon with continuous RA
    """
    _, polygons = read_polygons(poly_reg)
    return geometry.Polygon(unwrap_ra(polygons[0][2]))


def polygon_info(poly_reg, fov=2.5):
    """
    Size, bounding box center and averaging factor of polygon region file

    :param poly_reg: polygon region file
    :param fov: field width in degrees used for the averaging estimate
    :return: polygon size, polygon center, averaging factor
    """
    min_ra, min_dec, max_ra, max_dec = read_polygon_geo(poly_reg).bounds
    bbox_cx = ((min_ra + max_ra) / 2) % 360
    bbox_cy = (min_dec + max_dec) / 2
    width = distance([max_ra, min_dec], [min_ra, min_dec])
    height = distance([min_ra, min_dec], [min_ra, max_dec])

    # calculate averaging based on extended area (larger than fov) to extend averaging without additional smearing
    avg = max(int(fov / max(width, height)), 1)

    print(bbox_cx, bbox_cy, max(width, height), avg)
    return max(width, height), [bbox_cx, bbox_cy], avg


def point_in_polygon(point, poly_reg, fov=2.5):
    """
    Is point in polygon region file

    :param point: list or tuple with 2D coordinate
    :param poly_reg: polygon region file
    :param fov: field width in degrees used for the averaging estimate
    :return: point in geo, polygon size, polygon center, averaging factor
    """
    poly_geo = read_polygon_geo(poly_reg)
    ra_ref = poly_geo.exterior.coords[0][0]
    point_geo = geometry.Point(unwrap_ra([(ra_ref, 0.), point])[1])
    if poly_geo.contains(point_geo):
        return True, *polygon_info(poly_reg, fov=fov)
    else:
        return False, None, None, None


def read_h5_directions(solutionfile):
    """
    Read direction names and coordinates from h5parm

    :param solutionfile: h5 solution file
    :return: directions in degrees, direction names
    """
    with tables.open_file(solutionfile) as H:
        dirs = H.root.sol000.source[:]['dir']
        dirname = [make_utf8(name) for name in H.root.sol000.source[:]['name']]

    # H5parm directions are in radians; only values impossible in radians are taken as degrees
    if np.all(np.abs(dirs[:, 0]) <= 2 * np.pi) and np.all(np.abs(dirs[:, 1]) <= np.pi / 2):
        dirs = np.degrees(dirs.astype(np.float64))
    else:
        print(f'WARNING: directions in {solutionfile} out of radian range, assuming degrees')
        dirs = dirs.astype(np.float64)
    dirs[:, 0] = np.mod(dirs[:, 0], 360)
    return dirs, dirname


def format_coord(coord):
    """
    Format coordinate for polygon_info.csv

    :param coord: (ra, dec) in degrees
    :return: string as [ra deg,dec deg]
    """
    return f'[{round(coord[0], 5)}deg,{round(coord[1], 5)}deg]'


def parse_args():
    """Argument parser"""

    parser = ArgumentParser(description='Split multi-facet region file with polygon regions out into multiple region files.')
    parser.add_argument('--reg', help='region file', type=str, required=True)
    parser.add_argument('--h5', help='h5 file to match directions from (optional)', type=str)
    parser.add_argument('--extra_boundary', help='make polygons with extra boundaries', type=float, default=0.0)
    parser.add_argument('--fov', help='field width (deg) for averaging estimate', type=float, default=2.5)
    return parser.parse_args()


def main():
    """Main function"""

    args = parse_args()

    reg = args.reg
    solutionfile = args.h5

    poly_files = split_polygons_ds9(regionfile=reg, extra_boundary=0)
    stale = sorted(set(glob('poly_*.reg')) - set(poly_files))
    if stale:
        print(f'WARNING: ignoring poly_*.reg files not from {reg}: {", ".join(stale)}')

    f = open('polygon_info.csv', 'w')
    writer = csv.writer(f)
    writer.writerow(['idx', 'dir_name', 'polygon_file', 'dir', 'poly_center', 'size_deg', 'avg'])

    if solutionfile is None:
        # No directions to match: one row per polygon
        for n, polygonregion_file in enumerate(poly_files):
            poly_size, poly_center, avg = polygon_info(polygonregion_file, fov=args.fov)
            writer.writerow([n, '', polygonregion_file, '', format_coord(poly_center), poly_size, avg])

    else:
        dirs, dirname = read_h5_directions(solutionfile)
        facet_dirs = {poly_file: [] for poly_file in poly_files}
        for n, dir in enumerate(dirs):
            matches = []
            for polygonregion_file in poly_files:
                point_in_poly, poly_size, poly_center, avg = point_in_polygon(dir, polygonregion_file, fov=args.fov)
                if point_in_poly:
                    matches.append(polygonregion_file)
                    facet_dirs[polygonregion_file].append(dirname[n])
                    print(n, dirname[n], polygonregion_file)
                    writer.writerow([n,
                                     dirname[n],
                                     polygonregion_file,
                                     format_coord(dir),
                                     format_coord(poly_center),
                                     poly_size,
                                     avg])
            if len(matches) != 1:
                print(f'WARNING: direction {n} ({dirname[n]}) at {dir} is in {len(matches)} polygons {matches}')

        for poly_file, names in facet_dirs.items():
            if len(names) != 1:
                print(f'WARNING: {poly_file} contains {len(names)} directions {names}')

    f.close()

    if args.extra_boundary > 0:
        split_polygons_ds9(regionfile=reg, extra_boundary=args.extra_boundary)

if __name__ == "__main__":
    main()

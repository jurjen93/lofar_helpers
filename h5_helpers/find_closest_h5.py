from argparse import ArgumentParser
import os
import re
import sys

from astropy.coordinates import SkyCoord
import astropy.units as u
from casacore.tables import table
import numpy as np
import tables

__author__ = "Jurjen de Jong"

OUT_DIR_NAME = b'Dir00'
SOLTAB_NODES = ('val', 'weight', 'dir')


def closest_index(source_dirs, coord):
    """
    Index of the source direction closest to coord

    :param source_dirs: (N, 2) array of directions in radians
    :param coord: (ra, dec) in radians
    :return: index in source_dirs
    """

    sources = SkyCoord(source_dirs[:, 0] * u.rad, source_dirs[:, 1] * u.rad, frame='icrs')
    target = SkyCoord(coord[0] * u.rad, coord[1] * u.rad, frame='icrs')
    return int(np.argmin(sources.separation(target).rad))


def copy_attrs(src, dst):
    """
    Copy all user attributes from one node to another
    """

    for name in src._v_attrs._f_list('user'):
        dst._v_attrs[name] = src._v_attrs[name]


def write_array(h5_out, parent, name, data, template):
    """
    Write data as a new array, keeping the compression and attributes of template
    """

    if template.filters.complevel:
        new = h5_out.create_carray(parent, name, obj=data, filters=template.filters, title=template.title)
    else:
        new = h5_out.create_array(parent, name, obj=data, title=template.title)
    copy_attrs(template, new)
    return new


def single_dir_slice(node, dir_idx):
    """
    Read one direction from a val/weight array without loading the other directions
    """

    axes = node.attrs['AXES']
    axes = (axes.decode('utf8') if isinstance(axes, bytes) else axes).split(',')
    slices = [slice(None)] * node.ndim
    slices[axes.index('dir')] = slice(dir_idx, dir_idx + 1)
    return node[tuple(slices)]


def write_soltab(h5_out, st_in, ss_out, source_name):
    """
    Copy a soltab, keeping only the direction named source_name
    """

    st_out = h5_out.create_group(ss_out, st_in._v_name, title=st_in._v_title)
    copy_attrs(st_in, st_out)

    for child in st_in._f_iter_nodes():
        if 'dir' not in st_in or child._v_name not in SOLTAB_NODES:
            child._f_copy(st_out, recursive=True)

    if 'dir' not in st_in:
        return

    dir_names = list(st_in.dir[:])
    if source_name not in dir_names:
        raise ValueError(f'{st_in._v_pathname}: direction {source_name!r} not in dir axis {dir_names}')
    dir_idx = dir_names.index(source_name)

    for name in ('val', 'weight'):
        node = st_in._f_get_child(name)
        write_array(h5_out, st_out, name, single_dir_slice(node, dir_idx), node)
    write_array(h5_out, st_out, 'dir', np.array([OUT_DIR_NAME], dtype=st_in.dir.dtype), st_in.dir)


def write_solset(h5_out, ss_in, source_idx, coord=None):
    """
    Copy a solset to h5_out, keeping only one direction (named Dir00 in the output)

    :param h5_out: open output h5parm (tables.File)
    :param ss_in: input solset (tables.Group)
    :param source_idx: row in ss_in's source table of the direction to keep
    :param coord: (ra, dec) in radians for the output source table, default the coordinates of that direction
    """

    ss_out = h5_out.create_group('/', ss_in._v_name, title=ss_in._v_title)
    copy_attrs(ss_in, ss_out)

    for child in ss_in._f_iter_nodes():
        if child._v_name != 'source' and not isinstance(child, tables.Group):
            child._f_copy(ss_out, recursive=True)

    sources = ss_in.source[:]
    source = sources[source_idx:source_idx + 1].copy()
    source['name'] = OUT_DIR_NAME
    if coord is not None:
        source['dir'] = coord
    new_source = h5_out.create_table(ss_out, 'source', source, title=ss_in.source.title)
    copy_attrs(ss_in.source, new_source)

    for st_in in ss_in._v_groups.values():
        write_soltab(h5_out, st_in, ss_out, sources['name'][source_idx])
    return ss_out


def write_closest_h5(h5_in, h5_out_name, coord, outcoor='h5_in'):
    """
    Write a single-direction h5parm with the solutions of the direction in h5_in closest to coord

    :param h5_in: open input h5parm (tables.File)
    :param h5_out_name: output h5parm path
    :param coord: (ra, dec) in radians
    :param outcoor: use coordinates from h5_in, or from the target (msin/directions), in the output source table
    """

    with tables.open_file(h5_out_name, 'w') as h5_out:
        copy_attrs(h5_in.root, h5_out.root)

        for ss_in in h5_in.root._v_groups.values():
            sources = ss_in.source[:]
            idx = closest_index(sources['dir'].astype(np.float64), coord)
            print(f'{h5_out_name} ({ss_in._v_name}): closest direction to {list(coord)} '
                  f'is {sources["name"][idx].decode()} {sources["dir"][idx].tolist()}')
            write_solset(h5_out, ss_in, idx, coord if outcoor in ('msin', 'directions') else None)


def parse_directions(arglist):
    """
    Parse directions such as '[0.1,0.2] [1.2,4.1]' or '0.1 0.2 1.2 4.1' into (ra, dec) pairs
    """

    values = [float(v) for v in re.findall(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?', ' '.join(arglist))]
    if not values or len(values) % 2:
        sys.exit(f'ERROR: --directions needs (ra, dec) pairs in radians, got: {" ".join(arglist)}')
    return [values[i:i + 2] for i in range(0, len(values), 2)]


def get_dir_from_ms(msin):
    """
    Get phase centre (radians) of the first field of each measurement set
    """

    output = []
    for ms in msin:
        with table(ms + "::FIELD", ack=False) as t:
            output.append(list(t.getcol("PHASE_DIR")[0, 0]))
    return output


def parse_args():
    parser = ArgumentParser(description='Make single-direction h5parms from the nearest directions in a multi-direction h5parm.')
    parser.add_argument('--h5_in', help='Input h5parm', required=True)
    parser.add_argument('--msin', help='MS(s) to get phase centre from', nargs="+")
    parser.add_argument('--directions', nargs='+', help='Target (ra, dec) pairs in radians, e.g. [0.1,0.2] [1.2,3.1]')
    parser.add_argument('--outcoor', choices=['h5_in', 'msin', 'directions'], default='h5_in', help='Source coordinates for output')
    parser.add_argument('--outdir', default='output_h5s', help='Output folder')
    return parser.parse_args()


def main():
    args = parse_args()
    if args.directions is not None:
        dirs = parse_directions(args.directions)
    elif args.msin is not None:
        dirs = get_dir_from_ms(args.msin)
    else:
        sys.exit('ERROR: give --msin or --directions')

    os.makedirs(args.outdir, exist_ok=True)
    with tables.open_file(args.h5_in) as h5_in:
        for n, coord in enumerate(dirs):
            write_closest_h5(h5_in, os.path.join(args.outdir, f'source_{n}.h5'), coord, args.outcoor)


if __name__ == '__main__':
    main()

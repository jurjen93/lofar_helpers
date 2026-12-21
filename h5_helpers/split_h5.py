from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import tables

try:
    from h5_helpers.find_closest_h5 import copy_attrs, write_solset
except ImportError:
    from find_closest_h5 import copy_attrs, write_solset

__author__ = "Jurjen de Jong"


def split_h5_idx(multi_dir_h5, h5_out_name, idx):
    """
    Write one direction of a multi-direction h5parm to a single-direction h5parm

    :param multi_dir_h5: h5parm with multiple directions
    :param h5_out_name: h5parm output name
    :param idx: index of direction in the sol000 source table
    """

    with tables.open_file(multi_dir_h5, 'r') as h5_in, tables.open_file(h5_out_name, 'w') as h5_out:
        copy_attrs(h5_in.root, h5_out.root)
        source = h5_in.root.sol000.source[idx]
        name, coord = source['name'], source['dir']

        # select the same direction by name in every solset
        for ss_in in h5_in.root._v_groups.values():
            match = np.flatnonzero(ss_in.source[:]['name'] == name)
            if len(match) == 0:
                raise ValueError(f'{ss_in._v_pathname}: direction {name!r} not in source table')
            write_solset(h5_out, ss_in, int(match[0]), coord)


def process_direction(multi_dir_h5, n, dir_name):
    """
    Split direction n of multi_dir_h5 to <dir_name>.h5 in the working directory
    """

    dir_str = dir_name.decode('utf8')
    print(f"Splitting {dir_str}")
    split_h5_idx(multi_dir_h5, f"{dir_str}.h5", n)
    print(f"Splitted {dir_str}")


def split_multidir(multi_dir_h5):
    """
    Split all directions from the multi directional h5parm file into <dir_name>.h5 files in the working directory.

    :param multi_dir_h5: h5parm containing multiple directions.
    """

    # open the h5parm and read the directions
    with tables.open_file(multi_dir_h5) as h5:
        dirs = h5.root.sol000.source[:]['name']

    # ProcessPoolExecutor to run the splits concurrently
    failed = []
    with ProcessPoolExecutor() as executor:
        futures = {executor.submit(process_direction, multi_dir_h5, n, dir): dir for n, dir in enumerate(dirs)}

        # wait for all directions to complete and collect failures
        for future in as_completed(futures):
            try:
                future.result()
            except Exception as exc:
                print(f"An error occurred while processing {futures[future].decode('utf8')}: {exc}")
                failed.append(futures[future].decode('utf8'))

    if failed:
        raise RuntimeError(f'Splitting failed for directions: {", ".join(failed)}')

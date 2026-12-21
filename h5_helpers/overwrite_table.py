import sys

import numpy as np
import tables

__author__ = "Jurjen de Jong"


def overwrite_table(h5, table, new_arr, solset='sol000'):
    """
    Overwrite h5 source or antenna table

    :param h5: h5parm file name
    :param table: table name (antenna or source)
    :param new_arr: new rows, e.g. [(b'Dir00', [ra, dec])] or [(b'CS001HBA0', [x, y, z])]
    :param solset: solset name
    """

    TABLE_FORMATS = {
        'source': ([('name', 'S128'), ('dir', '<f4', (2,))], 'Source names and directions'),
        'antenna': ([('name', 'S16'), ('position', '<f4', (3,))], 'Antenna names and positions'),
    }

    if table not in TABLE_FORMATS:
        sys.exit('ERROR: table needs to be source or antenna')
    dtype, title = TABLE_FORMATS[table]
    values = np.array(new_arr, dtype=dtype)

    with tables.open_file(h5, 'r+') as T:
        ss = T.root._f_get_child(solset)
        if table in ss:
            ss._f_get_child(table)._f_remove()
        T.create_table(ss, table, values, title=title)

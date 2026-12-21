import os
import sys

import tables

__author__ = "Jurjen de Jong"


def list_opened():
    """
    List the HDF5 files that are currently open in this Python process

    :return: set of open file names
    """

    return tables.file._open_files.filenames


def force_close_all():
    """
    Close all HDF5 files that are open in this Python process
    """

    if len(tables.file._open_files._handlers) > 0:
        tables.file._open_files.close_all()
    else:
        sys.stderr.write('No open HDF5 files\n')


def force_close(h5):
    """
    Close an individual HDF5 file that is open in this Python process

    :param h5: file name (relative and absolute paths both match)
    """

    target = os.path.realpath(h5)
    for h in list(tables.file._open_files._handlers):
        if os.path.realpath(h.filename) == target:
            sys.stdout.write('Closed --> ' + h5 + '\n')
            h.close()
            return
    sys.stderr.write(h5 + ' not found\n')


if __name__ == '__main__':
    force_close_all()

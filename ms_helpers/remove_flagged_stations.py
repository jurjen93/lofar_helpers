from argparse import ArgumentParser
from os import cpu_count, getenv, system
from os.path import exists
from shutil import copytree, move, rmtree
from sys import exit

import numpy as np
from casacore.tables import table

try:
    from ms_helpers.ms_history import add_ms_history
except ImportError:
    from ms_history import add_ms_history

__author__ = "Jurjen de Jong"


def _rows_with(candidates, antenna1, antenna2, rows):
    """
    Subset of rows that contain at least one candidate antenna
    """

    return rows[candidates[antenna1[rows]] | candidates[antenna2[rows]]]


def get_flagged_antennas(msin=None, chunksize: int = 100000):
    """
    Names of antennas that are fully flagged in all given MeasurementSets.

    Stops reading as soon as every antenna has unflagged data, and once few antennas are left only reads the rows
    of antennas that may still be fully flagged, so usually only a small part of the FLAG column is read.

    :param msin: MeasurementSet name or list of names
    :param chunksize: maximum number of rows read at once

    :return: list of antenna names
    """

    mslist = [msin] if isinstance(msin, str) else list(msin)

    # Read antenna names from Measurement Set
    with table(f"{mslist[0]}::ANTENNA", ack=False) as ants:
        ants_names = ants.getcol("NAME")

    # antennas that appear in the data, and antennas with at least one unflagged visibility in any MS
    present = np.zeros(len(ants_names), dtype=bool)
    has_data = np.zeros(len(ants_names), dtype=bool)

    for ms in mslist:
        with table(ms, readonly=True, ack=False) as t:
            antenna1 = t.getcol('ANTENNA1')
            antenna2 = t.getcol('ANTENNA2')
            present_ms = np.zeros(len(ants_names), dtype=bool)
            present_ms[antenna1] = True
            present_ms[antenna2] = True
            present |= present_ms

            candidates = present_ms & ~has_data
            nrows = t.nrows()
            start = 0      # next row while reading all rows sequentially
            rows = None    # remaining candidate rows once reading selectively
            # first read: about two time steps of all baselines (with autocorrelations), then grow
            size = min(chunksize, max(1, len(ants_names) * (len(ants_names) + 1)))

            while candidates.any():
                if rows is None:
                    # sequential read: cheapest while most antennas are still candidates
                    if start >= nrows:
                        break
                    nrow = min(size, nrows - start)
                    chunk = slice(start, start + nrow)
                    flags = t.getcol('FLAG', startrow=start, nrow=nrow)
                    start += nrow
                else:
                    # selective read: only rows of antennas that may still be fully flagged
                    if len(rows) == 0:
                        break
                    chunk, rows = rows[:size], rows[size:]
                    if chunk[-1] - chunk[0] + 1 == len(chunk):
                        flags = t.getcol('FLAG', startrow=int(chunk[0]), nrow=len(chunk))
                    else:
                        with t.selectrows(chunk) as sel:
                            flags = sel.getcol('FLAG')

                size = min(chunksize, size * 4)
                unflagged = ~flags.reshape(len(flags), -1).all(axis=1)
                has_data[antenna1[chunk][unflagged]] = True
                has_data[antenna2[chunk][unflagged]] = True

                new_candidates = present_ms & ~has_data
                if rows is None and new_candidates.sum() * 4 < present_ms.sum():
                    # few candidates left: switch to reading only their rows
                    rows = _rows_with(new_candidates, antenna1, antenna2, np.arange(start, nrows))
                elif rows is not None and new_candidates.sum() < candidates.sum():
                    rows = _rows_with(new_candidates, antenna1, antenna2, rows)
                candidates = new_candidates

    return [ants_names[idx] for idx in np.flatnonzero(present & ~has_data)]


def remove_flagged_antennas(msin: str = None, msout: str = None, overwrite: bool = False):
    """
    Remove antennas that are full flagged (to save storage)

    :param msin: input MeasurementSet
    :param msout: output MeasurementSet (default: flagged_<msin>); a copy of msin if nothing is flagged
    :param overwrite: replace msin by the output
    """

    # Cannot both overwrite and give an output name
    if msout is not None and overwrite:
        exit('ERROR: You specified an --msout and ask to --overwrite. Please give only one of both.')

    # Set name for output if not given
    if msout is None:
        msout = f"flagged_{msin.split('/')[-1]}"

    fully_flagged_antennas = get_flagged_antennas(msin)

    if len(fully_flagged_antennas) == 0:
        print(f'No flagged antennas for {msin}, move on.')
        if not overwrite:
            if exists(msout):
                exit(f'ERROR: {msout} already exists')
            copytree(msin, msout)
            add_ms_history(msout, 'remove_flagged_stations')
        return

    # Get names of ants to filter
    ants_to_filter = ','.join(fully_flagged_antennas)
    print(f"Filtering fully flagged antennas: {ants_to_filter}")

    # Set CPUs
    ncpu = min(int(getenv("SLURM_CPUS_PER_TASK", cpu_count())), 16)

    # Run DP3
    dp3_cmd = f'DP3 msin={msin} msout={msout} msout.storagemanager=dysco steps=[filter] \
    filter.type=filter filter.remove=true filter.baseline=!{ants_to_filter} numthreads={ncpu}'

    if system(dp3_cmd) != 0:
        exit(f'ERROR: DP3 failed, {msin} is left unchanged')

    # Overwrite input
    if overwrite:
        rmtree(msin)
        move(msout, msin)
        msout = msin

    add_ms_history(msout, 'remove_flagged_stations')


def parse_args():
    """
    Parse input arguments
    """

    parser = ArgumentParser(description='Remove stations from the MS that are fully flagged')
    parser.add_argument('msin', type=str, help='Input Measurement Set')
    parser.add_argument('--msout', type=str, default=None, help='Output Measurement Set')
    parser.add_argument('--overwrite', action='store_true', help='Overwrite input Measurement Set')

    return parser.parse_args()


def main():
    """
    Main function
    """

    args = parse_args()
    remove_flagged_antennas(args.msin, args.msout, args.overwrite)


if __name__ == '__main__':
    main()

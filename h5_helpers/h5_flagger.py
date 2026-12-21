from argparse import ArgumentParser
import re
from sys import exit

import numpy as np
import tables

__author__ = "Jurjen de Jong"


def convert_input_to_time_seconds(time_str):
    """
    Convert a time such as 5s, 30m, 1h or 4h30m to seconds

    :param time_str: time string, each number followed by s, m or h
    :return: time in seconds
    """

    TIME_UNITS = {'s': 1, 'm': 60, 'h': 3600}
    TIME_FORMAT_ERROR = ("Give your --timerange by for instance 600s-1258s or 4h30m-5h15m, "
                         "where each number ends on time unit 's' (seconds), 'm' (minutes), 'h' (hours).")

    time_str = time_str.strip()
    if not re.fullmatch(r'(\d+(\.\d*)?[smh])+', time_str):
        exit(TIME_FORMAT_ERROR)
    return sum(float(value) * TIME_UNITS[unit] for value, unit in re.findall(r'(\d+(?:\.\d*)?)([smh])', time_str))


def index_range(values, vmin, vmax):
    """
    Slice covering all values within [vmin, vmax], or None if no value is in range

    :param values: sorted axis values
    :param vmin: lower bound (inclusive)
    :param vmax: upper bound (inclusive)
    """

    idx = np.flatnonzero((values >= vmin) & (values <= vmax))
    if len(idx) == 0:
        return None
    return slice(idx[0], idx[-1] + 1)


def flag_soltab(st, freqrange=None, timerange=None, ant=None):
    """
    Set the weights of a soltab to 0 within the given ranges

    :param st: soltab (tables.Group) opened in r+ mode
    :param freqrange: (min, max) frequency in Hz, or None for all frequencies
    :param timerange: (min, max) time in seconds from the first solution time, or None for all times
    :param ant: antenna name, or None for all antennas
    :return: True if weights were changed
    """

    axes = st.weight.attrs["AXES"]
    axes = (axes.decode('utf8') if isinstance(axes, bytes) else axes).split(',')
    selection = [slice(None)] * len(axes)

    for axis, bounds in (('freq', freqrange), ('time', timerange)):
        if bounds is None:
            continue
        if axis not in axes:
            print(f'{st._v_name}: no {axis} axis, skipped')
            return False
        values = st._f_get_child(axis)[:]
        if axis == 'time':
            values = values - values.min()
        selected = index_range(values, *bounds)
        if selected is None:
            print(f'{st._v_name}: no solutions in {axis} range, skipped')
            return False
        selection[axes.index(axis)] = selected

    if ant is not None:
        ants = [a.decode('utf8') if isinstance(a, bytes) else a for a in st.ant[:]]
        if ant not in ants:
            exit(f'ERROR: antenna {ant} not in {st._v_pathname}')
        ant_idx = ants.index(ant)
        selection[axes.index('ant')] = slice(ant_idx, ant_idx + 1)

    print(f"Flag {st._v_name} for: {ant if ant is not None else 'all antennas'}")
    st.weight[tuple(selection)] = 0
    return True


def parse_args():
    parser = ArgumentParser(description='Flag (set weights to 0) a time and/or frequency range in h5parms, in place.')
    parser.add_argument('h5', nargs='+', help='Input h5parm(s), modified in place')
    parser.add_argument('--freqrange', help='Frequency range in MHz to flag (example: 140-158)')
    parser.add_argument('--timerange', type=str, help='Time range from start of solutions to flag (example: 600s-1258s or 4h30m-5h15m)')
    parser.add_argument('--ant', help='Antenna to flag (example: RS409HBA), default all antennas')
    return parser.parse_args()


def main():
    args = parse_args()
    ant = args.ant
    freqrange, timerange = None, None

    if args.timerange is None and args.freqrange is None:
        exit('ERROR: need --timerange or --freqrange')

    if args.freqrange is not None:
        freqrange = [float(f) * 1e6 for f in args.freqrange.split('-')]
        if ant is not None:
            print(f'Flagging from {freqrange[0]}Hz to {freqrange[1]}Hz for antenna {ant}')
        else:
            print(f'Flagging from {freqrange[0]}Hz to {freqrange[1]}Hz')

    if args.timerange is not None:
        timerange = [convert_input_to_time_seconds(t) for t in args.timerange.split('-')]

    for h5 in args.h5:
        print('-----\n' + h5 + '\n-----')
        with tables.open_file(h5, 'r+') as H:
            for ss in H.root._v_groups.values():
                print(ss._v_name)
                for st in ss._v_groups.values():
                    flag_soltab(st, freqrange, timerange, ant)


if __name__ == '__main__':
    main()

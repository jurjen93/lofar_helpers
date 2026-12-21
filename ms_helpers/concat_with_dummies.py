#!/usr/bin/env python3
# -*- coding: utf-8 -*-

__author__ = "Jurjen de Jong"

import argparse
from os import cpu_count, getenv
from os.path import basename
import re
import subprocess
import sys
from glob import glob
from pprint import pprint

from casacore.tables import table
import numpy as np

try:
    from ms_helpers.ms_history import add_ms_history
    from ms_helpers.remove_flagged_stations import get_flagged_antennas
except ImportError:
    from ms_history import add_ms_history
    from remove_flagged_stations import get_flagged_antennas


def case_insensitive_replace(text, old, new):
    """
    Case insensitive replace function
    """
    return re.sub(re.escape(old), new, text, flags=re.IGNORECASE)


def get_largest_divider(inp, max=1000):
    """
    Get largest divider

    :param inp: input number
    :param max: max divider (exclusive)

    :return: largest divider from inp bound by max
    """
    for r in range(1, max)[::-1]:
        if inp % r == 0:
            return r
    sys.exit("ERROR: code should not arrive here.")


def get_spectral_info(ms):
    """
    Frequency setup of a MeasurementSet

    :param ms: MeasurementSet
    :return: (channel frequencies, channel width) in Hz; width is None if unknown (1 channel without CHAN_WIDTH)
    """

    with table(ms + '::SPECTRAL_WINDOW', ack=False) as t:
        chans = np.asarray(t.getcol("CHAN_FREQ")[0], dtype=float)
        try:
            widths = np.abs(np.asarray(t.getcol("CHAN_WIDTH")[0], dtype=float))
        except RuntimeError:  # column missing or not filled
            widths = []
    if len(widths) and widths[0] > 0:
        return chans, float(widths[0])
    if len(chans) > 1:
        return chans, float(np.median(np.diff(chans)))
    return chans, None


def get_channels(input_ms):
    """
    Get frequency channels

    :param input_ms: list or string (glob pattern) with MeasurementSets

    :return: sorted concatenated channels, MeasurementSets sorted by frequency
    """

    if type(input_ms) == str:
        input_ms = glob(input_ms)
    elif type(input_ms) == list:
        input_ms = list(input_ms)
    else:
        sys.exit("ERROR: wrong input type for " + str(input_ms) + " (only accept strings or lists).")

    if len(input_ms) == 0:
        sys.exit("ERROR: no MS given.")

    # sort on frequency (not on name, so SB8 comes before SB10)
    chans = {ms: get_spectral_info(ms)[0] for ms in input_ms}
    input_ms.sort(key=lambda ms: chans[ms][0])

    return np.sort(np.concatenate(list(chans.values()))), input_ms


def fill_freq_gaps(input: list = None, make_dummies: bool = None, output_name: str = None, only_basename: bool = None):
    """
    Fill the frequency gaps between sub-blocks with dummies (if requested)
    and write a txt file with the MeasurementSets in frequency order

    :param input: list or string with MeasurementSets
    :param make_dummies: boolean for making dummies or not
    :param output_name: string with output file name
    :param only_basename: boolean to only use base name

    :return: True if no gaps, False if gaps
    """

    _, mslist = get_channels(input)
    info = [get_spectral_info(ms) for ms in mslist]
    starts = np.array([chans[0] for chans, _ in info])

    # bandwidth of each MS: number of channels times channel width
    known = [len(chans) * width for chans, width in info if width is not None]
    steps = np.diff(starts)
    default_bandwidth = np.median(known) if known else (steps[steps > 0].min() if (steps > 0).any() else 1.)
    bandwidths = [len(chans) * width if width is not None else default_bandwidth for chans, width in info]

    output = []
    nogaps = True
    n_dummy = 0
    for i, ms in enumerate(mslist):
        output.append(ms)
        if i == len(mslist) - 1:
            break
        step = starts[i + 1] - starts[i]
        if step < 0.5 * bandwidths[i]:
            sys.exit(f"ERROR: {ms} and {mslist[i + 1]} overlap in frequency (same subband given twice?)")
        num_missing = int(round(step / bandwidths[i])) - 1
        if num_missing > 0:
            nogaps = False
            if make_dummies:
                for _ in range(num_missing):
                    print(f'dummy_{n_dummy} between {ms} and {mslist[i + 1]}')
                    output.append(f'dummy_{n_dummy}')
                    n_dummy += 1
            else:
                print(f'Gap between {ms} and {mslist[i + 1]}')

    with open(output_name, 'w') as file:
        for ms in output:
            file.write((ms.split('/')[-1] if only_basename else ms) + '\n')

    return nogaps


def split_ms_phasedir(mslist: list = None):
    """
    Separate MS with different phase centers

    :param mslist: list with MeasurementSets

    :return: dictionary with phase dirs as keys and lists of MeasurementSets as values
    """

    d = {}
    for ms in mslist:
        with table(f"{ms}::FIELD", ack=False) as t:
            pd = ''.join([str(round(i, 6)) for i in t.getcol("PHASE_DIR")[0][0]])
        d.setdefault(pd, []).append(ms)
    return d


def get_cpus():
    """Get number of CPUs available"""
    return min(int(getenv("SLURM_CPUS_PER_TASK", cpu_count())), 16)


def default_concat_name(ms):
    """
    Output name derived from the first MeasurementSet of a group

    :param ms: MeasurementSet name
    :return: concat name, ending on .concat.ms
    """

    name = basename(ms.rstrip('/'))

    # Parse facet + L-number (if available). Specifically for VLBI pipeline
    matchf = re.search(r'facet_\d{2}-', name)
    matchL = re.search(r'L\d{6}', name)
    if matchL is None:
        with table(ms + "::OBSERVATION", ack=False) as t:
            try:
                matchL = t.getcol("LOFAR_FILENAME")[0].split("_")[0]
            except RuntimeError:
                matchL = None
    else:
        matchL = matchL.group()

    if matchf is not None and matchL is not None:
        return matchf.group() + matchL + '.concat.ms'

    # drop frequency and subband parts (120MHz, SB000) and the extension
    parts = [i for i in name.split('_') if 'mhz' not in i.lower() and not re.fullmatch(r'sb\d+(\.ms)?', i, flags=re.IGNORECASE)]
    stem = re.sub(r'\.ms$', '', '_'.join(parts).replace('mstargetphase', ''), flags=re.IGNORECASE).strip('._')
    return ((stem or 'concat') + '.concat.ms').replace('..', '.')


def output_stem(concatname):
    """
    Concat name without .concat.ms or .ms extension, for the parset and txt file names
    """

    return re.sub(r'(\.concat)?\.ms$', '', concatname, flags=re.IGNORECASE)


def make_parset(mss: list = None, concat_name: str = None, data_column: str = None,
                time_avg: int = None, freq_avg: int = None, time_res=None, freq_res=None, phase_center: str = None,
                apply_beam: bool = False, only_basename: bool = None, remove_flagged_station: bool = None, bitrate: int = None):
    """
    Make parset for DP3

    :param mss: input MeasurementSets
    :param concat_name: name of concatenated MeasurementSet (suffixed with _0, _1, ... for multiple phase centers)
    :param data_column: data column
    :param time_avg: time averaging factor
    :param freq_avg: frequency averaging factor
    :param time_res: time resolution
    :param freq_res: frequency resolution
    :param phase_center: phase center
    :param apply_beam: apply beam in centre
    :param only_basename: return only basename
    :param remove_flagged_station: remove station when fully flagged in all MeasurementSets
    :param bitrate: dysco bitrate

    :return: parset names
    """

    if time_avg is not None and time_res is not None:
        sys.exit("ERROR: select only time averaging or time resolution")
    if freq_avg is not None and freq_res is not None:
        sys.exit("ERROR: select only frequency averaging or frequency resolution")
    if freq_avg is not None and freq_avg < 1:
        sys.exit("ERROR: frequency averaging factor should be at least 1")

    ms_dict = split_ms_phasedir(mss)
    parsets = []
    used_names = set()

    pprint(ms_dict)

    for k, ms in enumerate(ms_dict.values()):

        if concat_name is None:
            concatname = default_concat_name(ms[0])
        elif len(ms_dict) > 1:
            # one output per phase center
            stem = output_stem(concat_name)
            ext = concat_name[len(stem):] or '.ms'
            concatname = f'{stem}_{k}{ext}'
        else:
            concatname = concat_name

        # never write two groups to the same output
        if concatname in used_names:
            stem = output_stem(concatname)
            concatname = f'{stem}_{k}{concatname[len(stem):] or ".ms"}'
        used_names.add(concatname)
        if len(ms_dict) > 1:
            print(f'{concatname}: {", ".join(ms)}')

        parsetname = output_stem(concatname) + '.parset'
        txtname = output_stem(concatname) + '.txt'

        if fill_freq_gaps(input=ms, make_dummies=True, output_name=txtname, only_basename=only_basename):
            print('--- SUCCESS: no frequency gaps found ---')

        # Write parset
        with open(txtname) as f:
            lines = f.readlines()

        msin = ', '.join(lines).replace('\n', '')

        parset = (
            f"msin=[{msin}]\n"
            f"msout={concatname}\n"
            f"msin.datacolumn={data_column}\n"
            f"msin.missingdata=True\n"
            f"msin.orderms=False\n"
            f"msout.storagemanager=dysco\n"
            f"msout.storagemanager.databitrate={bitrate}"
        )
        steps = []

        # Phase centre
        if phase_center is not None:
            steps.append('ps')
            parset += (f'\nps.type=phaseshifter'
                       f'\nps.phasecenter={phase_center}')

        # Apply beam
        if phase_center is not None or apply_beam:
            steps.append('beam')
            parset += ('\nbeam.type=applybeam'
                       '\nbeam.updateweights=True'
                       '\nbeam.direction=[]')

        # Time/Freq averaging
        if time_avg is not None or freq_avg is not None or freq_res is not None or time_res is not None:
            steps.append('avg')
            parset += '\navg.type=averager'

            if time_avg is not None:
                parset += f'\navg.timestep={time_avg}'
            if time_res is not None:
                parset += f'\navg.timeresolution={time_res}'
            if freq_avg is not None:
                with table(ms[0] + "::SPECTRAL_WINDOW", ack=False) as t:
                    channum = len(t.getcol("CHAN_FREQ")[0])
                freqavg = get_largest_divider(channum, freq_avg + 1)
                if freqavg!=freq_avg:
                    print(f"WARNING: {channum} Channels can only be divided by {freqavg} and not by {freq_avg}")
                parset += f'\navg.freqstep={freqavg}'
            if freq_res is not None:
                parset += f'\navg.freqresolution={freq_res}'

        # Remove station when fully flagged in all MeasurementSets
        if remove_flagged_station:
            ants_to_filter = ','.join(get_flagged_antennas(ms))
            if ants_to_filter:
                print(f"Filtering fully flagged antennas: {ants_to_filter}")
                parset += f'\nfilter.type=filter\nfilter.remove=true\nfilter.baseline=!{ants_to_filter}'
                steps.append('filter')
            else:
                print(f'No fully flagged antennas in {", ".join(ms)}, move on.')

        parset += '\nsteps='+str(steps).replace(" ", "").replace("'", "")
        with open(parsetname, 'w') as f:
            f.write(parset)
        parsets.append(parsetname)

    return parsets


def parse_args():
    """
    Parse input arguments
    """

    parser = argparse.ArgumentParser(description='Concatenate MeasurementSets or generate corresponding parset files. '
                                                 'This script takes into account frequency gaps.')
    parser.add_argument('--msin', nargs='+', help='Measurement set', required=True)
    parser.add_argument('--msout', help='Concat name', type=str, default=None)
    parser.add_argument('--data_column', help='Data column', type=str, default='DATA')
    parser.add_argument('--phase_center', help='Phase shift to new center', type=str)
    parser.add_argument('--time_avg', help='Time averaging factor', type=int)
    parser.add_argument('--freq_avg', help='Frequency averaging factor', type=int)
    parser.add_argument('--time_res', help='Time resolution (in seconds)', type=float)
    parser.add_argument('--freq_res', help='Frequency resolution', type=str)
    parser.add_argument('--apply_beam', action='store_true', help='Apply beam in centre')
    parser.add_argument('--remove_flagged_station', action='store_true', help='Reduce data volume by removing fully flaged stations')
    parser.add_argument('--make_only_parset', action='store_true', help='Make only parset')
    parser.add_argument('--only_basename', action='store_true', help='Return only basename of msin')
    parser.add_argument('--bitrate', type=int, help='Number of bits per float used for columns containing visibilities. '
                                                    'Can be set to zero to compress weights only.', default=10)

    return parser.parse_args()


def parset_msout(parset):
    """
    Output MeasurementSet of a DP3 parset
    """

    with open(parset) as f:
        return re.search(r'^msout=(.+)$', f.read(), re.M).group(1).strip()


def main():
    """
    Main script
    """

    args = parse_args()
    parsets = make_parset(args.msin, args.msout, args.data_column, args.time_avg, args.freq_avg, args.time_res, args.freq_res,
                          args.phase_center, args.apply_beam, args.only_basename, args.remove_flagged_station, args.bitrate)
    if not args.make_only_parset:
        failed = []
        for parset in parsets:
            if subprocess.run(['DP3', parset, f'numthreads={get_cpus()}']).returncode != 0:
                failed.append(parset)
            else:
                add_ms_history(parset_msout(parset), 'concat_with_dummies')
        if failed:
            sys.exit(f"ERROR: DP3 failed for {', '.join(failed)}")


if __name__ == '__main__':
    main()

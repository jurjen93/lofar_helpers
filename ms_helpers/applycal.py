#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import tables
from subprocess import call
from argparse import ArgumentParser
from numpy import pi
from sys import exit
from os.path import abspath, basename
from os import cpu_count, getenv

try:
    from ms_helpers.ms_history import add_ms_history
except ImportError:
    from ms_history import add_ms_history

__author__ = "Jurjen de Jong"


class ApplyCal:
    def __init__(self, msin: str = None, h5s: str = None, msincol: str = "DATA", msoutcol: str = "CORRECTED_DATA",
                 msout: str = '.', bitrate: int = 10):
        """
        Apply calibration solutions

        :param msin: input measurement set
        :param h5s: solution file(s) to apply
        :param msincol: input column
        :param msoutcol: output column
        :param msout: output measurement set
        :param bitrate: data bitrate
        """

        self.cmd = ['DP3', 'msin=' + abspath(msin)]
        self.cmd += ['msout=' + msout]
        self.cmd += ['msin.datacolumn=' + msincol]
        if msout == '.':
            self.cmd += ['msout.datacolumn=' + msoutcol]
        if bitrate >= 0:
            self.cmd += ['msout.storagemanager=dysco', f'msout.storagemanager.databitrate={bitrate}']

        # soltab types that DP3 applycal accepts
        dp3_types = {'gain', 'fulljones', 'tec', 'delay', 'clock', 'scalargain', 'commonscalargain',
                     'scalarphase', 'commonscalarphase', 'scalaramplitude', 'commonscalaramplitude',
                     'phase', 'amplitude', 'rotationangle', 'commonrotationangle', 'rotation', 'rotationmeasure'}

        steps = []

        for n, h5 in enumerate(h5s):

            h5 = abspath(h5)

            poldim_num = self.poldim_num(h5)

            # non-scalar
            if poldim_num>1:
                steps.append(f'beam_dir_{n}')
                with tables.open_file(h5) as T:
                    ra, dec = T.root.sol000.source[:]['dir'][0] * 180 / pi  # convert to degree
                    ra %= 360
                    self.cmd += [f'beam_dir_{n}.type=applybeam', f'beam_dir_{n}.direction=[{round(ra, 5)}deg,{round(dec, 5)}deg]',
                                 f'beam_dir_{n}.updateweights=True']

            # fulljones
            if poldim_num==4:
                with tables.open_file(h5) as T:
                    skipped = [st for st in T.root.sol000._v_groups.keys() if st not in ('amplitude000', 'phase000')]
                if skipped:
                    print(f"WARNING: {basename(h5)} is applied as fulljones (amplitude000 and phase000), "
                          f"skipping {', '.join(skipped)}")
                steps.append(f'ac_{n}')
                self.cmd += [f'ac_{n}.type=applycal',
                             f'ac_{n}.parmdb=' + h5,
                             f'ac_{n}.correction=fulljones',
                             f'ac_{n}.soltab=[amplitude000,phase000]',
                             f'ac_{n}.updateweights=True',
                             f'ac_{n}.missingantennabehavior=flag']

            # add non-fulljones solutions apply
            else:
                ac_count = 0
                with tables.open_file(h5) as T:
                    for corr, st in T.root.sol000._v_groups.items():
                        if st._v_title not in dp3_types:
                            print(f"WARNING: skipping {corr} in {basename(h5)}: DP3 cannot apply soltab type '{st._v_title}'")
                            continue
                        self.cmd += [f'ac{ac_count}_{n}.type=applycal',
                                     f'ac{ac_count}_{n}.parmdb={h5}',
                                     f'ac{ac_count}_{n}.correction={corr}',
                                     f'ac{ac_count}_{n}.missingantennabehavior=flag',
                                     f'ac{ac_count}_{n}.updateweights=True']
                        steps.append(f'ac{ac_count}_{n}')
                        ac_count += 1

            # non-scalar
            if poldim_num>1:
                # this step inverts the beam at the infield and corrects beam at phase center
                steps.append(f'beam_center_{n}')
                self.cmd += [f'beam_center_{n}.type=applybeam', f'beam_center_{n}.direction=[]',
                             f'beam_center_{n}.updateweights=True']

        self.cmd += ['steps=' + str(steps).replace(" ", "").replace("\'", "")]

        # Set CPUs
        ncpu = min(int(getenv("SLURM_CPUS_PER_TASK", cpu_count())), 16)
        self.cmd += [f'numthreads={ncpu}']

    @staticmethod
    def poldim_num(h5: str = None):
        """
        Largest number of polarizations over all soltabs in sol000 (0 if no soltab has a pol axis, 4 for fulljones)

        :param h5: h5 file
        """
        npol = 0
        with tables.open_file(h5) as T:
            for st in T.root.sol000._v_groups.values():
                axes = st.val.attrs["AXES"]
                axes = axes.decode('utf8') if isinstance(axes, bytes) else axes
                if 'pol' in axes.split(','):
                    npol = max(npol, len(st.pol))
        return npol

    def print_cmd(self):
        """Print DP3 command"""
        print('\n'.join(self.cmd))
        return self

    def run(self):
        """Run DP3 command"""
        retval = call(self.cmd)
        if retval != 0:
            print('FAILED to run ' + ' '.join(self.cmd) + ': return value is ' + str(retval))
            raise Exception(' '.join(self.cmd))
        return retval


def parse_args():
    """Argument parser"""

    parser = ArgumentParser(description='Apply calibration solutions by taking into account beam order corrections.')
    parser.add_argument('--msin', nargs='+', type=str, help='Input MeasurementSet(s)', required=True)
    parser.add_argument('--msout', type=str, default=None, help="Output MeasurementSet, '.' for in place (default: in place for one MS, applycal_<name> for several)")
    parser.add_argument('--h5', nargs='+', type=str, help='h5parm calibration solution files', required=True)
    parser.add_argument('--colin', type=str, default='DATA', help='Input column name')
    parser.add_argument('--colout', type=str, default="CORRECTED_DATA", help='Output column name')
    parser.add_argument('--bitrate', type=int, help='Dysco bits per float for visibilities; 0 compresses weights only, negative disables dysco', default=10)
    return parser.parse_args()


def main():
    """Main function"""

    args = parse_args()

    if len(args.msin) == 1:
        msouts = [args.msout or '.']
    elif len(args.h5) > 1:
        exit("ERROR: cannot give multiple MeasurementSets and multiple h5parms.")
    elif args.msout is None:
        msouts = ['applycal_' + basename(abspath(ms)) for ms in args.msin]
    elif args.msout == '.':
        msouts = ['.'] * len(args.msin)
    else:
        exit("ERROR: with multiple MeasurementSets, --msout can only be '.' (in place) or left out (applycal_<name>).")

    for ms, msout in zip(args.msin, msouts):
        Ac = ApplyCal(msin=ms, h5s=args.h5, msincol=args.colin, msoutcol=args.colout, msout=msout, bitrate=args.bitrate)
        Ac.print_cmd()
        Ac.run()
        add_ms_history(ms if msout == '.' else msout, 'applycal')


if __name__ == '__main__':
    main()

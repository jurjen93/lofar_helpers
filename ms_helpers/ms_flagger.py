from argparse import ArgumentParser
from os import cpu_count, getenv, system

try:
    from ms_helpers.ms_history import add_ms_history
except ImportError:
    from ms_history import add_ms_history

__author__ = "Jurjen de Jong"


def parse_args():
    """
    Command line argument parser

    :return: parsed arguments
    """
    parser = ArgumentParser(description='Flag an antenna in a frequency and/or time range with DP3; writes flagged_<ms>')
    parser.add_argument('--ms', nargs='+', help='Input ms', required=True)
    parser.add_argument('--freqrange', help='Frequency range in MHz (example: 140-158)')
    parser.add_argument('--timerange', help='Time range in hours from the start (example: 1:30:0-2:30:0)')
    parser.add_argument('--ant', help='Antenna (example: RS409HBA)', required=True)
    return parser.parse_args()


def main():
    """
    Main function
    """

    args = parse_args()

    if args.freqrange is not None:
        min_freq, max_freq = [float(f) for f in args.freqrange.split('-')]
    if args.timerange is not None:
        min_time, max_time = [f for f in args.timerange.split('-')]


    for ms in args.ms:

        expr = ''

        msout = f'flagged_{ms.split("/")[-1]}'
        command = ['DP3',
                   'msout.storagemanager=dysco',
                   f'msin={ms}',
                   f'msout={msout}',
                   'steps=[flag]',
                   'flag.type=preflagger',
                   f'flag.flag1.baseline={args.ant}']
        if args.freqrange is not None or args.timerange is not None:
            expr += 'flag1'
        # frequency flagging
        if args.freqrange is not None:
            command += [f"flag.flag2.freqrange='[{min_freq} .. {max_freq} MHz]'"]
            expr += ' and flag2'
        # time flagging
        if args.timerange is not None:
            command += [f"flag.flag3.reltime='[{min_time} .. {max_time}]'"]
            expr += ' and flag3'

        command += [f'flag.expr="{expr}"']

        # Set CPUs
        ncpu = min(int(getenv("SLURM_CPUS_PER_TASK", cpu_count())), 16)
        command += [f'numthreads={ncpu}']

        print(' '.join(command))
        if system(' '.join(command)) == 0:
            add_ms_history(msout, 'ms_flagger')
        else:
            print(f'ERROR: DP3 failed for {ms}')


if __name__ == '__main__':
    main()

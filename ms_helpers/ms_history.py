"""Functions to parse history from MS"""

import importlib.util
import os
import re
import shlex
import sys
import time
from pathlib import Path

from casacore.tables import table

try:
    from fits_helpers.image_utils.history import history_line, lofar_helpers_info
except ImportError:  # run as a script, or an older lofar_helpers is installed: use the file from this repository
    _spec = importlib.util.spec_from_file_location(
        'lofar_helpers_history', Path(__file__).resolve().parents[1] / 'fits_helpers' / 'image_utils' / 'history.py')
    _history = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_history)
    history_line, lofar_helpers_info = _history.history_line, _history.lofar_helpers_info

__author__ = "Jurjen de Jong"

def isfloat(num):
    """
    Check if value is a float
    """
    try:
        float(num)
        return True
    except ValueError:
        return False


def parse_history(ms, hist_item):
    """
    Grep specific history item from MS

    :param ms: measurement set
    :param hist_item: history item

    :return: parsed string
    """
    hist = os.popen('taql "SELECT * FROM '+ms+'::HISTORY" | grep '+hist_item).read().split(' ')
    for item in hist:
        if hist_item in item and len(hist_item)<=len(item):
            return item
    print('WARNING:' + hist_item + ' not found')
    return None


def get_time_preavg_factor(ms):
    """
    Get time pre-averaging factor (given by demixer.timestep)

    :param ms: measurement set

    :return: averaging integer
    """
    parse_str = "demixer.timestep="
    parsed_history = parse_history(ms, parse_str)
    avg_num = re.findall(r'\d+', parsed_history.replace(parse_str, ''))[0]
    if avg_num.isdigit():
        factor = int(float(avg_num))
        if factor!=1:
            print("WARNING: " + ms + " time has been pre-averaged with factor "+str(factor)+". This might cause time smearing effects.")
        return factor
    elif isfloat(avg_num):
        factor = float(avg_num)
        print("WARNING: parsed factor in " + ms + " is not a digit but a float")
        return factor
    else:
        print("WARNING: parsed factor in " + ms + " is not a float or digit")
        return None


def add_ms_history(ms, tool, argv=None):
    """
    Add a row to the HISTORY table of a MeasurementSet with the lofar_helpers version, author and the command that was run

    :param ms: MeasurementSet
    :param tool: name of the lofar_helpers tool
    :param argv: command line arguments (default: sys.argv)
    """

    unix_to_mjd_seconds = 3506716800.0

    command = shlex.join(sys.argv if argv is None else argv)
    version, author = lofar_helpers_info()
    row = {'TIME': time.time() + unix_to_mjd_seconds,
           'OBSERVATION_ID': 0,
           'MESSAGE': f'{history_line(tool)}: {command}',
           'PRIORITY': 'NORMAL',
           'ORIGIN': f'lofar_helpers {tool}',
           'OBJECT_ID': 0,
           'APPLICATION': 'lofar_helpers',
           'CLI_COMMAND': [command],
           'APP_PARAMS': [f'version={version}', f'author={author}']}

    try:
        with table(f'{ms}::HISTORY', readonly=False, ack=False) as hist:
            hist.addrows(1)
            for col, value in row.items():
                if col in hist.colnames():
                    hist.putcell(col, hist.nrows() - 1, value)
    except RuntimeError as e:
        print(f'WARNING: could not add history to {ms}: {e}')


import os

from casacore.tables import table
import numpy as np
import pytest

from ms_helpers import remove_flagged_stations as rfs
from test_concat_with_dummies import make_ms, sb


@pytest.fixture(autouse=True)
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.fixture
def dp3(monkeypatch):
    """
    Record DP3 commands instead of running them; set dp3.returncode to simulate failure
    """

    class FakeDP3:
        commands = []
        returncode = 0

    def system(cmd):
        FakeDP3.commands.append(cmd)
        return FakeDP3.returncode

    monkeypatch.setattr(rfs, 'system', system)
    return FakeDP3


def test_partially_flagged_antenna_is_kept():
    make_ms('obs.ms', sb(0), nant=4, flagged_ants=(1,))
    with table('obs.ms', readonly=False, ack=False) as t:
        flags = t.getcell('FLAG', 0)  # baseline CS000-CS001: unflag one visibility
        flags[0, 0] = False
        t.putcell('FLAG', 0, flags)
    assert rfs.get_flagged_antennas('obs.ms') == []


def test_no_flagged_antennas_no_dp3(dp3, capsys):
    make_ms('obs.ms', sb(0))
    rfs.remove_flagged_antennas('obs.ms')
    assert dp3.commands == []
    assert 'No flagged antennas for obs.ms' in capsys.readouterr().out


@pytest.mark.parametrize('msout, expected', [(None, 'flagged_obs.ms'), ('out.ms', 'out.ms')])
def test_no_flagged_antennas_still_writes_msout(dp3, msout, expected):
    make_ms('obs.ms', sb(0))
    rfs.remove_flagged_antennas('obs.ms', msout=msout)
    with table('obs.ms', ack=False) as a, table(expected, ack=False) as b:
        assert np.array_equal(a.getcol('FLAG'), b.getcol('FLAG'))
        assert a.nrows() == b.nrows()


def test_no_flagged_antennas_existing_msout(dp3):
    make_ms('obs.ms', sb(0))
    os.makedirs('out.ms')
    with pytest.raises(SystemExit, match='already exists'):
        rfs.remove_flagged_antennas('obs.ms', msout='out.ms')


def test_no_flagged_antennas_overwrite_keeps_input(dp3):
    make_ms('obs.ms', sb(0))
    rfs.remove_flagged_antennas('obs.ms', overwrite=True)
    assert sorted(os.listdir('.')) == ['obs.ms']


def test_removes_flagged_antennas(dp3):
    make_ms('obs.ms', sb(0), nant=4, flagged_ants=(0, 3))
    rfs.remove_flagged_antennas('obs.ms')
    cmd = dp3.commands[0].split()
    assert 'msin=obs.ms' in cmd and 'msout=flagged_obs.ms' in cmd
    assert 'filter.baseline=!CS000HBA0,CS003HBA0' in cmd


def test_dp3_failure_keeps_input_when_overwriting(dp3):
    make_ms('obs.ms', sb(0), flagged_ants=(0,))
    dp3.returncode = 1
    with pytest.raises(SystemExit, match='DP3 failed'):
        rfs.remove_flagged_antennas('obs.ms', overwrite=True)
    assert os.path.isdir('obs.ms')


def test_msout_and_overwrite_exclusive(dp3):
    make_ms('obs.ms', sb(0))
    with pytest.raises(SystemExit):
        rfs.remove_flagged_antennas('obs.ms', msout='out.ms', overwrite=True)

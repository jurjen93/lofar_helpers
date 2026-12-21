import os
import sys

import numpy as np
import pytest
import tables

from conftest import add_soltab
from ms_helpers import applycal

SOURCE_DTYPE = [('name', 'S128'), ('dir', '<f4', (2,))]


def make_h5(path, soltabs, coord=(np.radians(350.0), np.radians(-30.0))):
    """
    Single-direction h5parm; soltabs is a list of (name, axes, shape) tuples
    """

    with tables.open_file(path, 'w') as h5:
        ss = h5.create_group('/', 'sol000', title='solset')
        h5.create_table(ss, 'source', np.array([(b'Dir00', coord)], dtype=SOURCE_DTYPE))
        for name, axes, shape in soltabs:
            add_soltab(h5, ss, name, axes, shape, np.float64, ['Dir00'] if 'dir' in axes else None)
    return str(path)


def option(cmd, key):
    values = [c.split('=', 1)[1] for c in cmd if c.split('=', 1)[0] == key]
    assert len(values) == 1, f'{key} given {len(values)} times'
    return values[0]


@pytest.fixture
def scalar_h5(tmp_path):
    return make_h5(tmp_path / 'scalar.h5', [('phase000', ['time', 'freq', 'ant', 'dir'], (2, 3, 2, 1))])


@pytest.fixture
def diagonal_h5(tmp_path):
    return make_h5(tmp_path / 'diag.h5', [('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 2)),
                                          ('amplitude000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 2))])


@pytest.fixture
def fulljones_h5(tmp_path):
    return make_h5(tmp_path / 'fulljones.h5', [('amplitude000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 4)),
                                               ('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 4))])


@pytest.fixture
def delay_and_diagonal_h5(tmp_path):
    # soltabs are listed alphabetically, so the first one (delay000) has no pol axis
    return make_h5(tmp_path / 'delay_diag.h5', [('delay000', ['time', 'ant', 'dir'], (2, 2, 1)),
                                                ('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 2))])


def test_scalar_solutions(scalar_h5):
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[scalar_h5]).cmd
    assert option(cmd, 'steps') == '[ac0_0]'
    assert option(cmd, 'ac0_0.correction') == 'phase000'
    assert option(cmd, 'msin') == os.path.abspath('obs.ms')
    assert option(cmd, 'msout.datacolumn') == 'CORRECTED_DATA'


def test_diagonal_solutions_add_beam_with_valid_direction(diagonal_h5):
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[diagonal_h5]).cmd
    assert option(cmd, 'steps') == '[beam_dir_0,ac0_0,ac1_0,beam_center_0]'
    # RA wrapped to [0, 360), declination kept negative
    assert option(cmd, 'beam_dir_0.direction') == '[350.0deg,-30.0deg]'


def test_polarization_detected_from_any_soltab(delay_and_diagonal_h5):
    with tables.open_file(delay_and_diagonal_h5) as h5:
        assert list(h5.root.sol000._v_groups)[0] == 'delay000'
    assert applycal.ApplyCal.poldim_num(delay_and_diagonal_h5) == 2
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[delay_and_diagonal_h5]).cmd
    assert option(cmd, 'steps') == '[beam_dir_0,ac0_0,ac1_0,beam_center_0]'


def test_fulljones(fulljones_h5):
    assert applycal.ApplyCal.poldim_num(fulljones_h5) == 4
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[fulljones_h5]).cmd
    assert option(cmd, 'steps') == '[beam_dir_0,ac_0,beam_center_0]'
    assert option(cmd, 'ac_0.correction') == 'fulljones'


def test_multiple_h5s_numbered(scalar_h5, diagonal_h5):
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[scalar_h5, diagonal_h5]).cmd
    assert option(cmd, 'steps') == '[ac0_0,beam_dir_1,ac0_1,ac1_1,beam_center_1]'


@pytest.mark.parametrize('bitrate, expected', [(10, '10'), (0, '0'), (-1, None)])
def test_bitrate(scalar_h5, bitrate, expected):
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[scalar_h5], bitrate=bitrate).cmd
    if expected is None:
        assert not any(c.startswith('msout.storagemanager') for c in cmd)
    else:
        assert option(cmd, 'msout.storagemanager') == 'dysco'
        assert option(cmd, 'msout.storagemanager.databitrate') == expected


def test_new_ms_has_no_output_column(scalar_h5):
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[scalar_h5], msout='out.ms').cmd
    assert option(cmd, 'msout') == 'out.ms'
    assert not any(c.startswith('msout.datacolumn') for c in cmd)


def test_run_without_shell(scalar_h5, tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(applycal, 'call', lambda cmd, **kwargs: calls.append((cmd, kwargs)) or 0)
    ms = str(tmp_path / 'my obs.ms')
    applycal.ApplyCal(msin=ms, h5s=[scalar_h5]).run()
    cmd, kwargs = calls[0]
    assert isinstance(cmd, list) and not kwargs.get('shell')
    assert f'msin={ms}' in cmd  # path with a space stays one argument


def test_run_failure_raises(scalar_h5, monkeypatch):
    monkeypatch.setattr(applycal, 'call', lambda cmd, **kwargs: 1)
    with pytest.raises(Exception):
        applycal.ApplyCal(msin='obs.ms', h5s=[scalar_h5]).run()


@pytest.fixture
def ran(monkeypatch):
    """
    Collect (msin, msout) of every DP3 run started by main()
    """

    runs = []
    monkeypatch.setattr(applycal.ApplyCal, 'run', lambda self: runs.append((option(self.cmd, 'msin'), option(self.cmd, 'msout'))))
    return runs


@pytest.mark.parametrize('msout_arg, expected', [
    ([], [('a.ms', 'applycal_a.ms'), ('b.ms', 'applycal_b.ms')]),
    (['--msout', '.'], [('a.ms', '.'), ('b.ms', '.')]),
])
def test_main_runs_every_ms(scalar_h5, ran, monkeypatch, msout_arg, expected):
    monkeypatch.setattr(sys, 'argv', ['applycal', '--msin', 'a.ms', 'b.ms', '--h5', scalar_h5] + msout_arg)
    applycal.main()
    assert ran == [(os.path.abspath(ms), out) for ms, out in expected]


@pytest.mark.parametrize('msout_arg, expected', [([], '.'), (['--msout', 'out.ms'], 'out.ms')])
def test_main_single_ms(scalar_h5, ran, monkeypatch, msout_arg, expected):
    monkeypatch.setattr(sys, 'argv', ['applycal', '--msin', 'a.ms', '--h5', scalar_h5] + msout_arg)
    applycal.main()
    assert ran == [(os.path.abspath('a.ms'), expected)]


@pytest.mark.parametrize('argv', [
    ['--msin', 'a.ms', 'b.ms', '--h5', 'H5', '--msout', 'out.ms'],
    ['--msin', 'a.ms', 'b.ms', '--h5', 'H5', 'H5'],
    ['--h5', 'H5'],
])
def test_main_invalid_arguments(scalar_h5, ran, monkeypatch, argv):
    monkeypatch.setattr(sys, 'argv', ['applycal'] + [scalar_h5 if a == 'H5' else a for a in argv])
    with pytest.raises(SystemExit):
        applycal.main()
    assert ran == []


def test_skips_soltabs_dp3_cannot_apply(tmp_path, capsys):
    # facetselfcal-style merged h5parm with an error000 soltab
    h5 = make_h5(tmp_path / 'merged.h5', [('amplitude000', ['time', 'freq', 'ant', 'dir'], (2, 3, 2, 1)),
                                          ('error000', ['time', 'ant', 'dir', 'freq'], (2, 2, 1, 3)),
                                          ('phase000', ['time', 'freq', 'ant', 'dir'], (2, 3, 2, 1))])
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[h5]).cmd
    assert option(cmd, 'steps') == '[ac0_0,ac1_0]'
    assert [c.split('=', 1)[1] for c in cmd if '.correction=' in c] == ['amplitude000', 'phase000']
    assert "skipping error000 in merged.h5: DP3 cannot apply soltab type 'error'" in capsys.readouterr().out


@pytest.mark.parametrize('title', ['tec', 'delay', 'clock', 'rotationmeasure', 'scalarphase'])
def test_applies_other_dp3_types(tmp_path, title, capsys):
    h5 = make_h5(tmp_path / 'other.h5', [(f'{title}000', ['time', 'ant', 'dir'], (2, 2, 1))])
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[h5]).cmd
    assert option(cmd, 'ac0_0.correction') == f'{title}000'
    assert 'WARNING' not in capsys.readouterr().out


def test_fulljones_warns_about_skipped_soltabs(tmp_path, capsys):
    h5 = make_h5(tmp_path / 'fj_tec.h5', [('amplitude000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 4)),
                                          ('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 3, 2, 1, 4)),
                                          ('tec000', ['time', 'ant', 'dir'], (2, 2, 1))])
    cmd = applycal.ApplyCal(msin='obs.ms', h5s=[h5]).cmd
    assert option(cmd, 'steps') == '[beam_dir_0,ac_0,beam_center_0]'
    assert 'fj_tec.h5 is applied as fulljones (amplitude000 and phase000), skipping tec000' in capsys.readouterr().out


def test_fulljones_without_other_soltabs_no_warning(fulljones_h5, capsys):
    applycal.ApplyCal(msin='obs.ms', h5s=[fulljones_h5])
    assert 'WARNING' not in capsys.readouterr().out

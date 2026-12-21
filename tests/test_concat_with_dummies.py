import os
import sys

from casacore.tables import default_ms, table
import numpy as np
import pytest

from ms_helpers import concat_with_dummies as cwd
from ms_helpers.remove_flagged_stations import get_flagged_antennas

SUBBAND = 195312.5  # LOFAR subband width in Hz


def sb(i):
    return 120e6 + i * SUBBAND


def make_ms(name, f0, nchan=16, width=SUBBAND / 16, phase_dir=(1.0, 0.5), flagged_ants=(), nant=3, chan_width=True):
    """
    Minimal MeasurementSet: SPECTRAL_WINDOW, FIELD, ANTENNA and a main table with all baselines and FLAG
    """

    t = default_ms(name)
    t.close()
    with table(name + '::SPECTRAL_WINDOW', readonly=False, ack=False) as sw:
        sw.addrows(1)
        sw.putcell('CHAN_FREQ', 0, f0 + width * np.arange(nchan))
        sw.putcell('NUM_CHAN', 0, nchan)
        if chan_width:
            sw.putcell('CHAN_WIDTH', 0, np.full(nchan, width))
    with table(name + '::FIELD', readonly=False, ack=False) as f:
        f.addrows(1)
        f.putcell('PHASE_DIR', 0, np.array([phase_dir]))
    with table(name + '::ANTENNA', readonly=False, ack=False) as a:
        a.addrows(nant)
        a.putcol('NAME', [f'CS00{i}HBA0' for i in range(nant)])
    baselines = [(i, j) for i in range(nant) for j in range(i + 1, nant)]
    with table(name, readonly=False, ack=False) as m:
        m.addrows(len(baselines))
        m.putcol('ANTENNA1', np.array([b[0] for b in baselines]))
        m.putcol('ANTENNA2', np.array([b[1] for b in baselines]))
        for row, (i, j) in enumerate(baselines):
            m.putcell('FLAG', row, np.full((nchan, 4), i in flagged_ants or j in flagged_ants))
    return name


@pytest.fixture(autouse=True)
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def ordered(mss, **kwargs):
    nogaps = cwd.fill_freq_gaps(mss, make_dummies=kwargs.pop('make_dummies', True), output_name='order.txt', **kwargs)
    return open('order.txt').read().split(), nogaps


def parsets(mss, **kwargs):
    names = cwd.make_parset(mss, **{**dict(data_column='DATA', bitrate=10), **kwargs})
    return {name: dict(line.split('=', 1) for line in open(name).read().splitlines()) for name in names}


# frequency order and gaps

def test_orders_by_frequency_not_name():
    mss = [make_ms(f'SB{i}.ms', sb(i)) for i in (12, 8, 10, 9)]
    assert ordered(mss) == (['SB8.ms', 'SB9.ms', 'SB10.ms', 'dummy_0', 'SB12.ms'], False)


def test_no_gaps():
    mss = [make_ms(f'SB{i:03d}.ms', sb(i)) for i in range(4)]
    assert ordered(mss) == (mss, True)


def test_multiple_gaps():
    mss = [make_ms(f'SB{i:03d}.ms', sb(i)) for i in (0, 1, 3, 4, 7, 8)]
    assert ordered(mss)[0] == ['SB000.ms', 'SB001.ms', 'dummy_0', 'SB003.ms', 'SB004.ms', 'dummy_1', 'dummy_2', 'SB007.ms', 'SB008.ms']


@pytest.mark.parametrize('chan_width', [True, False])
def test_one_channel_per_ms(chan_width):
    mss = [make_ms(f'SB{i:03d}.ms', sb(i), nchan=1, width=SUBBAND, chan_width=chan_width) for i in (0, 1, 3, 4, 5)]
    assert ordered(mss) == (['SB000.ms', 'SB001.ms', 'dummy_0', 'SB003.ms', 'SB004.ms', 'SB005.ms'], False)


@pytest.mark.parametrize('nchan', [3, 5, 7])
def test_channel_width_not_exact_in_binary(nchan):
    mss = [make_ms(f'SB{i:03d}.ms', sb(i), nchan=nchan, width=SUBBAND / nchan) for i in range(6)]
    assert ordered(mss) == (mss, True)


def test_different_channel_widths_no_gap():
    mss = [make_ms('SB000.ms', sb(0)), make_ms('SB001.ms', sb(1), nchan=8, width=SUBBAND / 8), make_ms('SB002.ms', sb(2))]
    assert ordered(mss) == (mss, True)


def test_same_subband_twice_exits():
    mss = [make_ms('SB000.ms', sb(0)), make_ms('SB001.ms', sb(1)), make_ms('SB001_copy.ms', sb(1))]
    with pytest.raises(SystemExit, match='overlap'):
        ordered(mss)


def test_gaps_without_dummies(capsys):
    mss = [make_ms(f'SB{i:03d}.ms', sb(i)) for i in (0, 2)]
    assert ordered(mss, make_dummies=False) == (mss, False)
    assert 'Gap between SB000.ms and SB002.ms' in capsys.readouterr().out


def test_only_basename(workdir):
    os.mkdir('data')
    mss = [make_ms(f'data/SB{i:03d}.ms', sb(i)) for i in (0, 2)]
    assert ordered(mss, only_basename=True)[0] == ['SB000.ms', 'dummy_0', 'SB002.ms']


# parsets

def test_parset_content():
    mss = [make_ms(f'SB{i:03d}.ms', sb(i)) for i in (0, 1, 3)]
    p = parsets(mss, concat_name='out.ms', time_avg=2, freq_avg=5, bitrate=0)
    assert list(p) == ['out.parset']
    p = p['out.parset']
    assert p['msin'] == '[SB000.ms, SB001.ms, dummy_0, SB003.ms]'
    assert p['msout'] == 'out.ms'
    assert p['msout.storagemanager.databitrate'] == '0'
    assert p['avg.freqstep'] == '4'  # largest divider of 16 up to 5
    assert p['steps'] == '[avg]'


def test_multiple_phase_centres_with_msout():
    mss = [make_ms(f'A_SB{i:03d}.ms', sb(i), phase_dir=(1.0, 0.5)) for i in range(2)] + \
          [make_ms(f'B_SB{i:03d}.ms', sb(i), phase_dir=(1.1, 0.5)) for i in range(2)]
    p = parsets(mss, concat_name='out.ms')
    assert {name: (v['msin'], v['msout']) for name, v in p.items()} == {
        'out_0.parset': ('[A_SB000.ms, A_SB001.ms]', 'out_0.ms'),
        'out_1.parset': ('[B_SB000.ms, B_SB001.ms]', 'out_1.ms'),
    }


def test_multiple_phase_centres_same_default_name(workdir):
    os.mkdir('a')
    os.mkdir('b')
    mss = [make_ms(f'a/target_{120 + i}MHz.ms', sb(i), phase_dir=(1.0, 0.5)) for i in range(2)] + \
          [make_ms(f'b/target_{120 + i}MHz.ms', sb(i), phase_dir=(1.1, 0.5)) for i in range(2)]
    p = parsets(mss)
    assert sorted(v['msout'] for v in p.values()) == ['target.concat.ms', 'target_1.concat.ms']


@pytest.mark.parametrize('msout, parset', [('concat_out', 'concat_out.parset'), ('data.mssel.ms', 'data.mssel.parset'), ('out.MS', 'out.parset')])
def test_parset_name_never_equals_output(msout, parset):
    mss = [make_ms(f'SB{i:03d}.ms', sb(i)) for i in range(2)]
    p = parsets(mss, concat_name=msout)
    assert list(p) == [parset]
    assert p[parset]['msout'] == msout


@pytest.mark.parametrize('names, expected', [
    (['facet_03-L123456_120MHz.ms', 'facet_03-L123456_121MHz.ms'], 'facet_03-L123456.concat.ms'),
    (['target_120MHz.ms', 'target_121MHz.ms'], 'target.concat.ms'),
    (['L123456_SB000_uv.MS', 'L123456_SB001_uv.MS'], 'L123456_uv.concat.ms'),
])
def test_default_names(names, expected):
    mss = [make_ms(n, sb(i)) for i, n in enumerate(names)]
    p = parsets(mss)
    assert [v['msout'] for v in p.values()] == [expected]
    assert list(p) == [expected.replace('.concat.ms', '.parset')]


@pytest.mark.parametrize('kwargs', [dict(freq_avg=0), dict(time_avg=2, time_res=8.0), dict(freq_avg=2, freq_res='48kHz')])
def test_invalid_averaging(kwargs):
    mss = [make_ms(f'SB{i:03d}.ms', sb(i)) for i in range(2)]
    with pytest.raises(SystemExit):
        parsets(mss, concat_name='out.ms', **kwargs)


# flagged stations

def test_station_flagged_in_some_ms_is_kept():
    mss = [make_ms('SB000.ms', sb(0), flagged_ants=(2,)), make_ms('SB001.ms', sb(1)), make_ms('SB002.ms', sb(2), flagged_ants=(1,))]
    assert get_flagged_antennas(mss) == []
    assert 'filter.baseline' not in parsets(mss, concat_name='out.ms', remove_flagged_station=True)['out.parset']


@pytest.mark.parametrize('chunksize', [1, 2, 100000])
def test_station_flagged_in_all_ms_is_removed(chunksize):
    mss = [make_ms(f'SB{i:03d}.ms', sb(i), flagged_ants=(2,), nant=4) for i in range(2)]
    assert get_flagged_antennas(mss, chunksize=chunksize) == ['CS002HBA0']
    p = parsets(mss, concat_name='out.ms', remove_flagged_station=True)['out.parset']
    assert p['filter.baseline'] == '!CS002HBA0' and p['steps'] == '[filter]'


def test_get_flagged_antennas_single_ms_name():
    make_ms('SB000.ms', sb(0), flagged_ants=(0, 2), nant=4)
    assert get_flagged_antennas('SB000.ms') == ['CS000HBA0', 'CS002HBA0']


def test_get_largest_divider():
    assert cwd.get_largest_divider(16, 6) == 4
    assert cwd.get_largest_divider(7, 7) == 1


# command line

def test_main_runs_dp3_per_parset(monkeypatch):
    for i in range(2):
        make_ms(f'SB{i:03d}.ms', sb(i))
    calls = []
    monkeypatch.setattr(cwd.subprocess, 'run', lambda cmd, **kw: calls.append(cmd) or type('R', (), {'returncode': 0})())
    monkeypatch.setattr(sys, 'argv', ['concat_with_dummies', '--msin', 'SB000.ms', 'SB001.ms', '--msout', 'out.ms', '--time_res', '8.05'])
    cwd.main()
    assert len(calls) == 1 and calls[0][:2] == ['DP3', 'out.parset']
    assert parsets(['SB000.ms', 'SB001.ms'], concat_name='out.ms', time_res=8.05)['out.parset']['avg.timeresolution'] == '8.05'


def test_main_dp3_failure_exits(monkeypatch):
    for i in range(2):
        make_ms(f'SB{i:03d}.ms', sb(i))
    monkeypatch.setattr(cwd.subprocess, 'run', lambda cmd, **kw: type('R', (), {'returncode': 1})())
    monkeypatch.setattr(sys, 'argv', ['concat_with_dummies', '--msin', 'SB000.ms', 'SB001.ms', '--msout', 'out.ms'])
    with pytest.raises(SystemExit, match='DP3 failed for out.parset'):
        cwd.main()


def test_main_only_parset(monkeypatch):
    make_ms('SB000.ms', sb(0))
    monkeypatch.setattr(cwd.subprocess, 'run', lambda *a, **kw: pytest.fail('DP3 should not run'))
    monkeypatch.setattr(sys, 'argv', ['concat_with_dummies', '--msin', 'SB000.ms', '--msout', 'out.ms', '--make_only_parset'])
    cwd.main()
    assert os.path.exists('out.parset')


def test_main_requires_msin(monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['concat_with_dummies', '--msout', 'out.ms'])
    with pytest.raises(SystemExit):
        cwd.main()

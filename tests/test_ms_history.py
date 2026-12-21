import sys

from casacore.tables import table
import pytest

from fits_helpers.image_utils.history import history_line, lofar_helpers_info
from ms_helpers import concat_with_dummies as cwd
from ms_helpers import ms_flagger
from ms_helpers import remove_flagged_stations as rfs
from ms_helpers.ms_history import add_ms_history
from test_concat_with_dummies import make_ms, sb


@pytest.fixture(autouse=True)
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def history(ms):
    with table(f'{ms}::HISTORY', ack=False) as t:
        return [t.getcell('MESSAGE', i) for i in range(t.nrows())], [t.getcell('APPLICATION', i) for i in range(t.nrows())]


def test_add_ms_history():
    make_ms('obs.ms', sb(0))
    add_ms_history('obs.ms', 'applycal', ['applycal', '--msin', 'obs.ms', '--h5', 'my sols.h5'])
    add_ms_history('obs.ms', 'applycal', ['applycal', '--msin', 'obs.ms', '--h5', 'b.h5'])
    messages, apps = history('obs.ms')
    assert messages == [f"{history_line('applycal')}: applycal --msin obs.ms --h5 'my sols.h5'",
                        f"{history_line('applycal')}: applycal --msin obs.ms --h5 b.h5"]
    assert apps == ['lofar_helpers'] * 2
    assert f'lofar_helpers {lofar_helpers_info()[0]}' in messages[0]
    with table('obs.ms::HISTORY', ack=False) as t, table('obs.ms', ack=False) as m:
        assert t.getcell('CLI_COMMAND', 0) == ["applycal --msin obs.ms --h5 'my sols.h5'"]
        version, author = lofar_helpers_info()
        assert t.getcell('APP_PARAMS', 0) == [f'version={version}', f'author={author}']
        assert abs(t.getcell('TIME', 0) - m.getcell('TIME', 0)) < 1e10  # MJD seconds, like the MS


def test_add_ms_history_missing_ms(capsys):
    add_ms_history('nothere.ms', 'applycal', ['x'])
    assert 'WARNING: could not add history to nothere.ms' in capsys.readouterr().out


def test_remove_flagged_stations_history_when_copied(monkeypatch):
    make_ms('obs.ms', sb(0))
    monkeypatch.setattr(sys, 'argv', ['remove_flagged_stations.py', 'obs.ms', '--msout', 'out.ms'])
    rfs.main()
    assert history('obs.ms')[0] == []
    assert history('out.ms')[0] == [f"{history_line('remove_flagged_stations')}: remove_flagged_stations.py obs.ms --msout out.ms"]


def test_concat_history_on_output(monkeypatch):
    for i in (0, 1):
        make_ms(f'SB00{i}.ms', sb(i))

    def fake_dp3(cmd):
        make_ms(cwd.parset_msout(cmd[1]), sb(0))
        return type('R', (), {'returncode': 0})

    monkeypatch.setattr(cwd.subprocess, 'run', fake_dp3)
    monkeypatch.setattr(sys, 'argv', ['concat_with_dummies', '--msin', 'SB000.ms', 'SB001.ms', '--msout', 'out.ms'])
    cwd.main()
    assert history('out.ms')[0] == [f"{history_line('concat_with_dummies')}: concat_with_dummies --msin SB000.ms SB001.ms --msout out.ms"]


@pytest.mark.parametrize('returncode', [0, 1])
def test_ms_flagger_history(monkeypatch, capsys, returncode):
    make_ms('obs.ms', sb(0))

    def fake_dp3(cmd):
        if returncode == 0:
            make_ms('flagged_obs.ms', sb(0))
        return returncode

    monkeypatch.setattr(ms_flagger, 'system', fake_dp3)
    monkeypatch.setattr(sys, 'argv', ['ms_flagger.py', '--ms', 'obs.ms', '--ant', 'CS001HBA0', '--freqrange', '120-130'])
    ms_flagger.main()
    assert history('obs.ms')[0] == []
    if returncode == 0:
        assert history('flagged_obs.ms')[0] == [f"{history_line('ms_flagger')}: ms_flagger.py --ms obs.ms --ant CS001HBA0 --freqrange 120-130"]
    else:
        assert 'ERROR: DP3 failed for obs.ms' in capsys.readouterr().out

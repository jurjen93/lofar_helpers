import os
import sys

import numpy as np
import pytest
from scipy.constants import speed_of_light
import tables

from conftest import SOURCES, add_soltab, axis_values
from h5_helpers import close_h5, h5_flagger, make_template_h5, overwrite_table, pol_phase_rot, split_h5

DIRS = ['Dir00', 'Dir01', 'Dir02']


def make_h5(path, soltabs, sources=SOURCES, solsets=('sol000',)):
    """
    Write a synthetic h5parm; soltabs maps solset name to a list of add_soltab argument tuples
    """

    with tables.open_file(path, 'w') as h5:
        for ssname in solsets:
            ss = h5.create_group('/', ssname, title='solset')
            ss._v_attrs['h5parm_version'] = '1.0'
            h5.create_table(ss, 'source', sources, title='Source names and directions')
            h5.create_table(ss, 'antenna', np.array([(f'ANT{i:02d}'.encode(), [1., 2., 3.]) for i in range(3)],
                                                    dtype=[('name', 'S16'), ('position', '<f4', (3,))]))
            for args in soltabs.get(ssname, []):
                add_soltab(h5, ss, *args)
    return path


def axes_consistent(st):
    axes = st.val.attrs['AXES'].decode().split(',')
    return st.val.shape == st.weight.shape == tuple(len(st._f_get_child(a)) for a in axes)


# close_h5

def test_force_close_matches_relative_and_absolute_path(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    make_h5('a.h5', {})
    h = tables.open_file('a.h5')
    close_h5.force_close(str(tmp_path / 'a.h5'))
    assert not h.isopen


def test_force_close_all(tmp_path):
    make_h5(tmp_path / 'a.h5', {})
    handles = [tables.open_file(tmp_path / 'a.h5'), tables.open_file(tmp_path / 'a.h5')]
    assert str(tmp_path / 'a.h5') in close_h5.list_opened()
    close_h5.force_close_all()
    assert not any(h.isopen for h in handles)


# h5_flagger

@pytest.mark.parametrize('text, seconds', [('600s', 600), ('4h30m', 16200), ('1.5h', 5400), ('1h2m3s', 3723)])
def test_convert_time(text, seconds):
    assert h5_flagger.convert_input_to_time_seconds(text) == seconds


@pytest.mark.parametrize('text', ['600', '10x', 'h', '5s3'])
def test_convert_time_invalid(text):
    with pytest.raises(SystemExit):
        h5_flagger.convert_input_to_time_seconds(text)


def test_index_range_inclusive():
    values = np.array([0., 10., 20., 30., 40.])
    assert h5_flagger.index_range(values, 10, 30) == slice(1, 4)
    assert h5_flagger.index_range(values, 11, 19) is None


@pytest.fixture
def flag_h5(tmp_path):
    return make_h5(tmp_path / 'flag.h5', {'sol000': [
        ('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (6, 5, 3, 3, 2), np.float64, DIRS),
        ('amplitude000', ['ant', 'dir', 'freq', 'time', 'pol'], (3, 3, 5, 6, 2), np.float32, DIRS),
        ('tec000', ['time', 'ant', 'dir'], (6, 3, 3), np.float64, DIRS),
    ]})


def expected_weights(st, freqrange=None, timerange=None, ant=None):
    """
    Independent reference: zero the weights where every given axis is within its range
    """

    axes = st.weight.attrs['AXES'].decode().split(',')
    keep = np.ones(st.weight.shape, dtype=bool)
    masks = []
    for axis in axes:
        values = st._f_get_child(axis)[:]
        mask = np.ones(len(values), dtype=bool)
        if axis == 'freq' and freqrange:
            mask = (values >= freqrange[0]) & (values <= freqrange[1])
        if axis == 'time' and timerange:
            mask = (values - values.min() >= timerange[0]) & (values - values.min() <= timerange[1])
        if axis == 'ant' and ant:
            mask = values == ant.encode()
        masks.append(mask)
    selected = np.ix_(*masks)
    keep[selected] = False
    return np.where(keep, st.weight[:], 0)


@pytest.mark.parametrize('cli, freqrange, timerange, ant', [
    (['--freqrange', '122-126'], (122e6, 126e6), None, None),
    (['--timerange', '10s-30s'], None, (10, 30), None),
    (['--freqrange', '122-126', '--timerange', '0s-20s', '--ant', 'ANT01'], (122e6, 126e6), (0, 20), 'ANT01'),
])
def test_flagger_flags_inclusive_ranges_any_axis_order(flag_h5, monkeypatch, cli, freqrange, timerange, ant):
    with tables.open_file(flag_h5) as h5:
        expected = {st._v_name: expected_weights(st, freqrange, timerange, ant) for st in h5.root.sol000._v_groups.values()}
    monkeypatch.setattr(sys, 'argv', ['h5_flagger', str(flag_h5)] + cli)
    h5_flagger.main()
    with tables.open_file(flag_h5) as h5:
        for st in h5.root.sol000._v_groups.values():
            if freqrange and st._v_name == 'tec000':
                # no freq axis: left untouched
                assert np.all(st.weight[:] == 100 + np.arange(3)[np.newaxis, np.newaxis, :])
            else:
                np.testing.assert_array_equal(st.weight[:], expected[st._v_name])
                assert (st.weight[:] == 0).any()


def test_flagger_empty_range_changes_nothing(flag_h5, monkeypatch):
    with tables.open_file(flag_h5) as h5:
        before = h5.root.sol000.phase000.weight[:]
    monkeypatch.setattr(sys, 'argv', ['h5_flagger', str(flag_h5), '--freqrange', '200-210'])
    h5_flagger.main()
    with tables.open_file(flag_h5) as h5:
        np.testing.assert_array_equal(h5.root.sol000.phase000.weight[:], before)


def test_flagger_unknown_antenna(flag_h5, monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['h5_flagger', str(flag_h5), '--freqrange', '120-130', '--ant', 'XX999'])
    with pytest.raises(SystemExit, match='XX999'):
        h5_flagger.main()


def test_flagger_needs_range(flag_h5, monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['h5_flagger', str(flag_h5)])
    with pytest.raises(SystemExit):
        h5_flagger.main()


# make_template_h5

@pytest.fixture
def template_input(tmp_path):
    return make_h5(tmp_path / 'in.h5', {'sol000': [
        ('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (40, 8, 3, 3, 2), np.float32, DIRS),
        ('amplitude000', ['ant', 'dir', 'time', 'freq', 'pol'], (3, 3, 40, 8, 2), np.float16, DIRS),
        ('phase001', ['time', 'freq', 'ant', 'pol'], (40, 8, 3, 2), np.float64),
    ]})


def test_make_template(template_input, tmp_path):
    out = tmp_path / 'template.h5'
    make_template_h5.Template(str(template_input), str(out)).make_template([1.2, 0.8])
    assert out.exists() and not (tmp_path / 'template.h5.tmp').exists()

    with tables.open_file(out) as h5, tables.open_file(template_input) as h5_in:
        ss = h5.root.sol000
        assert ss.source[:]['name'].tolist() == [b'Dir00']
        np.testing.assert_allclose(ss.source[0]['dir'], [1.2, 0.8], rtol=1e-6)
        for name, value in (('phase000', 0), ('amplitude000', 1), ('phase001', 0)):
            st, st_in = ss._f_get_child(name), h5_in.get_node(f'/sol000/{name}')
            assert st.val.dtype == st_in.val.dtype
            assert st.val.attrs['AXES'] == st_in.val.attrs['AXES']
            assert np.all(st.val[:] == value) and np.all(st.weight[:] == 1)
            assert axes_consistent(st)
            if 'dir' in st:
                assert st.dir[:].tolist() == [b'Dir00']
            else:
                assert st.val.shape == st_in.val.shape


def test_make_template_without_repack_tool(template_input, tmp_path, monkeypatch):
    monkeypatch.setattr(make_template_h5.shutil, 'which', lambda name: None)
    out = tmp_path / 'template.h5'
    make_template_h5.Template(str(template_input), str(out)).make_template()
    with tables.open_file(out) as h5:
        assert h5.root.sol000.phase000.val.shape[3] == 1


@pytest.mark.parametrize('text, expected', [('[1.2,3.1]', [1.2, 3.1]), ('1.2,3.1', [1.2, 3.1]), ('[[1,2],[3,4]]', [[1, 2], [3, 4]])])
def test_parse_float_list(text, expected):
    assert make_template_h5.parse_float_list(text) == expected


# overwrite_table

@pytest.fixture
def simple_h5(tmp_path):
    return make_h5(tmp_path / 'simple.h5', {'sol000': [('phase000', ['time', 'freq', 'ant', 'dir'], (2, 2, 3, 3), np.float64, DIRS)]})


def test_overwrite_source_and_antenna(simple_h5):
    overwrite_table.overwrite_table(str(simple_h5), 'source', [(b'DirA', [0.5, 1.0]), (b'DirB', [0.6, 1.1])])
    overwrite_table.overwrite_table(str(simple_h5), 'antenna', [(b'CS001HBA0', [1., 2., 3.])])
    with tables.open_file(simple_h5) as h5:
        assert h5.root.sol000.source[:]['name'].tolist() == [b'DirA', b'DirB']
        np.testing.assert_allclose(h5.root.sol000.source[1]['dir'], [0.6, 1.1], rtol=1e-6)
        assert h5.root.sol000.antenna[:]['name'].tolist() == [b'CS001HBA0']


def test_overwrite_invalid_table_leaves_file_intact(simple_h5):
    with pytest.raises(SystemExit):
        overwrite_table.overwrite_table(str(simple_h5), 'phase000', [])
    with tables.open_file(simple_h5) as h5:
        assert 'phase000' in h5.root.sol000


# pol_phase_rot

@pytest.fixture
def circular_h5(tmp_path):
    return make_h5(tmp_path / 'circ.h5', {'sol000': [
        ('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (5, 4, 3, 3, 2), np.float64, DIRS),
        ('amplitude000', ['time', 'freq', 'ant', 'dir', 'pol'], (5, 4, 3, 3, 2), np.float64, DIRS),
    ]})


def test_pol_phase_rot_template_is_consistent(circular_h5, tmp_path):
    p = pol_phase_rot.PhaseRotate(str(circular_h5), str(tmp_path / 'out.h5'))
    p.make_template()
    p.h5.close()
    with tables.open_file(tmp_path / 'out.h5') as h5:
        for st in (h5.root.sol000.phase000, h5.root.sol000.amplitude000):
            assert axes_consistent(st)
            assert st.val.shape == (1, 4, 3, 3, 4)
            assert st.pol[:].tolist() == [b'XX', b'XY', b'YX', b'YY']
        assert np.all(h5.root.sol000.phase000.val[:] == 0)
        np.testing.assert_array_equal(h5.root.sol000.amplitude000.val[0, 0, 0, 0], [1, 0, 0, 1])


def test_pol_phase_rot_rotation(circular_h5, tmp_path, monkeypatch):
    intercept, rm = 0.4, 1.5
    monkeypatch.setattr(sys, 'argv', ['pol_phase_rot', '--h5_in', str(circular_h5), '--h5_out', str(tmp_path / 'out.h5'),
                                      '--intercept', str(intercept), '--RM', str(rm)])
    pol_phase_rot.main()

    freqs = axis_values('freq', 4)
    rho = (intercept + rm * (speed_of_light / freqs) ** 2)[:, None, None]
    # diag(e^(i rho), 1) in the circular basis, converted to the linear basis
    expected = np.stack([(np.exp(1j * rho) + 1) / 2, 1j * (np.exp(1j * rho) - 1) / 2,
                         -1j * (np.exp(1j * rho) - 1) / 2, (np.exp(1j * rho) + 1) / 2], axis=-1)
    with tables.open_file(tmp_path / 'out.h5') as h5:
        gain = h5.root.sol000.amplitude000.val[0] * np.exp(1j * h5.root.sol000.phase000.val[0])
        assert axes_consistent(h5.root.sol000.phase000)
    # same rotation for every antenna and direction
    np.testing.assert_allclose(gain, np.broadcast_to(expected, gain.shape), atol=1e-12)


def test_pol_phase_rot_needs_amplitude(tmp_path):
    inp = make_h5(tmp_path / 'phase_only.h5', {'sol000': [('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (2, 4, 3, 3, 2), np.float64, DIRS)]})
    p = pol_phase_rot.PhaseRotate(str(inp), str(tmp_path / 'out.h5'))
    with pytest.raises(ValueError, match='amplitude000'):
        p.make_template(polrot=True)
        p.rotate(0.1, 0.0)
    p.h5.close()


# split_h5

@pytest.fixture
def split_input(tmp_path):
    # dir axes are stored in a different order than the source table, and differently per soltab
    return make_h5(tmp_path / 'multi.h5', {
        'sol000': [('phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (4, 3, 3, 3, 2), np.float64, ['Dir02', 'Dir00', 'Dir01']),
                   ('amplitude000', ['dir', 'time', 'ant', 'freq'], (3, 4, 3, 3), np.float16, ['Dir01', 'Dir02', 'Dir00'])],
        'sol001': [('tec000', ['ant', 'time', 'dir'], (3, 4, 3), np.float32, ['Dir00', 'Dir01', 'Dir02']),
                   ('clock000', ['ant', 'time'], (3, 4), np.float64)],
    }, solsets=('sol000', 'sol001'))


@pytest.mark.parametrize('idx', [0, 1, 2])
def test_split_h5_idx(split_input, tmp_path, idx):
    out = tmp_path / 'out.h5'
    split_h5.split_h5_idx(str(split_input), str(out), idx)
    with tables.open_file(out) as h5:
        for st in (h5.root.sol000.phase000, h5.root.sol000.amplitude000, h5.root.sol001.tec000):
            assert np.all(st.val[:] == idx) and np.all(st.weight[:] == 100 + idx)
            assert st.dir[:].tolist() == [b'Dir00']
            assert axes_consistent(st)
        assert h5.root.sol001.clock000.val.shape == (3, 4)
        for ss in (h5.root.sol000, h5.root.sol001):
            assert ss.source[:]['name'].tolist() == [b'Dir00']
            np.testing.assert_allclose(ss.source[0]['dir'], SOURCES[idx]['dir'])
            assert ss._v_attrs['h5parm_version'] == '1.0'


def test_split_multidir(split_input, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    split_h5.split_multidir(str(split_input))
    for idx, name in enumerate(DIRS):
        with tables.open_file(tmp_path / f'{name}.h5') as h5:
            assert np.all(h5.root.sol000.phase000.val[:] == idx)


def test_split_multidir_reports_failures(split_input, tmp_path, monkeypatch):
    with tables.open_file(split_input, 'r+') as h5:
        st = h5.root.sol000.phase000
        st.dir._f_remove()
        h5.create_array(st, 'dir', np.array([b'Dir02', b'DirXX', b'Dir01'], dtype='S128'))
    monkeypatch.chdir(tmp_path)
    with pytest.raises(RuntimeError, match='Dir00'):
        split_h5.split_multidir(str(split_input))
    assert os.path.exists(tmp_path / 'Dir01.h5')

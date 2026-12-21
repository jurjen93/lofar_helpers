import sys

import numpy as np
import pytest
import tables

from h5_helpers.find_closest_h5 import closest_index, main, parse_directions, write_closest_h5

SOURCE_DTYPE = [('name', 'S128'), ('dir', '<f4', (2,))]
SOURCES = np.array([(b'Dir00', [0.10, 1.00]), (b'Dir01', [0.20, 1.05]), (b'Dir02', [6.25, 1.10])], dtype=SOURCE_DTYPE)


def add_soltab(h5, ss, name, axes, shape, dtype, dir_order, filters=None):
    st = h5.create_group(ss, name, title=name.rstrip('0123456789'))
    for ax, n in zip(axes, shape):
        values = np.array(dir_order, dtype='S128') if ax == 'dir' else np.arange(n, dtype=float)
        h5.create_array(st, ax, values)
    dir_axis = axes.index('dir')
    for kind, offset in (('val', 0), ('weight', 100)):
        # value encodes the direction name, so the selected direction can be checked
        dir_values = np.array([int(d[-2:]) for d in dir_order], dtype=float) + offset
        data = np.broadcast_to(np.expand_dims(dir_values, [i for i in range(len(axes)) if i != dir_axis]), shape)
        data = np.ascontiguousarray(data, dtype=dtype)
        if filters:
            arr = h5.create_carray(st, kind, obj=data, filters=filters)
        else:
            arr = h5.create_array(st, kind, obj=data)
        arr.attrs['AXES'] = ','.join(axes).encode()


@pytest.fixture
def multidir_h5(tmp_path):
    path = tmp_path / 'multidir.h5'
    with tables.open_file(path, 'w') as h5:
        for ssname in ('sol000', 'sol001'):
            ss = h5.create_group('/', ssname, title='solset')
            ss._v_attrs['h5parm_version'] = '1.0'
            h5.create_table(ss, 'source', SOURCES, title='Source names and directions')
            h5.create_table(ss, 'antenna', np.array([(b'CS001', [1., 2., 3.])], dtype=[('name', 'S16'), ('position', '<f4', (3,))]))
        # dir axis order differs from the source table order
        add_soltab(h5, h5.root.sol000, 'phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (4, 3, 1, 3, 2), np.float64, ['Dir02', 'Dir00', 'Dir01'])
        add_soltab(h5, h5.root.sol000, 'amplitude000', ['dir', 'time', 'ant', 'freq'], (3, 4, 1, 3), np.float16, ['Dir01', 'Dir02', 'Dir00'],
                   filters=tables.Filters(complevel=5, complib='zlib'))
        add_soltab(h5, h5.root.sol001, 'tec000', ['ant', 'time', 'dir'], (1, 4, 3), np.float32, ['Dir00', 'Dir01', 'Dir02'])
    return path


@pytest.mark.parametrize('coord, expected', [([0.11, 1.0], 'Dir00'), ([0.19, 1.04], 'Dir01'), ([-0.03, 1.1], 'Dir02')])
def test_selects_closest_direction_by_name(multidir_h5, tmp_path, coord, expected):
    out = tmp_path / 'out.h5'
    with tables.open_file(multidir_h5) as h5_in:
        write_closest_h5(h5_in, out, coord)

    expected_val = int(expected[-2:])
    with tables.open_file(out) as h5, tables.open_file(multidir_h5) as h5_in:
        for st in (h5.root.sol000.phase000, h5.root.sol000.amplitude000, h5.root.sol001.tec000):
            st_in = h5_in.get_node(st._v_pathname)
            axes = st.val.attrs['AXES'].decode().split(',')
            expected_shape = list(st_in.val.shape)
            expected_shape[axes.index('dir')] = 1
            assert list(st.val.shape) == expected_shape
            assert st.val.dtype == st_in.val.dtype
            assert st.val.filters.complevel == st_in.val.filters.complevel
            assert st.weight.attrs['AXES'] == st_in.weight.attrs['AXES']
            assert np.all(st.val[:] == expected_val)
            assert np.all(st.weight[:] == expected_val + 100)
            assert list(st.dir[:]) == [b'Dir00']
            assert st._v_attrs['TITLE'] == st_in._v_attrs['TITLE']
            np.testing.assert_array_equal(st.time[:], st_in.time[:])
        for ss in (h5.root.sol000, h5.root.sol001):
            assert ss._v_attrs['h5parm_version'] == '1.0'
            assert ss._v_title == 'solset'
            assert len(ss.antenna) == 1
            assert ss.source[:]['name'].tolist() == [b'Dir00']
            np.testing.assert_allclose(ss.source[0]['dir'], SOURCES[SOURCES['name'] == expected.encode()]['dir'][0])


def test_outcoor_uses_target(multidir_h5, tmp_path):
    out = tmp_path / 'out.h5'
    with tables.open_file(multidir_h5) as h5_in:
        write_closest_h5(h5_in, out, [0.12, 1.01], outcoor='directions')
    with tables.open_file(out) as h5:
        np.testing.assert_allclose(h5.root.sol000.source[0]['dir'], [0.12, 1.01], rtol=1e-6)


def test_missing_direction_raises(multidir_h5, tmp_path):
    with tables.open_file(multidir_h5, 'r+') as h5:
        h5.root.sol000.phase000.dir._f_remove()
        h5.create_array(h5.root.sol000.phase000, 'dir', np.array([b'DirXX', b'Dir01', b'Dir02'], dtype='S128'))
    with tables.open_file(multidir_h5) as h5_in, pytest.raises(ValueError, match='Dir00'):
        write_closest_h5(h5_in, tmp_path / 'out.h5', [0.1, 1.0])


def test_output_is_smaller_than_input(tmp_path):
    path = tmp_path / 'big.h5'
    n_dir = 20
    sources = np.array([(f'Dir{i:02d}'.encode(), [0.1 * i, 1.0]) for i in range(n_dir)], dtype=SOURCE_DTYPE)
    with tables.open_file(path, 'w') as h5:
        ss = h5.create_group('/', 'sol000')
        h5.create_table(ss, 'source', sources)
        add_soltab(h5, ss, 'phase000', ['time', 'freq', 'ant', 'dir', 'pol'], (200, 20, 10, n_dir, 2), np.float64,
                   [f'Dir{i:02d}' for i in range(n_dir)])
    out = tmp_path / 'out.h5'
    with tables.open_file(path) as h5_in:
        write_closest_h5(h5_in, out, [0.5, 1.0])
    assert out.stat().st_size < path.stat().st_size / (n_dir / 2)


def test_closest_index_wraps_ra():
    dirs = np.array([[0.1, 0.5], [6.2, 0.5], [3.0, 0.5]])
    assert closest_index(dirs, [-0.05, 0.5]) == 1


@pytest.mark.parametrize('arg', [['[0.1,0.2]', '[1.2,4.1]'], ['(0.1,', '0.2)', '(1.2,', '4.1)'], ['0.1', '0.2', '1.2', '4.1']])
def test_parse_directions(arg):
    assert parse_directions(arg) == [[0.1, 0.2], [1.2, 4.1]]


def test_parse_directions_odd_count():
    with pytest.raises(SystemExit):
        parse_directions(['[0.1,0.2]', '[1.2]'])


def test_cli(multidir_h5, tmp_path, monkeypatch):
    outdir = tmp_path / 'out'
    monkeypatch.setattr(sys, 'argv', ['find_closest_h5', '--h5_in', str(multidir_h5), '--outdir', str(outdir),
                                      '--directions', '[0.11,1.0]', '[0.19,1.04]', '--outcoor', 'directions'])
    main()
    for n, (expected, coord) in enumerate([(0, [0.11, 1.0]), (1, [0.19, 1.04])]):
        with tables.open_file(outdir / f'source_{n}.h5') as h5:
            assert np.all(h5.root.sol000.phase000.val[:] == expected)
            np.testing.assert_allclose(h5.root.sol000.source[0]['dir'], coord, rtol=1e-6)


def test_cli_requires_target(multidir_h5, monkeypatch):
    monkeypatch.setattr(sys, 'argv', ['find_closest_h5', '--h5_in', str(multidir_h5)])
    with pytest.raises(SystemExit):
        main()

import csv
import re
import sys
from pathlib import Path

import numpy as np
import pytest
from shapely import geometry
import tables

from ds9_helpers import split_polygon_facets as spf

FACETS = Path(__file__).parent / 'data' / 'facets.reg'
SOURCE_DTYPE = [('name', 'S128'), ('dir', '<f4', (2,))]


@pytest.fixture(autouse=True)
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def facet_polygons():
    """
    Vertices of all polygons in the example region file, parsed independently of the script
    """

    polygons = []
    for line in FACETS.read_text().splitlines():
        if line.startswith('polygon'):
            values = [float(v) for v in re.search(r'\((.*)\)', line).group(1).split(',')]
            polygons.append(list(zip(values[0::2], values[1::2])))
    return polygons


def written_polygon(poly_reg):
    """
    Vertices of the polygon in a written poly_N.reg file
    """

    line = [l for l in Path(poly_reg).read_text().splitlines() if 'polygon' in l][0]
    values = [float(v) for v in re.search(r'\((.*)\)', line).group(1).split(',')]
    return list(zip(values[0::2], values[1::2]))


def write_region(name, lines):
    Path(name).write_text('\n'.join(lines) + '\n')
    return name


def write_h5(name, names, dirs):
    with tables.open_file(name, 'w') as h5:
        ss = h5.create_group('/', 'sol000')
        h5.create_table(ss, 'source', np.array(list(zip(names, dirs)), dtype=SOURCE_DTYPE))
    return name


def run_main(monkeypatch, *args):
    monkeypatch.setattr(sys, 'argv', ['split_polygon_facets', '--reg', str(FACETS), *args])
    spf.main()
    with open('polygon_info.csv') as f:
        return list(csv.reader(f))


# read_polygons / unwrap_ra

def test_read_polygons_example_file():
    header, polygons = spf.read_polygons(FACETS)
    assert header == ['# Region file format: DS9 version 4.1\n',
                      'global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1\n']
    assert len(polygons) == 24
    assert all(coordsys == 'fk5' and prefix == '' for coordsys, prefix, _ in polygons)
    assert [p[2] for p in polygons] == facet_polygons()


def test_read_polygons_other_formats(capsys):
    write_region('in.reg', ['# Region file format: DS9 version 4.1',
                            '# polygon(9,9,9,8,8,8) is a comment',
                            '',
                            'fk5;polygon(1,1,2,1,2,2) # text={facet A}',
                            'circle(10,10,0.5)',
                            'icrs',
                            'polygon(3,3,4,3,4,4)'])
    header, polygons = spf.read_polygons('in.reg')
    assert header == ['# Region file format: DS9 version 4.1\n', '# polygon(9,9,9,8,8,8) is a comment\n']
    assert polygons == [('fk5', '', [(1., 1.), (2., 1.), (2., 2.)]),
                        ('icrs', '', [(3., 3.), (4., 3.), (4., 4.)])]
    assert 'WARNING: skipping non-polygon region in in.reg: circle(10,10,0.5)' in capsys.readouterr().out


def test_unwrap_ra():
    assert spf.unwrap_ra([(359.5, 1), (0.5, 1), (359.9, 2)]) == [(359.5, 1), (360.5, 1), (359.9, 2)]
    assert spf.unwrap_ra([(0.5, 1), (359.5, 1)]) == [(0.5, 1), (-0.5, 1)]
    assert spf.unwrap_ra([(10, 1), (20, 2)]) == [(10, 1), (20, 2)]


# split_polygons_ds9

def test_split_polygons_keeps_vertices_and_header():
    files = spf.split_polygons_ds9(FACETS)
    assert files == [f'poly_{n}.reg' for n in range(24)]
    for poly_file, vertices in zip(files, facet_polygons()):
        lines = Path(poly_file).read_text().splitlines()
        assert lines[:3] == ['# Region file format: DS9 version 4.1',
                             'global color=green dashlist=8 3 width=1 font="helvetica 10 normal roman" select=1',
                             'fk5']
        assert geometry.Polygon(written_polygon(poly_file)).equals(geometry.Polygon(vertices))


def test_split_polygons_extra_boundary():
    files = spf.split_polygons_ds9(FACETS, extra_boundary=0.1)
    for poly_file, vertices in zip(files, facet_polygons()):
        original = geometry.Polygon(vertices)
        buffered = geometry.Polygon(written_polygon(poly_file))
        assert buffered.contains(original.buffer(0.099))
        assert original.buffer(0.1 * 2 ** 0.5 * 1.01, join_style=2).contains(buffered)


def test_split_polygons_across_ra_zero():
    write_region('wrap.reg', ['fk5', 'polygon(359.8,10,0.2,10,0.2,11,359.8,11)'])
    spf.split_polygons_ds9('wrap.reg')
    vertices = written_polygon('poly_0.reg')
    assert all(0 <= ra < 360 for ra, _ in vertices)
    assert geometry.Polygon(spf.unwrap_ra(vertices)).area == pytest.approx(0.4)

    spf.split_polygons_ds9('wrap.reg', extra_boundary=0.1)
    assert geometry.Polygon(spf.unwrap_ra(written_polygon('poly_0.reg'))).area == pytest.approx(0.6 * 1.2)


# polygon_info / point_in_polygon / distance

def test_distance():
    assert spf.distance([0, 0], [1, 0]) == pytest.approx(1)
    assert spf.distance([359.5, 0], [0.5, 0]) == pytest.approx(1)
    assert spf.distance([10, 60], [12, 60]) == pytest.approx(1, rel=0.01)  # 2 deg in RA at dec 60


@pytest.mark.parametrize('size, fov, avg', [(1., 2.5, 2), (0.2, 2.5, 12), (3., 2.5, 1), (1., 5., 5)])
def test_polygon_info(size, fov, avg):
    write_region('sq.reg', ['fk5', f'polygon(100,0,{100 + size},0,{100 + size},{size},100,{size})'])
    spf.split_polygons_ds9('sq.reg')
    poly_size, center, poly_avg = spf.polygon_info('poly_0.reg', fov=fov)
    assert poly_size == pytest.approx(size, rel=1e-3)
    assert center == pytest.approx([100 + size / 2, size / 2])
    assert poly_avg == avg


def test_polygon_info_across_ra_zero():
    write_region('wrap.reg', ['fk5', 'polygon(359.9,0,0.5,0,0.5,0.2,359.9,0.2)'])
    spf.split_polygons_ds9('wrap.reg')
    size, center, _ = spf.polygon_info('poly_0.reg')
    assert size == pytest.approx(0.6, rel=1e-3)
    assert center == pytest.approx([0.2, 0.1])


@pytest.mark.parametrize('point, inside', [((359.9, 10.5), True), ((0.1, 10.5), True), ((0.5, 10.5), False),
                                           ((180, 10.5), False), ((359.9, 12), False)])
def test_point_in_polygon_across_ra_zero(point, inside):
    write_region('wrap.reg', ['fk5', 'polygon(359.8,10,0.2,10,0.2,11,359.8,11)'])
    spf.split_polygons_ds9('wrap.reg')
    result = spf.point_in_polygon(point, 'poly_0.reg')
    assert result[0] is inside
    assert (result[1] is not None) is inside


# h5parm directions

def test_read_h5_directions_radians():
    write_h5('d.h5', [b'Dir00', b'Dir01'], np.radians([[-10., 50.], [120., -20.]]))
    dirs, names = spf.read_h5_directions('d.h5')
    assert names == ['Dir00', 'Dir01']
    assert dirs == pytest.approx(np.array([[350., 50.], [120., -20.]]), abs=1e-4)


def test_read_h5_directions_degrees(capsys):
    write_h5('d.h5', [b'Dir00'], [[242.5, 55.]])
    dirs, _ = spf.read_h5_directions('d.h5')
    assert dirs == pytest.approx(np.array([[242.5, 55.]]))
    assert 'assuming degrees' in capsys.readouterr().out


def test_format_coord():
    assert spf.format_coord([242.123456789, -5.5]) == '[242.12346deg,-5.5deg]'


# main

def test_main_without_h5(monkeypatch):
    rows = run_main(monkeypatch)
    assert rows[0] == ['idx', 'dir_name', 'polygon_file', 'dir', 'poly_center', 'size_deg', 'avg']
    assert [r[0] for r in rows[1:]] == [str(n) for n in range(24)]
    assert [r[2] for r in rows[1:]] == [f'poly_{n}.reg' for n in range(24)]
    for row, vertices in zip(rows[1:], facet_polygons()):
        ra, dec = [float(v) for v in re.findall(r'[-\d.]+', row[4])]
        min_ra, min_dec, max_ra, max_dec = geometry.Polygon(vertices).bounds
        assert (ra, dec) == pytest.approx(((min_ra + max_ra) / 2, (min_dec + max_dec) / 2), abs=1e-5)
        assert int(row[6]) >= 1
    for n, vertices in enumerate(facet_polygons()):
        assert geometry.Polygon(written_polygon(f'poly_{n}.reg')).equals(geometry.Polygon(vertices))


def test_main_extra_boundary_writes_buffered_polygons(monkeypatch):
    run_main(monkeypatch, '--extra_boundary', '0.1')
    for n, vertices in enumerate(facet_polygons()):
        assert geometry.Polygon(written_polygon(f'poly_{n}.reg')).contains(geometry.Polygon(vertices).buffer(0.099))


def test_main_with_h5_matches_directions(monkeypatch, capsys):
    polygons = facet_polygons()
    order = np.random.default_rng(1).permutation(len(polygons))
    points = [geometry.Polygon(polygons[i]).representative_point() for i in order]
    names = [f'Dir{i:02d}'.encode() for i in order] + [b'outside']
    dirs = np.radians([[p.x, p.y] for p in points] + [[200., 10.]])
    write_h5('sols.h5', names, dirs)

    rows = run_main(monkeypatch, '--h5', 'sols.h5')
    assert {r[1]: r[2] for r in rows[1:]} == {f'Dir{i:02d}': f'poly_{i}.reg' for i in range(len(polygons))}
    for row in rows[1:]:
        assert int(row[0]) == list(order).index(int(row[1][3:]))
    out = capsys.readouterr().out
    assert 'WARNING: direction 24 (outside)' in out
    assert 'contains' not in out


def test_main_direction_in_no_or_two_polygons(monkeypatch, capsys):
    polygons = facet_polygons()
    points = [geometry.Polygon(p).representative_point() for p in polygons[1:]]
    write_h5('sols.h5', [f'Dir{i:02d}'.encode() for i in range(1, len(polygons))], np.radians([[p.x, p.y] for p in points]))
    run_main(monkeypatch, '--h5', 'sols.h5')
    assert 'WARNING: poly_0.reg contains 0 directions []' in capsys.readouterr().out


def test_main_warns_about_stale_polygon_files(monkeypatch, capsys):
    Path('poly_99.reg').write_text('old')
    run_main(monkeypatch)
    assert 'ignoring poly_*.reg files not from' in capsys.readouterr().out

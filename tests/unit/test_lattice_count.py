"""Counts from cells: the exact count of a polygon whose vertices are cells.

``count_cells_in_rings`` and ``count_cells_in_blob`` count the cells a
polygon drawn through cells holds, and ``count_internal_cells`` and
``polyfill`` give a polygon in degrees whose every vertex lies on the
lattice the same count. All four decide in integers: coordinates are whole
sixths of a centimetre, read off the indices or off the vertices moved onto
the lattice, every edge runs straight on the plane between its two cells,
and a centre on the outline is moved an infinitesimal distance east and, on
an edge running east-west, north.

Every count here is held to a reference that shares no code with the
engine: each decision point moved by a rational ``(e, e*e)`` smaller than
anything the polygon can resolve, and its winding number around each ring
taken exactly. Then the properties the rule promises are measured on the
package's own cells: the count adds up across any cut, the outline of a cell
holds its descendants, the four entries agree, the last bits of the
projection move nothing, and no trigonometric function or geometry engine is
consulted on the way.
"""

from __future__ import annotations

import math
import random
from typing import Any, Iterator, Sequence

import pytest
import shapely
from shapely.geometry import LineString, MultiPolygon
from shapely.geometry import Point as ShapelyPoint
from shapely.geometry import Polygon

import itacart
from itacart import _lattice_count as L
from itacart import boundary
from itacart import geometry as G
from itacart.exceptions import (
    DomainError,
    GeometryError,
    InvalidIndexError,
    MalformedBlobError,
    NonExistentCellError,
    ResolutionError,
    UnsupportedGeometryTypeError,
)
from itacart.geodesy import geodetic_to_sinusoidal, sinusoidal_to_geodetic

Point = tuple[int, int]
#: One polygon, a list of rings whose first is the exterior.
Rings = list[list[Point]]
#: A list of polygons.
Polygons = list[Rings]

UNIT = L.UNITS_PER_METRE
RES = 13

#: Where the lattice polygons are drawn: the centre of the circle's cell, near
#: (-47, -22), and three cells in the other quadrants, far from both axes.
ORIGINS = {
    "SW": "SW(0485/0243(2(D3(3(D2(1(A3(1(A2(1(E5(4(C5)))))))))))))",
    "NE": itacart.geo_to_cell(10.0, 45.0, RES),
    "NW": itacart.geo_to_cell(-120.0, 60.0, RES),
    "SE": itacart.geo_to_cell(120.0, -60.0, RES),
}


# --------------------------------------------------------------------------
# Points, cells and polygons
# --------------------------------------------------------------------------


def _centre(m: int, n: int, resolution: int = RES) -> Point:
    """The centre of the ordinary cell in plane column ``m`` and row ``n``.

    Columns count from the prime meridian and rows from the equator, both
    signed, so row ``-1`` is the first south of the equator. Column 0 holds
    the meridian triangles and no centre.
    """
    assert m != 0
    side = L.SIDES[resolution]
    return m * side, (2 * n + 1) * side // 2


def _apex(k: int, resolution: int = RES) -> Point:
    """The centroid of a meridian triangle: the ``k``-th north, or south if negative."""
    third = L.SIDES[resolution] // 3
    j = k if k >= 0 else -k - 1
    return 0, (3 * j + 1) * third * (1 if k >= 0 else -1)


def _centre_near(point: Point, resolution: int, east: int = 0, north: int = 0) -> Point:
    """A centre of ``resolution`` by ``point``, moved some steps east and north."""
    side = L.SIDES[resolution]
    return _centre(point[0] // side + east, point[1] // side + north, resolution)


def _cell_at(point: Point, resolution: int) -> str:
    """The cell whose decision point is ``point``, found from where it is."""
    x, y = point
    lon, lat = sinusoidal_to_geodetic(x / UNIT, y / UNIT)
    cell = itacart.geo_to_cell(lon, lat, resolution)
    assert L.index_point(cell) == point, (point, cell)
    return cell


def _origin(name: str, resolution: int = RES) -> Point:
    """The centre of the cell of ``resolution`` holding an origin."""
    lon, lat = itacart.cell_to_centroid(ORIGINS[name])
    return L.index_point(itacart.geo_to_cell(lon, lat, resolution))


def _placed(steps: list[list[list[Point]]], origin: Point, resolution: int) -> Polygons:
    """Polygons written in lattice steps, placed at a centre of ``resolution``."""
    side = L.SIDES[resolution]
    ox, oy = origin
    return [
        [[(ox + i * side, oy + j * side) for i, j in ring] for ring in rings]
        for rings in steps
    ]


def _cells(polygons: Polygons, resolution: int) -> list[list[list[str]]]:
    return [
        [[_cell_at(point, resolution) for point in ring] for ring in rings]
        for rings in polygons
    ]


def _count_cells(cells: Sequence[Any], resolution: int) -> int:
    """``count_cells_in_rings`` on a list of polygons, in the form it takes."""
    if len(cells) == 1:
        return itacart.count_cells_in_rings(cells[0], resolution)
    return itacart.count_cells_in_rings(cells, resolution, "MULTIPOLYGON")


def _in_degrees(cells: list[list[list[str]]]) -> Polygon | MultiPolygon:
    """The polygon through the centroids the package returns for the cells."""
    parts = [
        Polygon(
            [itacart.cell_to_centroid(cell) for cell in rings[0]],
            [[itacart.cell_to_centroid(cell) for cell in hole] for hole in rings[1:]],
        )
        for rings in cells
    ]
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


# --------------------------------------------------------------------------
# The reference: brute force, in exact rational arithmetic
# --------------------------------------------------------------------------


def _decision_points(points: Sequence[Point], resolution: int) -> Iterator[Point]:
    """Every decision point of ``resolution`` in the box around ``points``.

    Written out from the lattice's definition rather than taken from the
    engine: centres ``(m*side, (2n + 1)*side/2)`` off the meridian, and the
    triangles' centroids ``(0, +-(3j + 1)*side/3)`` on it.
    """
    side = L.SIDES[resolution]
    xs = [x for x, _ in points]
    ys = [y for _, y in points]
    x_low, x_high, y_low, y_high = min(xs), max(xs), min(ys), max(ys)
    for m in range(-(-x_low // side), x_high // side + 1):
        if m:
            rows = range(y_low // side - 1, y_high // side + 1)
            heights = [(2 * n + 1) * side // 2 for n in rows]
        else:
            reach = max(abs(y_low), abs(y_high)) // side + 1
            heights = [
                sign * (3 * j + 1) * (side // 3)
                for j in range(reach)
                for sign in (1, -1)
            ]
        for y in heights:
            if y_low <= y <= y_high:
                yield m * side, y


def _winding(ring: Sequence[Point], x: int, y: int) -> int:
    """The winding number of ``ring`` around ``(x, y)``, by Sunday's crossings."""
    turns = 0
    for (xa, ya), (xb, yb) in zip(ring, [*ring[1:], *ring[:1]]):
        left = (xb - xa) * (y - ya) - (yb - ya) * (x - xa)
        if ya <= y < yb and left > 0:
            turns += 1
        elif yb <= y < ya and left < 0:
            turns -= 1
    return turns


def _reference(
    polygons: Polygons, resolution: int, east: int = 1, north: int = 1
) -> int:
    """The count by brute force, every decision point in the box asked alone.

    Each point ``p`` is moved to ``p + (e, e*e)`` with ``e = 1/M``, ``M``
    larger than the sum of any edge's two extents. That is small enough
    for the moved point to fall on the side of every edge it reaches as
    ``e`` tends to zero, and to lie on no edge and at no vertex's ordinate.
    Its winding number around each ring is taken in integers, over the
    common denominator ``M*M``, and the fill rule applied: the point is
    held when, for some polygon, the exterior winds around it and no hole
    does. Nothing here is shared with the engine, which sweeps slabs and
    sums floors. ``east`` and ``north`` turn the move round, for the control.
    """
    points = [point for rings in polygons for ring in rings for point in ring]
    xs = [x for x, _ in points]
    ys = [y for _, y in points]
    m = (max(xs) - min(xs)) + (max(ys) - min(ys)) + 2
    scale = m * m
    scaled = [
        [[(x * scale, y * scale) for x, y in ring] for ring in rings]
        for rings in polygons
    ]
    total = 0
    for px, py in _decision_points(points, resolution):
        x, y = px * scale + east * m, py * scale + north
        total += any(
            _winding(rings[0], x, y) != 0
            and not any(_winding(hole, x, y) for hole in rings[1:])
            for rings in scaled
        )
    return total


def test_the_reference_counts_what_a_hand_count_gives() -> None:
    """The instrument, on figures small enough to count by hand.

    A square through the centres of its corner cells holds ``k*k`` of them:
    its west and south edges keep the centres on them, its east and north
    edges do not. A right triangle of two steps holds three: the corner,
    and one centre on each leg; the centre on the hypotenuse, moved east,
    leaves it. Either way round, and with the meridian's centroids in a
    box that straddles it.
    """
    for k in (1, 2, 7):
        square = [(0, 0), (k, 0), (k, k), (0, k)]
        placed = _placed([[square]], _origin("SW"), RES)
        assert _reference(placed, RES) == k * k
        backwards = [[ring[::-1] for ring in rings] for rings in placed]
        assert _reference(backwards, RES) == k * k
    triangle = _placed([[[(0, 0), (2, 0), (0, 2)]]], _origin("NE"), RES)
    assert _reference(triangle, RES) == 3
    # Columns -2, -1 and 1 in rows -1 and 0, and three centroids on the
    # meridian: the east column and the north row lie on the outline.
    box = [[[_centre(-2, -1), _centre(2, -1), _centre(2, 1), _centre(-2, 1)]]]
    assert _reference(box, RES) == 3 * 2 + 3


# --------------------------------------------------------------------------
# The unit and the decision points
# --------------------------------------------------------------------------


def test_every_side_is_a_whole_number_of_sixths_of_a_centimetre() -> None:
    """The unit holds every corner, every centre and every meridian centroid.

    A side is a whole number of centimetres, from one to a million, so in
    sixths of a centimetre it is a multiple of six: its half and its third
    are whole, and so is a centre and a triangle's centroid. The vertex
    move's five-millimetre grid is every third unit.
    """
    assert L.SIDES == (
        0,
        6_000_000,
        3_000_000,
        600_000,
        300_000,
        60_000,
        30_000,
        6_000,
        3_000,
        600,
        300,
        60,
        30,
        6,
    )
    for resolution in range(1, RES + 1):
        assert L.SIDES[resolution] == round(itacart.cell_size(resolution) * UNIT)
        assert L.SIDES[resolution] % 6 == 0
    assert L.GRID_STEP == round(G._SNAP_STEP * UNIT)


@pytest.mark.parametrize("name", sorted(ORIGINS))
def test_a_decision_point_is_the_centroid_the_package_returns(name: str) -> None:
    """Read off the index, the point is where the package puts the centroid.

    At every resolution, for the cells holding the origin and for a meridian
    triangle on its side of the equator: the integer point is within ten
    nanometres of the projected centroid, and the vertex move takes that
    centroid onto the very same integers.
    """
    lon, lat = itacart.cell_to_centroid(ORIGINS[name])
    for resolution in range(1, RES + 1):
        for cell in (
            itacart.geo_to_cell(lon, lat, resolution),
            itacart.geo_to_cell(0.0, lat, resolution),
        ):
            x, y = L.index_point(cell)
            projected = geodetic_to_sinusoidal(*itacart.cell_to_centroid(cell))
            assert math.dist((x / UNIT, y / UNIT), projected) < 1e-8, cell
            assert G._lattice_vertex(*projected) == (x, y), cell
            assert (x == 0) == itacart.is_triangular_cell(cell), cell


def test_an_integer_vertex_is_read_as_its_spelling() -> None:
    """The integer index names the same cell, and so the same point."""
    for cell in (ORIGINS["NW"], "NE(0000/0300(4(C3)))", "SE(0001/0050)"):
        assert L.vertex_point(itacart.cell_to_int(cell)) == L.vertex_point(cell)


# --------------------------------------------------------------------------
# The count is the reference
# --------------------------------------------------------------------------

#: Polygons in lattice steps, one per behaviour the rule has to get right.
CATALOG: dict[str, list[list[list[Point]]]] = {
    "edges in every direction": [
        [[(0, 0), (7, 0), (10, 3), (10, 9), (7, 12), (3, 12), (0, 9), (0, 4)]]
    ],
    "edges through lattice points": [[[(0, 0), (6, 3), (2, 9), (-4, 6)]]],
    "a south edge between east and 1:100 north of it": [
        [[(0, 0), (400, 2), (400, 7), (0, 7)]]
    ],
    "a north edge between east and 1:100 north of it": [
        [[(0, 0), (400, 0), (400, 7), (0, 5)]]
    ],
    "an east edge one micrometre from a centre": [
        [[(0, 0), (3, 10_001), (-4, 10_001), (-4, 0)]]
    ],
    "a west edge one micrometre from a centre": [
        [[(0, 0), (4, 0), (4, 10_001), (3, 10_001)]]
    ],
    "a hole": [
        [[(0, 0), (12, 0), (12, 12), (0, 12)], [(3, 3), (3, 8), (8, 8), (8, 3)]]
    ],
    "a hole sharing an edge with the exterior": [
        [[(0, 0), (12, 0), (12, 12), (0, 12)], [(0, 4), (0, 8), (5, 8), (5, 4)]]
    ],
    "a hole touching the exterior": [
        [[(0, 0), (12, 0), (12, 12), (0, 12)], [(0, 0), (4, 6), (8, 2)]]
    ],
    "two parts sharing an edge": [
        [[(0, 0), (6, 0), (6, 6), (0, 6)]],
        [[(6, 0), (12, 0), (12, 6), (6, 6)]],
    ],
    "two parts overlapping": [
        [[(0, 0), (8, 0), (8, 8), (0, 8)]],
        [[(4, 4), (12, 4), (12, 12), (4, 12)]],
    ],
    "an island in a lake": [
        [[(0, 0), (12, 0), (12, 12), (0, 12)], [(2, 2), (10, 2), (10, 10), (2, 10)]],
        [[(4, 4), (8, 4), (8, 8), (4, 8)]],
    ],
    "a ring touching itself": [[[(0, 0), (6, 0), (3, 4), (6, 8), (0, 8), (3, 4)]]],
    "a ring crossing itself": [[[(0, 0), (10, 10), (10, 0), (0, 10)]]],
    "a ring winding twice": [[[(0, 0), (5, 9), (10, 0), (0, 6), (10, 6)]]],
    "holes overlapping": [
        [
            [(0, 0), (12, 0), (12, 12), (0, 12)],
            [(2, 2), (7, 2), (7, 7), (2, 7)],
            [(5, 5), (10, 5), (10, 10), (5, 10)],
        ]
    ],
    "a collinear spike": [
        [[(0, 0), (10, 0), (10, 5), (20, 5), (10, 5), (10, 10), (0, 10)]]
    ],
    "a repeated vertex": [[[(0, 0), (8, 0), (8, 0), (8, 8), (0, 8)]]],
    "a clockwise ring": [[[(0, 0), (0, 9), (7, 9), (7, 0)]]],
}


def _assert_every_entry_counts(
    polygons: Polygons, resolution: int, degrees: bool = True
) -> int:
    """The count from cells, from integers, from a blob and from degrees.

    Each is held to the reference. The blob is skipped where the encoder
    refuses the rings, which it does for consecutive repeated vertices, and
    the count in degrees where the polygon is not valid in degrees, which
    ``count_internal_cells`` refuses as before.
    """
    expected = _reference(polygons, resolution)
    assert L.count(polygons, resolution) == expected
    cells = _cells(polygons, resolution)
    assert _count_cells(cells, resolution) == expected
    integers = [[[itacart.cell_to_int(c) for c in ring] for ring in r] for r in cells]
    assert _count_cells(integers, resolution) == expected
    kind = "POLYGON" if len(cells) == 1 else "MULTIPOLYGON"
    try:
        blob = itacart.encode_geometry(
            cells[0] if kind == "POLYGON" else cells, kind, resolution=resolution
        )
    except GeometryError as exc:
        assert "duplicate" in str(exc)
    else:
        assert itacart.count_cells_in_blob(blob, resolution) == expected
    in_degrees = _in_degrees(cells)
    if degrees and in_degrees.is_valid:
        assert itacart.count_internal_cells(in_degrees, resolution) == expected
    return expected


@pytest.mark.parametrize("origin", ("SW", "NE"))
@pytest.mark.parametrize("name", sorted(CATALOG))
def test_the_catalog_is_counted_as_the_reference(name: str, origin: str) -> None:
    """Every behaviour of the rule, through every entry, against brute force.

    The catalog covers edges in every direction, the two that run exactly
    east-west and north-south included; edges between east and 1:100 north
    of east, which the shift used to read the other way; long edges of a
    primitive direction whose nearest centre lies a micrometre off, which
    the shift used to move across; vertices on centres, which every vertex
    here is; and holes, parts, and rings that touch, cross or wind twice.
    """
    _assert_every_entry_counts(_placed(CATALOG[name], _origin(origin), RES), RES)


#: Polygons across the axes, written in points: a vertex on the meridian is a
#: triangle's centroid, since ``(0, (n + 1/2) * side)`` is no cell's.
ACROSS_THE_AXES: dict[str, Polygons] = {
    "across the prime meridian": [
        [[_centre(-5, 2), _centre(6, 0), _centre(4, 9), _apex(12)]]
    ],
    "across the equator": [
        [[_centre(3, -4), _centre(9, -1), _centre(8, 5), _centre(2, 3)]]
    ],
    "around the origin of the plane": [
        [
            [
                _apex(5),
                _centre(-6, 2),
                _centre(-7, -3),
                _apex(-6),
                _centre(5, -4),
                _centre(7, 1),
            ]
        ]
    ],
    "along the meridian, from the east": [[[_apex(-3), _centre(6, 0), _apex(4)]]],
    "along the meridian, from the west": [[[_apex(4), _centre(-6, 0), _apex(-3)]]],
    "a hole on the meridian": [
        [
            [_centre(-9, -9), _centre(9, -9), _centre(9, 8), _centre(-9, 8)],
            [_apex(-4), _centre(4, 0), _apex(3), _centre(-4, 0)],
        ]
    ],
    "through the meridian between two centres": [
        [[_centre(-1, 0), _centre(5, 5), _centre(5, -3)]]
    ],
}


@pytest.mark.parametrize("name", sorted(ACROSS_THE_AXES))
def test_polygons_across_the_axes_are_counted_as_the_reference(name: str) -> None:
    """The equator and the prime meridian cut nothing in the lattice.

    The four quadrants share one lattice of centres, so a polygon across
    the equator is counted as any other. On the meridian the decision
    points are the triangles' centroids, a third of a side above each
    row's base, and an edge along the meridian keeps them when it is a
    west edge. One edge here, from a centre west of the meridian to one
    six columns east, passes exactly through a centroid on its way.
    """
    _assert_every_entry_counts(ACROSS_THE_AXES[name], RES)


def test_a_ring_is_read_across_the_plane_and_not_across_the_antimeridian() -> None:
    """Edges are straight on the plane, so a long ring passes through Greenwich.

    Two centres 15 000 km east and west of the meridian, joined by an edge,
    are read through the meridian, whatever is shorter on the sphere. At
    resolution 1 that is three rows of 2 999 centres, and the centroids of
    three triangles on the meridian. In
    degrees the same ring jumps 270 degrees of longitude between two
    vertices, which the package reads as a crossing of the antimeridian
    and refuses outside an extension zone, as it always has.
    """
    from itacart.exceptions import AntemeridianError

    ring = [_centre(1_500, 0, 1), _centre(1_500, 3, 1), _centre(-1_500, 3, 1)]
    ring.append(_centre(-1_500, 0, 1))
    assert _assert_every_entry_counts([[ring]], 1, degrees=False) == 3 * 2_999 + 3
    in_degrees = _in_degrees(_cells([[ring]], 1))
    with pytest.raises(AntemeridianError):
        itacart.count_internal_cells(in_degrees, 1)


def _random_polygons(rng: random.Random, points: list[Point]) -> Polygons:
    """Random rings through a window of decision points, in every arrangement."""

    def ring(size: int) -> list[Point]:
        return [rng.choice(points) for _ in range(size)]

    shape = rng.random()
    if shape < 0.4:
        return [[ring(rng.randint(3, 7))]]
    if shape < 0.7:
        return [[ring(rng.randint(3, 6)), ring(rng.randint(3, 5))]]
    return [[ring(rng.randint(3, 5))] for _ in range(rng.randint(2, 3))]


def _window(anchor: Point, reach: int, resolution: int) -> list[Point]:
    """The decision points within ``reach`` sides of ``anchor``, in both axes."""
    side = L.SIDES[resolution]
    x, y = anchor
    corners = [
        (x - reach * side, y - reach * side),
        (x + reach * side, y + reach * side),
    ]
    return list(_decision_points(corners, resolution))


@pytest.mark.parametrize("resolution", (13, 12, 11, 7, 3))
def test_random_polygons_are_counted_as_the_reference(resolution: int) -> None:
    """Sixty random polygons a resolution, around the axes and away from them.

    Simple and self-crossing rings, holes inside, across and outside their
    exterior, and parts that overlap, through decision points drawn from a
    window: on the origin of the plane, where four quadrants and the
    meridian meet, on the meridian, on the equator, and far from both.
    """
    rng = random.Random(20261205 + resolution)
    anchors = [(0, 0), _apex(40, resolution), _centre(40, 0, resolution)]
    anchors.append(_origin("SW", resolution))
    for trial in range(60):
        anchor = anchors[trial % len(anchors)]
        points = _window(anchor, rng.choice((3, 6, 10)), resolution)
        polygons = _random_polygons(rng, points)
        expected = _reference(polygons, resolution)
        assert L.count(polygons, resolution) == expected, polygons
        if trial % 4 == 0:
            cells = _cells(polygons, resolution)
            assert _count_cells(cells, resolution) == expected, polygons


def test_cells_of_any_resolution_may_serve() -> None:
    """Vertices of one resolution, cells counted at another, finer or coarser.

    A vertex is the decision point of its own cell, a point of the plane
    like any other, so the polygon it draws can be counted at any
    resolution, and vertices of several resolutions can be mixed.
    """
    rng = random.Random(7)
    for vertices, counted in ((11, 13), (13, 11), (9, 12), (12, 9)):
        points = _window(_origin("NE", vertices), 3, vertices)
        for _ in range(10):
            polygons = _random_polygons(rng, points)
            expected = _reference(polygons, counted)
            cells = _cells(polygons, vertices)
            assert _count_cells(cells, counted) == expected, polygons
    origin = _origin("NE")
    triangle = [
        _centre_near(origin, 9),
        _centre_near(origin, 13, east=200),
        _centre_near(origin, 11, north=50),
    ]
    mixed = [
        _cell_at(point, resolution) for point, resolution in zip(triangle, (9, 13, 11))
    ]
    expected = _reference([[triangle]], 13)
    assert expected > 0
    assert itacart.count_cells_in_rings([mixed], 13) == expected


# --------------------------------------------------------------------------
# The control: the reference tells another rule apart
# --------------------------------------------------------------------------


def test_the_reference_tells_the_four_ways_round_apart() -> None:
    """The control: the instrument sees which way a tie is moved.

    A centre on the outline moved west instead of east, or south instead of
    north, falls on the other side of an edge through it. On a square the
    four ways round give the same number, a row or a column traded for
    another, and so do most of the catalog's figures, which are as
    balanced. A lopsided pentagon gives four numbers, and only the
    east-north one is the engine's.
    """
    square = _placed([[[(0, 0), (6, 0), (6, 6), (0, 6)]]], _origin("SW"), RES)
    lopsided = [(1, 7), (4, 10), (5, 3), (4, 1), (3, 1)]
    pentagon = _placed([[lopsided]], _origin("SW"), RES)
    ways = [(east, north) for east in (1, -1) for north in (1, -1)]
    assert {_reference(square, RES, east, north) for east, north in ways} == {36}
    counts = [_reference(pentagon, RES, east, north) for east, north in ways]
    assert counts == [23, 22, 20, 19]
    assert L.count(pentagon, RES) == 23


# --------------------------------------------------------------------------
# Cuts add up
# --------------------------------------------------------------------------


def _assert_adds_up(whole: Polygons, *parts: Polygons) -> None:
    total = _assert_every_entry_counts(whole, RES)
    assert sum(_assert_every_entry_counts(part, RES) for part in parts) == total


def test_cuts_across_the_axes_add_up() -> None:
    """A box around the origin of the plane, cut four ways.

    Along a parallel north of the equator, so that one half straddles it;
    along a meridian east of Greenwich, so that one half straddles that;
    along a diagonal through both axes; and a hexagon cut along Greenwich
    itself, between two triangles' centroids. Each cut is an edge of both
    parts, and each centre on it is counted by exactly one of them.
    """
    sw, se, ne, nw = _centre(-6, -4), _centre(6, -4), _centre(6, 3), _centre(-6, 3)
    west, east = _centre(-6, 0), _centre(6, 0)
    south, north = _centre(3, -4), _centre(3, 3)
    box = [[[sw, se, ne, nw]]]
    _assert_adds_up(
        [[[sw, se, east, ne, nw, west]]],
        [[[sw, se, east, west]]],
        [[[west, east, ne, nw]]],
    )
    _assert_adds_up(
        [[[sw, south, se, ne, north, nw]]],
        [[[sw, south, north, nw]]],
        [[[south, se, ne, north]]],
    )
    _assert_adds_up(box, [[[sw, se, ne]]], [[[sw, ne, nw]]])
    low, high = _apex(-3), _apex(4)
    _assert_adds_up(
        [[[low, _centre(6, -2), _centre(6, 3), high, _centre(-6, 3), _centre(-6, -2)]]],
        [[[low, _centre(6, -2), _centre(6, 3), high]]],
        [[[high, _centre(-6, 3), _centre(-6, -2), low]]],
    )


@pytest.mark.parametrize("origin", ("SW", "NE"))
def test_cuts_far_from_the_axes_add_up(origin: str) -> None:
    """A hexagon cut along a row, along a column and along a chord.

    Each cut runs between two lattice points of the outline: row 12 meets
    it at ``(3, 12)`` and ``(34, 12)``, column 12 at a vertex and at
    ``(12, 26)``, and the chord joins ``(2, 8)`` to ``(32, 6)``.
    """
    place = _origin(origin)

    def ring(*steps: Point) -> Polygons:
        return _placed([[list(steps)]], place, RES)

    a, b, c, d, e, f = (0, 0), (12, -6), (30, 0), (36, 18), (24, 30), (6, 24)
    whole = ring(a, b, c, d, e, f)
    row = (3, 12), (34, 12)
    _assert_adds_up(whole, ring(a, b, c, row[1], row[0]), ring(*row, d, e, f))
    column = (12, 26)
    _assert_adds_up(whole, ring(a, b, column, f), ring(b, c, d, e, column))
    chord = (2, 8), (32, 6)
    _assert_adds_up(whole, ring(a, b, c, chord[1], chord[0]), ring(*chord, d, e, f))


# --------------------------------------------------------------------------
# The circle, and the cases where the shift departed from the exact count
# --------------------------------------------------------------------------


def _circle(radius: int, step: int) -> list[Point]:
    """Lattice points of a circle every ``step`` rows, in order around it."""
    points = (
        [(math.isqrt(radius**2 - j * j), j) for j in range(0, radius + 1, step)]
        + [
            (-math.isqrt(radius**2 - j * j), j)
            for j in range(radius, -radius - 1, -step)
        ]
        + [(math.isqrt(radius**2 - j * j), j) for j in range(-radius, 0, step)]
    )
    ring: list[Point] = []
    for point in points:
        if not ring or ring[-1] != point:
            ring.append(point)
    return ring[:-1] if ring[0] == ring[-1] else ring


def _arc(ring: list[Any], first: int, last: int) -> list[Any]:
    return [
        ring[(first + k) % len(ring)] for k in range((last - first) % len(ring) + 1)
    ]


#: A thousand vertices, a radius of 15 000 cells: 706 758 480 of them inside.
CIRCLE = _circle(15_000, 60)


def _row_sweep(ring: list[Point]) -> int:
    """The lattice points of a simple ring, kept east then north, row by row.

    An instrument of its own for the polygons too large to ask point by
    point: for every edge that is not horizontal, and every row it spans,
    half-open at its top, the first lattice point at or east of the edge,
    signed by the edge's direction. Their sum is, row by row, the points
    from the west edge, kept, to the east edge, not kept.
    """
    total = area2 = 0
    for (x0, y0), (x1, y1) in zip(ring, [*ring[1:], *ring[:1]]):
        area2 += x0 * y1 - x1 * y0
        if y0 == y1:
            continue
        sign = 1 if y1 > y0 else -1
        (xl, yl), (xu, yu) = ((x0, y0), (x1, y1)) if y1 > y0 else ((x1, y1), (x0, y0))
        dy, dx = yu - yl, xu - xl
        for y in range(yl, yu):
            total += sign * -(-(xl * dy + dx * (y - yl)) // dy)
    return total if area2 > 0 else -total


def test_the_circle_and_its_cuts_through_every_entry() -> None:
    """The circle of a thousand cells, whole and cut, through the four entries.

    706 758 480 cells, and the cuts give the numbers of the script that
    first measured it: along the parallel through its centre 353 394 240 and
    353 364 240, along an oblique chord 353 379 530 and 353 378 950. The
    circle has no edge near the shift's direction and none long enough for
    a centre to sit within a micrometre of it, so the shift counted the
    same: this is a regression test, and not a case that tells the rules
    apart.
    """
    assert _row_sweep(CIRCLE) == 706_758_480
    ring = _cells(_placed([[CIRCLE]], _origin("SW"), RES), RES)[0][0]

    def counts(part: list[str]) -> set[int]:
        blob = itacart.encode_geometry([part], "POLYGON", resolution=RES)
        in_degrees = Polygon([itacart.cell_to_centroid(cell) for cell in part])
        return {
            itacart.count_cells_in_rings([part], RES),
            itacart.count_cells_in_rings([[itacart.cell_to_int(c) for c in part]], RES),
            itacart.count_cells_in_blob(blob, RES),
            itacart.count_internal_cells(in_degrees, RES),
        }

    assert counts(ring) == {706_758_480}
    position = {point: k for k, point in enumerate(CIRCLE)}
    run = math.isqrt(15_000**2 - 3_000**2)
    for (start, stop), expected in (
        (((15_000, 0), (-15_000, 0)), (353_394_240, 353_364_240)),
        (((run, 3_000), (-run, -3_000)), (353_379_530, 353_378_950)),
    ):
        first, last = position[start], position[stop]
        assert counts(_arc(ring, first, last)) == {expected[0]}
        assert counts(_arc(ring, last, first)) == {expected[1]}


#: Where the shift's count departed from the exact one, in lattice steps, with
#: the exact count: edges between east and 1:100 north of east, as south and
#: as north edges, and long edges of a primitive direction with a centre
#: within a micrometre of them.
DEPARTED: dict[str, tuple[list[Point], int]] = {
    "south edge, step (99, 1)": ([(0, 0), (990, 10), (0, 500)], 247_740),
    "south edge, step (100, 1)": ([(0, 0), (1_000, 10), (0, 500)], 250_240),
    "south edge, step (101, 1)": ([(0, 0), (1_010, 10), (0, 500)], 252_740),
    "south edge, step (1000, 1)": ([(0, 0), (10_000, 10), (0, 500)], 2_500_240),
    "north edge, step (101, 1)": (
        [(0, 0), (1_010, 0), (1_010, 510), (0, 500)],
        510_555,
    ),
    "north edge, step (1000, 1)": (
        [(0, 0), (10_000, 0), (10_000, 510), (0, 500)],
        5_055_000,
    ),
    "east edge (3, 49999)": (
        [(0, 0), (3, 49_999), (-400, 49_999), (-400, 0)],
        20_099_596,
    ),
    "east edge (7, 30001)": (
        [(0, 0), (7, 30_001), (-400, 30_001), (-400, 0)],
        12_120_400,
    ),
    "west edge (3, 49999)": (
        [(0, 0), (400, 0), (400, 49_999), (3, 49_999)],
        19_899_604,
    ),
    "oblique edge (20011, 30001)": (
        [(0, 0), (400, 0), (20_411, 30_001), (20_011, 30_001)],
        12_000_400,
    ),
}


@pytest.mark.parametrize("origin", ("SW", "NE"))
@pytest.mark.parametrize("name", sorted(DEPARTED))
def test_where_the_shift_departed_the_count_is_exact(name: str, origin: str) -> None:
    """The edges the shift read otherwise, counted exactly through every entry.

    Read through the shift, near (-47, -22) and near (10, 45) on one Linux
    machine, the south edges counted 3 to 10 centres too many, the north
    edges 5 to 10 too few, and the east and west edges up to 4 centres
    within a micrometre on the wrong side. One east edge and one west edge
    moved by 8 730 cells near (-47, -22), where the shift's reading took
    them for geodesics; that is the next test. The exact count is held to
    the row sweep, an instrument of its own, and pinned.
    """
    steps, expected = DEPARTED[name]
    assert _row_sweep(steps) == expected
    placed = _placed([[steps]], _origin(origin), RES)
    cells = _cells(placed, RES)
    assert L.count(placed, RES) == expected
    assert itacart.count_cells_in_rings(cells[0], RES) == expected
    assert itacart.count_internal_cells(_in_degrees(cells), RES) == expected


def test_a_long_lattice_edge_is_read_straight() -> None:
    """An edge of 499.99 m on the plane, read as drawn, and what that changed.

    The east edge of ``(3, 49 999)`` steps runs 499.99 m on the plane. Near
    (-47, -22) it measures 523 m on the ellipsoid, past the 505.1 m from
    which the reading through the shift took an edge for a geodesic and
    densified it: that reading counted 8 730 cells fewer on the machine it
    was measured on, the bulge of the geodesic and the decisions near the
    points it inserted, which are the platform's. Near (10, 45) the edge
    measures 504 m, under the threshold, and the two readings differed by
    the four centres within a micrometre of it. Read straight, the count is
    the polygon's own at both places, whatever the edge's length on the
    ellipsoid.
    """
    steps, exact = DEPARTED["east edge (3, 49999)"]
    for origin, longer, low, high in (("SW", True, 8_700, 8_760), ("NE", False, 1, 8)):
        cells = _cells(_placed([[steps]], _origin(origin), RES), RES)
        (lon0, lat0), (lon1, lat1) = (
            itacart.cell_to_centroid(c) for c in cells[0][0][:2]
        )
        length = itacart.inverse_geodesic(lon0, lat0, lon1, lat1)[0]
        assert (length > G._auto_segment(RES)) is longer
        in_degrees = _in_degrees(cells)
        assert itacart.count_internal_cells(in_degrees, RES) == exact
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(G, "_on_lattice", lambda geometry: None)
            shifted = itacart.count_internal_cells(in_degrees, RES)
        assert low <= exact - shifted <= high


# --------------------------------------------------------------------------
# The outline of a cell holds its descendants
# --------------------------------------------------------------------------


@pytest.mark.parametrize("name", sorted(ORIGINS))
def test_the_outline_of_a_cell_holds_its_descendants(name: str) -> None:
    """At every resolution, a cell's own outline holds every descendant once.

    The corners ``cell_to_polygon`` returns lie on the lattice, so the
    edges are read straight, as the cell's own are, and the count at a
    finer resolution is the number of descendants. So it is for the
    meridian triangle on the same side of the equator. The fill names
    them too.
    """
    lon, lat = itacart.cell_to_centroid(ORIGINS[name])
    for resolution in range(1, RES):
        for cell in (
            itacart.geo_to_cell(lon, lat, resolution),
            itacart.geo_to_cell(0.0, lat, resolution),
        ):
            outline = itacart.cell_to_polygon(cell)
            for finer in sorted({resolution + 1, min(resolution + 3, RES), RES}):
                expected = (L.SIDES[resolution] // L.SIDES[finer]) ** 2
                assert itacart.count_internal_cells(outline, finer) == expected
            finer = resolution + 1
            filled = itacart.decompose(itacart.polyfill(outline, finer))
            assert len(filled) == (L.SIDES[resolution] // L.SIDES[finer]) ** 2
            assert {itacart.get_parent(child) for child in filled} == {cell}


def test_the_shift_read_a_kilometre_edge_as_a_geodesic() -> None:
    """The control: through the shift, a resolution-3 cell held more than itself.

    Its edges are a kilometre long, at the threshold from which that
    reading densified an edge as a geodesic, which bulges past the cell's
    straight side: measured on one Linux machine, 39 cells too many near
    (-47, -22) and 26 near (10, 45), in ten billion.
    """
    for name in ("SW", "NE"):
        lon, lat = itacart.cell_to_centroid(ORIGINS[name])
        outline = itacart.cell_to_polygon(itacart.geo_to_cell(lon, lat, 3))
        with pytest.MonkeyPatch.context() as patch:
            patch.setattr(G, "_on_lattice", lambda geometry: None)
            shifted = itacart.count_internal_cells(outline, RES)
        assert 0 < shifted - 10**10 < 100
        assert itacart.count_internal_cells(outline, RES) == 10**10


# --------------------------------------------------------------------------
# The last bits of the projection
# --------------------------------------------------------------------------


def _moved_by_ulps(
    points: list[tuple[float, float]], seed: int, most: int = 64
) -> list[tuple[float, float]]:
    """Every coordinate moved by up to ``most`` units in the last place, either way."""
    rng = random.Random(seed)

    def move(value: float) -> float:
        steps = rng.randint(-most, most)
        for _ in range(abs(steps)):
            value = math.nextafter(value, math.copysign(math.inf, steps))
        return value

    return [(move(x), move(y)) for x, y in points]


@pytest.mark.parametrize("name", ("SW", "NW"))
def test_the_bits_move_neither_the_integers_nor_the_count(name: str) -> None:
    """Coordinates moved by up to 64 units in the last place, eight times over.

    That is 25 to 100 nanometres on the plane at these latitudes, several
    times what two C libraries' projections of one vertex differ by, and a
    tenth of the micrometre within which a vertex is moved onto the
    lattice. Every vertex lands on the same integers, and the count is the
    same number.
    """
    placed = _placed([[CIRCLE]], _origin(name), RES)
    centroids = [itacart.cell_to_centroid(c) for c in _cells(placed, RES)[0][0]]
    expected = L.count(placed, RES)
    for seed in range(8):
        moved = Polygon(_moved_by_ulps(centroids, seed))
        lattice = G._on_lattice(moved)
        assert lattice is not None and lattice[1] == placed, seed
        assert itacart.count_internal_cells(moved, RES) == expected, seed


# --------------------------------------------------------------------------
# No float, no trigonometry, no geometry engine
# --------------------------------------------------------------------------


def _refusing(name: str) -> Any:
    def refuse(*arguments: Any, **options: Any) -> Any:
        raise AssertionError(f"{name} was called")

    return refuse


def test_a_count_from_cells_asks_no_trigonometry_and_no_geometry_engine(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The circle counted with ``math`` and Shapely made to raise.

    ``math.sin``, ``math.cos``, ``math.pow`` and every other function of
    ``math`` a projection or a geodesic could ask, and every function of the
    geometry engine's library, are replaced by functions that raise. The
    count from cells, from integers and from a blob does not notice. The
    control is ``count_internal_cells`` on the same polygon in degrees,
    which cannot take its first step.
    """
    ring = _cells(_placed([[CIRCLE]], _origin("SW"), RES), RES)[0][0]
    integers = [itacart.cell_to_int(cell) for cell in ring]
    blob = itacart.encode_geometry([ring], "POLYGON", resolution=RES)
    in_degrees = Polygon([itacart.cell_to_centroid(cell) for cell in ring])
    for name in ("sin", "cos", "tan", "asin", "acos", "atan", "atan2", "pow"):
        monkeypatch.setattr(math, name, _refusing(f"math.{name}"))
    for name in ("sqrt", "hypot", "exp", "log", "fsum"):
        monkeypatch.setattr(math, name, _refusing(f"math.{name}"))
    for name in dir(shapely.lib):
        if not name.startswith("_") and callable(getattr(shapely.lib, name)):
            monkeypatch.setattr(shapely.lib, name, _refusing(f"shapely.lib.{name}"))
    assert itacart.count_cells_in_rings([ring], RES) == 706_758_480
    assert itacart.count_cells_in_rings([integers], RES) == 706_758_480
    assert itacart.count_cells_in_blob(blob, RES) == 706_758_480
    with pytest.raises(AssertionError, match="was called"):
        itacart.count_internal_cells(in_degrees, RES)


def test_the_engine_counts_beyond_the_precision_of_a_float() -> None:
    """Carried ten to the eighteenth sides away, the count does not move.

    A float holds 53 bits, and a coordinate this far out needs 64 and
    more: a decision that passed through a float there would lose the
    polygon's shape. Python's integers do not, and neither does the count.
    """
    placed = _placed(CATALOG["edges in every direction"], _origin("NE"), RES)
    far = 10**18 * L.SIDES[RES]
    carried = [
        [[(x + far, y + far) for x, y in ring] for ring in rings] for rings in placed
    ]
    assert float(far + 1) == float(far)
    assert L.count(carried, RES) == L.count(placed, RES) == _reference(placed, RES)


# --------------------------------------------------------------------------
# The ordinary grid, and the cells that absorb the border
# --------------------------------------------------------------------------


def test_the_last_column_table_is_the_border_function_row_by_row() -> None:
    """Written out in the engine, read by the package's own function.

    Every row of every quadrant, the extension zones included. The eastern
    quadrants keep a column besides the meridian's on every row below the
    polar row, so no meridian triangle is ever the last of its row.
    """
    side = itacart.cell_size(1)
    for quadrant in ("NE", "NW", "SE", "SW"):
        for row in range(L.POLAR_ROW + 1):
            assert L.last_column(quadrant, row) == itacart.last_lattice_column(
                quadrant, row, side
            ), (quadrant, row)
    assert L.POLAR_ROW == 1_000
    assert all(L.last_column(q, row) >= 1 for q in ("NE", "SE") for row in range(1_000))


def test_no_row_of_the_table_is_near_another_value() -> None:
    """The closest comparison stands a ten thousandth of a column from flipping.

    The border function compares two abscissas of the border with whole
    columns. Below the polar row, in four quadrants, the closest comparison
    is 1.05e-4 of a column away -- a metre at resolution 1, against the
    nanometres by which two C libraries' cosines differ. The polar row's is
    exact: the border there is zero.
    """
    worst = min(
        abs(value - round(value))
        for quadrant in ("NE", "NW", "SE", "SW")
        for row in range(L.POLAR_ROW)
        for value in (
            boundary._x_border(quadrant, row, row * G._L1) / G._L1,
            boundary._x_border(quadrant, row, (row + 1) * G._L1) / G._L1,
        )
    )
    assert 1e-4 < worst < 1.1e-4
    for quadrant in ("NE", "NW", "SE", "SW"):
        assert boundary._x_border(quadrant, 1_000, 1_001 * G._L1) == 0.0


@pytest.mark.parametrize(
    ("vertex", "words"),
    [
        ("NE(2003/0000)", "last lattice column"),
        ("NE(2003/0000(1(A1)))", "last lattice column"),
        ("NE(0001/0999)", "last lattice column"),
        ("SW(1910/0171)", "last lattice column"),
        ("NE(0000/1000)", "polar row"),
        ("SE(0000/1000)", "polar row"),
    ],
)
def test_a_cell_where_the_border_is_absorbed_is_refused(
    vertex: str, words: str
) -> None:
    """The cells along the border have no centre on the lattice.

    A resolution-1 cell of the last column absorbs the strip between its
    square and the domain border, and the descendants along that strip
    absorb it in turn; the polar row holds the caps. A count from cells
    stops short of the whole resolution-1 cell, its ordinary descendants
    included, so that every decision point it reaches is a lattice point.
    """
    assert itacart.is_valid_cell(vertex)
    assert itacart.absorbs_border(itacart.cell_to_parent(vertex, 1))
    with pytest.raises(DomainError, match=words):
        itacart.count_cells_in_rings([[vertex, vertex, vertex]], RES)


def test_a_child_spelled_under_the_next_column_is_refused_as_a_border_cell() -> None:
    """The cell exists, and the refusal says where it lies, not that it is absent.

    ``NE(2003/0000)`` absorbs the domain border and its fifth child is spelled
    under the next column. The count stops short of it as it does of every
    descendant of a border cell, with the same exception; the bare prefix of
    the next column names nothing, and is refused for that.
    """
    child = "NE(2004/0000(3))"
    assert itacart.is_valid_cell(child)
    for call in (
        lambda: L.index_point(child),
        lambda: itacart.count_cells_in_rings([[child, child, child]], RES),
    ):
        with pytest.raises(
            DomainError, match="spelled under the next column"
        ) as caught:
            call()
        assert not isinstance(caught.value, NonExistentCellError)
    with pytest.raises(NonExistentCellError, match="names no cell"):
        L.index_point("NE(2004/0000)")


def test_a_polygon_whose_box_reaches_the_border_is_refused() -> None:
    """Three centres of the column before the last, refused for their box.

    The screen is put to the box around the vertices, which can reach the
    last column where the polygon does not: here every vertex, and the
    whole triangle, lies in the column before it. The current functions read
    such a polygon as they read every polygon off the lattice.
    """
    unit = L.SIDES[1]
    triangle = [(2_003 * unit - 6, 3), (2_002 * unit, unit - 3), (2_002 * unit, 3)]
    cells = [_cell_at(point, RES) for point in triangle]
    assert {itacart.cell_to_parent(cell, 1) for cell in cells} == {"NE(2002/0000)"}
    with pytest.raises(DomainError, match="the ordinary grid only"):
        itacart.count_cells_in_rings([cells], RES)
    assert not L.ordinary_domain([triangle])
    assert G._on_lattice(Polygon([itacart.cell_to_centroid(c) for c in cells])) is None


def test_the_screen_of_the_ordinary_grid() -> None:
    """The box, quadrant by quadrant: the meridian alone, the pole, the border."""
    unit = L.SIDES[1]
    assert L.ordinary_domain([[_apex(0, 1), _apex(998, 1), _apex(-999, 1)]])
    assert L.ordinary_domain([[_centre(-5, -7, 1), _centre(-1_900, -100, 1)]])
    assert not L.ordinary_domain([[_apex(1_000, 1)]])
    assert not L.ordinary_domain([[_apex(-1_001, 1)]])
    assert not L.ordinary_domain([[(-2_003 * unit, -3), _centre(-5, 0, 1)]])
    assert L.ordinary_domain([[_centre(1_000, 0, 1), _centre(-1_000, -1, 1)]])


# --------------------------------------------------------------------------
# The fill rule
# --------------------------------------------------------------------------

#: Rings that cross, touch, overlap or wind twice, in lattice steps.
STRUCTURES: dict[str, list[list[list[Point]]]] = {
    "a figure of eight": [[[(0, 0), (4, 4), (8, 0), (8, 8), (4, 4), (0, 8)]]],
    "a ring winding twice": [[[(0, 0), (5, 9), (10, 0), (0, 6), (10, 6)]]],
    "a ring traced twice the same way": [
        [[(0, 0), (10, 0), (10, 10), (0, 10), (0, 0), (10, 0), (10, 10), (0, 10)]]
    ],
    "a ring traced there and back": [
        [[(0, 0), (10, 0), (10, 10), (0, 10), (0, 0), (0, 10), (10, 10), (10, 0)]]
    ],
    "a loop the other way round inside": [
        [
            [
                (0, 0),
                (10, 0),
                (10, 10),
                (0, 10),
                (0, 5),
                (6, 5),
                (6, 8),
                (3, 8),
                (3, 2),
                (0, 2),
            ]
        ]
    ],
    "a hole across the exterior": [
        [[(0, 0), (10, 0), (10, 10), (0, 10)], [(5, 5), (15, 5), (15, 15), (5, 15)]]
    ],
    "holes overlapping": CATALOG["holes overlapping"],
    "a hole inside a hole": [
        [
            [(0, 0), (12, 0), (12, 12), (0, 12)],
            [(2, 2), (10, 2), (10, 10), (2, 10)],
            [(4, 4), (8, 4), (8, 8), (4, 8)],
        ]
    ],
    "a hole crossing itself": [
        [[(0, 0), (12, 0), (12, 12), (0, 12)], [(2, 2), (10, 10), (10, 2), (2, 10)]]
    ],
    "an exterior inside its hole": [
        [[(4, 4), (8, 4), (8, 8), (4, 8)], [(0, 0), (12, 0), (12, 12), (0, 12)]]
    ],
    "parts overlapping": CATALOG["two parts overlapping"],
    "an island in a lake": CATALOG["an island in a lake"],
    "a collinear spike": CATALOG["a collinear spike"],
}


def _on_the_outline(point: Point, polygons: Polygons) -> bool:
    x, y = point
    for rings in polygons:
        for ring in rings:
            for (xa, ya), (xb, yb) in zip(ring, [*ring[1:], *ring[:1]]):
                if (
                    (xb - xa) * (y - ya) == (yb - ya) * (x - xa)
                    and min(xa, xb) <= x <= max(xa, xb)
                    and min(ya, yb) <= y <= max(ya, yb)
                ):
                    return True
    return False


@pytest.mark.skipif(
    tuple(int(part) for part in shapely.__version__.split(".")[:2]) < (2, 1),
    reason="make_valid(method='structure') arrived in Shapely 2.1",
)
@pytest.mark.parametrize("name", sorted(STRUCTURES))
def test_the_fill_rule_is_what_make_valid_builds_from_the_structure(name: str) -> None:
    """The cells a polygon of crossing rings holds, as the structure implies.

    The rule winds each exterior and each hole: a point is held by a polygon
    when its exterior winds around it and none of its holes does, and by the
    multipolygon when some polygon holds it. ``make_valid`` with the
    ``structure`` method builds, from the same rings, the area it implies.
    The two agree at every decision point off the outline; a point on the
    outline is the tie, which the rule decides and the area does not.
    """
    polygons = _placed(STRUCTURES[name], _origin("NE"), RES)
    parts = [Polygon(rings[0], rings[1:]) for rings in polygons]
    made = shapely.make_valid(
        parts[0] if len(parts) == 1 else MultiPolygon(parts), method="structure"
    )
    oracle = L.Oracle(polygons)
    points = [p for rings in polygons for ring in rings for p in ring]
    asked = 0
    for point in _decision_points(points, RES):
        if _on_the_outline(point, polygons):
            continue
        assert oracle.keeps(point) == made.contains(ShapelyPoint(point)), point
        asked += 1
    assert asked > 20


def test_the_current_functions_keep_refusing_an_invalid_polygon() -> None:
    """A bowtie of cells is counted from cells and refused in degrees, as before."""
    bowtie = _placed([[[(0, 0), (10, 10), (10, 0), (0, 10)]]], _origin("SE"), RES)
    cells = _cells(bowtie, RES)
    assert itacart.count_cells_in_rings(cells[0], RES) == _reference(bowtie, RES)
    in_degrees = _in_degrees(cells)
    assert not in_degrees.is_valid
    for call in (itacart.count_internal_cells, itacart.polyfill):
        with pytest.raises(GeometryError, match="not valid|invalid"):
            call(in_degrees, RES)


# --------------------------------------------------------------------------
# The fill names what the count counts
# --------------------------------------------------------------------------


def _filled(geometry: Any, resolution: int, containment: str = "center") -> set[str]:
    try:
        cover = itacart.polyfill(geometry, resolution, containment)
    except GeometryError as exc:
        assert "narrower than one cell" in str(exc), exc
        return set()
    return set(itacart.decompose(cover))


@pytest.mark.parametrize("resolution", (13, 11, 8, 5, 3, 2))
def test_the_fill_names_the_cells_the_count_counts(resolution: int) -> None:
    """Random polygons of cells, valid in degrees, around the axes and away.

    Each is counted from its centroids in degrees and filled under
    ``center``; the fill names exactly the cells the count counts, and the
    count is the reference. Compacted as it is filled, the cover is the
    uniform one compacted afterwards. A polygon that the move onto the
    lattice makes invalid is refused by both, as before.
    """
    rng = random.Random(1_000 + resolution)
    anchors = [(0, 0), _apex(30, resolution), _centre(30, 0, resolution)]
    anchors.append(_origin("NW", resolution))
    checked = 0
    for trial in range(48):
        points = _window(anchors[trial % len(anchors)], rng.choice((3, 6)), resolution)
        ring = [rng.choice(points) for _ in range(rng.randint(3, 7))]
        cells = [_cell_at(point, resolution) for point in ring]
        in_degrees = Polygon([itacart.cell_to_centroid(cell) for cell in cells])
        if not in_degrees.is_valid or in_degrees.area == 0:
            continue
        try:
            counted = itacart.count_internal_cells(in_degrees, resolution)
        except GeometryError as exc:
            assert "moved onto" in str(exc)
            with pytest.raises(GeometryError, match="moved onto"):
                itacart.polyfill(in_degrees, resolution)
            continue
        assert counted == _reference([[ring]], resolution)
        assert len(_filled(in_degrees, resolution)) == counted
        if counted:
            compact = itacart.polyfill(in_degrees, resolution, compact=True)
            uniform = itacart.polyfill(in_degrees, resolution)
            assert compact == itacart.compact_cells(uniform)
        checked += 1
    assert checked >= 12


def _with_a_spike(resolution: int) -> list[Point]:
    """A square with a spike out of its north edge, up a column and partly back.

    On the plane the spike runs up the column and comes back down along it,
    so two of its edges overlap and the polygon is not valid there. In
    degrees a column is not a meridian, so the three points are not
    collinear and the spike is a sliver, valid near (10, 45) once it is a
    few hundred steps long.
    """
    steps = [(0, 0), (10, 0), (10, 10), (5, 10), (5, 400), (5, 200), (0, 10)]
    scale = 10 ** ((resolution - 9) // 2)
    side = L.SIDES[resolution]
    ox, oy = _origin("NE", resolution)
    return [(ox + i * scale * side, oy + j * scale * side) for i, j in steps]


@pytest.mark.parametrize("resolution", (9, 11))
def test_the_fill_names_the_count_where_the_plane_reads_a_spike(
    resolution: int,
) -> None:
    """Valid in degrees, not valid on the plane: the fill still names the count.

    The fill prunes whole squares by asking the polygon about them, and a
    geometry engine's answers about a polygon that is not valid are not to
    be relied on. On the lattice the questions are put to the rule itself,
    in integers, so the cells named are the cells counted.
    """
    ring = _with_a_spike(resolution)
    cells = [_cell_at(point, resolution) for point in ring]
    in_degrees = Polygon([itacart.cell_to_centroid(cell) for cell in cells])
    assert in_degrees.is_valid
    assert not G._project(in_degrees).is_valid
    counted = itacart.count_internal_cells(in_degrees, resolution)
    assert counted == _reference([[ring]], resolution)
    assert len(_filled(in_degrees, resolution)) == counted


def test_the_three_rules_nest_on_the_lattice() -> None:
    """``contains`` within ``center`` within ``intersects``, long edges read straight.

    The edges here run a kilometre and a half, past the threshold from which
    an edge off the lattice is read as a geodesic. On the lattice all three
    rules read them straight: ``center`` with its vertices on the lattice,
    the other two with the vertices as projected, a few nanometres away.
    """
    side = L.SIDES[9]
    ox, oy = _origin("SW", 9)
    ring = [
        (ox + i * side, oy + j * side)
        for i, j in ((0, 0), (1_500, 7), (1_500, 27), (0, 20))
    ]
    cells = [_cell_at(point, 9) for point in ring]
    in_degrees = Polygon([itacart.cell_to_centroid(cell) for cell in cells])
    centre = _filled(in_degrees, 9)
    inside = _filled(in_degrees, 9, "contains")
    touching = _filled(in_degrees, 9, "intersects")
    assert inside < centre < touching
    assert len(centre) == itacart.count_internal_cells(in_degrees, 9)
    assert len(centre) == _row_sweep(
        [(i, j) for i, j in ((0, 0), (1_500, 7), (1_500, 27), (0, 20))]
    )


def test_a_point_a_line_or_nothing_is_read_as_before() -> None:
    """Only a polygon is asked whether its vertices lie on the lattice.

    A point or a line drawn through centroids, and an empty polygon, are
    read as every geometry was read before: the fill of a line keeps the
    cells it touches, as it did.
    """
    cells = _cells(_placed([[[(0, 0), (5, 0), (5, 5)]]], _origin("NE"), RES), RES)[0]
    line = LineString([itacart.cell_to_centroid(cell) for cell in cells[0]])
    for geometry in (line, ShapelyPoint(line.coords[0]), Polygon()):
        assert G._on_lattice(geometry) is None
    assert _filled(line, RES, "intersects") >= set(cells[0])


def test_a_polygon_in_an_extension_zone_is_counted_as_its_cells() -> None:
    """Past the antemeridian, in either spelling of its longitudes.

    The centroids the package returns in the Fiji zone carry longitudes
    past 180 degrees. Written instead 360 degrees lower, the polygon is
    carried past 180 before its vertices are asked about, as every fill
    and count carries a part inside a zone, and it is the same polygon on
    the lattice.
    """
    origin = L.index_point(itacart.geo_to_cell(-179.5, -18.0, RES))
    polygons = _placed(CATALOG["edges in every direction"], origin, RES)
    expected = _assert_every_entry_counts(polygons, RES)
    eastern = _in_degrees(_cells(polygons, RES))
    assert eastern.bounds[0] > 180.0
    western = Polygon([(lon - 360.0, lat) for lon, lat in eastern.exterior.coords])
    assert G._on_lattice(western) is not None
    assert itacart.count_internal_cells(western, RES) == expected


def test_a_polygon_with_one_vertex_off_the_lattice_is_read_as_before() -> None:
    """One vertex a millimetre off its centroid sends the whole polygon back.

    The first vertex lies on the lattice, so every vertex is asked in turn,
    and the fourth answers no: the polygon is read as release 1.2.1 read
    every polygon, which the count shows by agreeing with that reading
    forced on it.
    """
    polygons = _placed(CATALOG["edges in every direction"], _origin("SW"), RES)
    centroids = [itacart.cell_to_centroid(cell) for cell in _cells(polygons, RES)[0][0]]
    x, y = geodetic_to_sinusoidal(*centroids[3])
    centroids[3] = sinusoidal_to_geodetic(x + 0.001, y)
    mixed = Polygon(centroids)
    assert not G._off_at_first_sight(mixed)
    assert G._on_lattice(mixed) is None
    counted = itacart.count_internal_cells(mixed, RES)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(G, "_on_lattice", lambda geometry: None)
        assert itacart.count_internal_cells(mixed, RES) == counted


def test_a_position_the_projection_refuses_is_read_as_before() -> None:
    """A vertex past the pole sends the polygon to the reading of 1.2.1.

    That reading refuses it with its own words, so the refusal does not
    depend on where in the ring the vertex lies: first, or after two
    vertices on the lattice.
    """
    first = Polygon([(0.0, 95.0), (1.0, 95.0), (1.0, 96.0)])
    cells = _cells(_placed([[[(0, 0), (5, 0), (5, 5)]]], _origin("NE"), RES), RES)
    (lon0, lat0), (lon1, lat1) = (itacart.cell_to_centroid(c) for c in cells[0][0][:2])
    later = Polygon([(lon0, lat0), (lon1, lat1), (lon1, 95.0)])
    for polygon in (first, later):
        assert G._on_lattice(polygon) is None
        with pytest.raises(itacart.DomainError, match="must lie in"):
            itacart.count_internal_cells(polygon, RES)


def test_a_count_on_the_lattice_starts_no_process(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """``n_jobs`` is accepted and checked, and the count stays in this process.

    The exact count is a sweep of the outline, far cheaper than starting a
    process. The control: a polygon off the lattice, as large, does start
    the pool when asked to.
    """
    monkeypatch.setattr(G, "_PARALLEL_MIN_NODES", 0)
    monkeypatch.setattr(G.multiprocessing, "get_context", _refusing("get_context"))
    ring = _cells(_placed([[CIRCLE]], _origin("SW"), RES), RES)[0][0]
    in_degrees = Polygon([itacart.cell_to_centroid(cell) for cell in ring])
    assert itacart.count_internal_cells(in_degrees, RES, n_jobs=2) == 706_758_480
    off = Polygon([(-47.0, -22.0), (-46.999, -22.0), (-46.999, -21.999)])
    with pytest.raises(AssertionError, match="get_context was called"):
        itacart.count_internal_cells(off, RES, n_jobs=2)


# --------------------------------------------------------------------------
# The blob
# --------------------------------------------------------------------------


def test_a_blob_is_counted_as_its_rings_whatever_its_edge_model() -> None:
    """Holes and parts from the order of the parts, the edge model ignored.

    The header says how the producer meant the edges; every edge is read
    straight between its cells all the same, because the densification a
    producer declares is in the cells it wrote.
    """
    for name in ("an island in a lake", "a hole", "two parts sharing an edge"):
        polygons = _placed(CATALOG[name], _origin("NW"), RES)
        cells = _cells(polygons, RES)
        kind = "POLYGON" if len(cells) == 1 else "MULTIPOLYGON"
        rings = cells[0] if kind == "POLYGON" else cells
        expected = _reference(polygons, RES)
        for edges, densified in (
            ("WGS84_GEODESIC", "ORTHODROMIC_VINCENTY"),
            ("PLANAR_SINUSOIDAL_STRAIGHT", "NONE"),
        ):
            blob = itacart.encode_geometry(
                rings,
                kind,
                edge_model=edges,
                densification_model=densified,
                resolution=RES,
            )
            assert itacart.count_cells_in_blob(blob, RES) == expected, (name, edges)


def test_the_blob_keeps_apart_what_the_decoder_flattens() -> None:
    """The components, read from the bytes, are the decoder's rings, grouped.

    The decoded mapping is a flat list of rings, which cannot say which hole
    belongs to which polygon; the count reads the same stream and keeps each
    component's parts together.
    """
    cells = _cells(_placed(CATALOG["an island in a lake"], _origin("SE"), RES), RES)
    blob = itacart.encode_geometry(cells, "MULTIPOLYGON", resolution=RES)
    kind, components = G._blob_components(blob)
    assert kind == "MULTIPOLYGON"
    assert [len(component) for component in components] == [2, 1]
    flat = [[vertex.to_index() for vertex in part] for c in components for part in c]
    assert flat == itacart.decode_geometry(blob)["rings"]


def test_a_malformed_blob_is_refused_as_the_decoder_refuses_it() -> None:
    """Reserved bits set, bytes after the stream, and padding that is not zero."""
    from itacart.serialization.geometry_blob import HEADER_SIZE_BYTES

    ring = _cells(_placed([[[(0, 0), (5, 0), (5, 5)]]], _origin("NE"), RES), RES)[0]
    blob = itacart.encode_geometry(ring, "POLYGON", resolution=RES)
    reserved = bytearray(blob)
    reserved[HEADER_SIZE_BYTES + 2] |= 0x0F
    padded = bytearray(blob)
    padded[-1] |= 0x01
    for bad, words in (
        (bytes(reserved), "reserved part bits"),
        (blob + b"\x00\x00", "unread bits"),
        (bytes(padded), "padding is not zero"),
    ):
        for read in (
            itacart.decode_geometry,
            lambda b: itacart.count_cells_in_blob(b, RES),
        ):
            with pytest.raises(MalformedBlobError, match=words):
                read(bad)


def test_points_and_lines_count_nothing() -> None:
    """No area, no cell: the vertices of a point or a line are not even read."""
    for kind in ("POINT", "LINESTRING", "MULTIPOINT", "MULTILINESTRING"):
        assert itacart.count_cells_in_rings("not rings", RES, kind) == 0
    blob = itacart.encode_geometry([[ORIGINS["NE"]]], "POINT", resolution=RES)
    assert itacart.count_cells_in_blob(blob, RES) == 0


# --------------------------------------------------------------------------
# Arguments
# --------------------------------------------------------------------------

_SQUARE = ["NE(0001/0000)", "NE(0003/0000)", "NE(0003/0002)", "NE(0001/0002)"]


@pytest.mark.parametrize(
    ("rings", "kind", "error", "words"),
    [
        ("NE(0001/0000)", "POLYGON", GeometryError, "must be a list"),
        ([], "POLYGON", GeometryError, "has no rings"),
        ([[]], "POLYGON", GeometryError, "an empty ring"),
        ([_SQUARE, "NE(0001/0000)"], "POLYGON", GeometryError, "a list of rings"),
        ([_SQUARE], "MULTIPOLYGON", GeometryError, "a list of polygons"),
        ([[]], "MULTIPOLYGON", GeometryError, "a polygon has no rings"),
        ([[_SQUARE, []]], "MULTIPOLYGON", GeometryError, "an empty ring"),
        ([[3.5, *_SQUARE]], "POLYGON", InvalidIndexError, "not float"),
        ([[-1, *_SQUARE]], "POLYGON", InvalidIndexError, "outside the integer index"),
        ([["NE", *_SQUARE]], "POLYGON", ResolutionError, "whole quadrant"),
        ([["NW(0000/0005)", *_SQUARE]], "POLYGON", NonExistentCellError, "names no"),
        ([["NE(0000/1001)", *_SQUARE]], "POLYGON", InvalidIndexError, "outside"),
        ([["NE(2004/0000)", *_SQUARE]], "POLYGON", NonExistentCellError, "names no"),
        ([["NE(0001/0000", *_SQUARE]], "POLYGON", InvalidIndexError, "NE"),
        ([_SQUARE], "SURFACE", UnsupportedGeometryTypeError, "SURFACE"),
    ],
)
def test_the_arguments_are_refused_with_the_package_errors(
    rings: Any, kind: str, error: type[Exception], words: str
) -> None:
    with pytest.raises(error, match=words):
        itacart.count_cells_in_rings(rings, RES, kind)


@pytest.mark.parametrize("resolution", (0, 14, -1))
def test_a_resolution_outside_the_range_is_refused(resolution: int) -> None:
    blob = itacart.encode_geometry([_SQUARE], "POLYGON", resolution=1)
    with pytest.raises(ResolutionError):
        itacart.count_cells_in_rings([_SQUARE], resolution)
    with pytest.raises(ResolutionError):
        itacart.count_cells_in_blob(blob, resolution)


# --------------------------------------------------------------------------
# The engine's parts
# --------------------------------------------------------------------------


def test_the_floor_sum_is_the_sum_of_the_floors() -> None:
    """Every sign of slope and offset, and no term at all."""
    rng = random.Random(11)
    for _ in range(2_000):
        count = rng.randint(0, 40)
        divisor = rng.randint(1, 60)
        slope = rng.randint(-200, 200)
        offset = rng.randint(-10_000, 10_000)
        assert L.floor_sum(count, divisor, slope, offset) == sum(
            (slope * i + offset) // divisor for i in range(count)
        )


def test_the_engine_refuses_an_address_the_grammar_would_not_write() -> None:
    """A row past the pole, a western column 0 and a column past the row's end."""
    for quadrant, column, row in (("NE", 0, 1_001), ("NW", 0, 5), ("SE", 2_004, 0)):
        with pytest.raises(NonExistentCellError, match="names no cell"):
            L.cell_point(quadrant, column, row, ())


def test_an_oracle_with_no_edge_keeps_nothing() -> None:
    """A ring on one column has no edge that decides, and holds no point."""
    column = [[[(6, 3), (6, 9), (6, 15)]]]
    assert L.count(column, RES) == 0
    assert not L.Oracle(column).keeps((6, 9))
    assert not L.Oracle(column).keeps((0, 0))

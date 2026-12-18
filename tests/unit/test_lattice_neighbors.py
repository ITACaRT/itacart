"""Tests for the integer neighbourhood behind the three neighbour functions.

:func:`itacart.get_neighbor`, :func:`itacart.grid_disk` and
:func:`itacart.grid_ring` read a cell into whole numbers, step on the
square grid of :mod:`itacart._lattice_neighbors` and write the answer back.
Nothing on that path is allowed to be geometric, so nothing geometric may
stand in for its evidence either. The instruments here are:

- the corners of every cell in integers -- sixths of a centimetre on the
  sinusoidal plane -- built from the decision point the count from cells
  places (:func:`itacart._lattice_count.index_point`) and from the shape
  the paper gives each kind of cell, and checked against the package's own
  plane ring before anything leans on them. Two such polygons meet along an
  edge, at a point or not at all, and integer arithmetic decides which;
- enumeration of every cell in windows around the prime meridian and the
  equator, at every resolution, rather than a sample;
- the measured contact sets the edge relations still take, where that route
  is right, and the parser, for the reader that skips it.
"""

from __future__ import annotations

import math
import random
from typing import Any, Callable, Iterator

import pytest
import shapely

import itacart
from itacart import _lattice_count as count
from itacart import _lattice_neighbors as lattice
from itacart import topology
from itacart.boundary import plane_ring
from itacart.exceptions import (
    DomainError,
    InvalidIndexError,
    ITACaRTError,
    MinResolutionError,
    NonAtomicIndexError,
    NonExistentCellError,
    ResolutionError,
)
from itacart.index import _atomic_components, split_components

Point = tuple[int, int]

OPPOSITE = {
    "N": "S",
    "S": "N",
    "E": "W",
    "W": "E",
    "NE": "SW",
    "SW": "NE",
    "NW": "SE",
    "SE": "NW",
}
CARDINALS = ("N", "S", "E", "W")
INTEGER_DOMAIN = "answered in integers on the ordinary grid"


# --------------------------------------------------------------------------
# The windows: every cell near the meridian and the equator
# --------------------------------------------------------------------------


def _window(resolution: int) -> list[str]:
    """Every cell within three columns of the prime meridian, in three bands.

    The equator's first rows in both hemispheres, the rows around the
    boundary between resolution-1 rows 299 and 300, and the rows around a
    boundary halfway down row 300, which is a boundary of the level just
    coarser. Positions are enumerated on the grid and spelled; the spelling
    is held to the count's own points in a test below.
    """
    rows = lattice._ROWS[resolution]
    band_rows = (
        list(range(0, 4))
        + list(range(300 * rows - 3, 300 * rows + 3))
        + list(range(300 * rows + rows // 2 - 2, 300 * rows + rows // 2 + 2))
    )
    cells = []
    for hemisphere in (0, 1):
        for row in sorted(set(r for r in band_rows if r >= 0)):
            for column in range(-3, 4):
                if column >= 0:
                    position = (hemisphere, column + row, row)
                else:
                    position = (hemisphere, row, row - column)
                cells.append(lattice.spell(position, resolution))
    return cells


WINDOWS = {resolution: _window(resolution) for resolution in range(1, 14)}


# --------------------------------------------------------------------------
# The oracle: corners in integers, and exact contact
# --------------------------------------------------------------------------


def corners(cell: str) -> list[Point]:
    """The ring of a cell of the ordinary grid, in sixths of a centimetre.

    A parallelogram leans towards the meridian, poleward: from its centre
    ``(cx, cy)`` the base on the equator side runs from ``cx`` a side away
    from the meridian, and the opposite base from ``cx`` a side towards it.
    A meridian triangle has its centroid a third of a side above the base,
    on the equator side, and its apex a whole side beyond the base.
    """
    side = count.SIDES[itacart.get_resolution(cell)]
    cx, cy = count.index_point(cell)
    pole = 1 if cy > 0 else -1
    if cx == 0:
        base = cy - pole * side // 3
        return [(-side, base), (side, base), (0, base + pole * side)]
    away = 1 if cx > 0 else -1
    half = side // 2
    return [
        (cx, cy - pole * half),
        (cx + away * side, cy - pole * half),
        (cx, cy + pole * half),
        (cx - away * side, cy + pole * half),
    ]


def _cross(o: Point, a: Point, b: Point) -> int:
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def _on_segment(p: Point, a: Point, b: Point) -> bool:
    return (
        _cross(a, b, p) == 0
        and min(a[0], b[0]) <= p[0] <= max(a[0], b[0])
        and min(a[1], b[1]) <= p[1] <= max(a[1], b[1])
    )


def _segments_meet(a: Point, b: Point, c: Point, d: Point) -> bool:
    d1, d2 = _cross(c, d, a), _cross(c, d, b)
    d3, d4 = _cross(a, b, c), _cross(a, b, d)
    if ((d1 > 0) != (d2 > 0)) and d1 and d2 and ((d3 > 0) != (d4 > 0)) and d3 and d4:
        return True
    return any(
        (_on_segment(a, c, d), _on_segment(b, c, d))
        + (_on_segment(c, a, b), _on_segment(d, a, b))
    )


def _overlap(a: Point, b: Point, c: Point, d: Point) -> bool:
    """Whether two segments are collinear and share a stretch of length."""
    if _cross(a, b, c) or _cross(a, b, d):
        return False
    direction = (b[0] - a[0], b[1] - a[1])
    length = direction[0] ** 2 + direction[1] ** 2

    def along(p: Point) -> int:
        return (p[0] - a[0]) * direction[0] + (p[1] - a[1]) * direction[1]

    low = max(0, min(along(c), along(d)))
    high = min(length, max(along(c), along(d)))
    return low < high


def _edges(ring: list[Point]) -> Iterator[tuple[Point, Point]]:
    for index, start in enumerate(ring):
        yield start, ring[(index + 1) % len(ring)]


def contact(first: str, second: str) -> str:
    """``"edge"``, ``"vertex"`` or ``"none"``, decided in integers.

    The cells tile the plane, so two of them meet exactly where their rings
    do: along a stretch of a common edge, or at points only.
    """
    one, other = corners(first), corners(second)
    if any(_overlap(a, b, c, d) for a, b in _edges(one) for c, d in _edges(other)):
        return "edge"
    if any(
        _segments_meet(a, b, c, d) for a, b in _edges(one) for c, d in _edges(other)
    ):
        return "vertex"
    return "none"


def _candidates(cell: str) -> set[str]:
    """Cells around one, found from the plane rather than from the grid.

    Points every third of a side across a box two sides wider than the
    cell's own, each sent to the cell that holds it by the package's
    sinusoidal reading. Nothing the integer path computes is asked.
    """
    side = count.SIDES[itacart.get_resolution(cell)]
    ring = corners(cell)
    xs, ys = [x for x, _ in ring], [y for _, y in ring]
    step = side // 3
    found = set()
    for x in range(min(xs) - 2 * side + step // 2, max(xs) + 2 * side, step):
        for y in range(min(ys) - 2 * side + step // 2, max(ys) + 2 * side, step):
            found.add(
                itacart.sinusoidal_to_cell(
                    x / count.UNITS_PER_METRE,
                    y / count.UNITS_PER_METRE,
                    itacart.get_resolution(cell),
                )
            )
    found.discard(cell)
    return found


def oracle(cell: str) -> tuple[set[str], set[str]]:
    """Edge and vertex neighbours of a cell, by exact contact."""
    edges, vertices = set(), set()
    for other in _candidates(cell):
        kind = contact(cell, other)
        if kind == "edge":
            edges.add(other)
        elif kind == "vertex":
            vertices.add(other)
    return edges, vertices


def test_the_integer_corners_are_the_package_s_own_rings() -> None:
    """The oracle is checked before it is used, triangles and their descent included.

    Every cell of the windows at four resolutions, against the effective
    plane ring the package builds for it, vertex for vertex within a
    micrometre. A triangle's children are where a wrong shape would hide.
    """
    worst = 0.0
    checked = 0
    for resolution in (1, 2, 3, 13):
        for cell in WINDOWS[resolution]:
            _, ring = plane_ring(cell)
            mine = sorted(
                (x / count.UNITS_PER_METRE, y / count.UNITS_PER_METRE)
                for x, y in corners(cell)
            )
            theirs = sorted(set(ring))
            assert len(mine) == len(theirs), cell
            worst = max(
                worst,
                *(math.dist(p, q) for p, q in zip(mine, theirs)),
            )
            checked += 1
    assert checked == sum(len(WINDOWS[resolution]) for resolution in (1, 2, 3, 13))
    assert worst < 1e-6


def test_the_contact_oracle_tells_an_edge_from_a_vertex() -> None:
    """The control: one edge, one vertex and one miss, known in advance."""
    assert contact("NE(0500/0300)", "NE(0501/0300)") == "edge"
    assert contact("NE(0500/0300)", "NE(0500/0301)") == "vertex"
    assert contact("NE(0500/0300)", "NE(0502/0300)") == "none"
    assert contact("NE(0000/0300)", "NE(0000/0301)") == "vertex"
    assert contact("NE(0000/0300)", "NW(0001/0299)") == "edge"


# --------------------------------------------------------------------------
# From an index to the grid and back
# --------------------------------------------------------------------------


@pytest.mark.parametrize("resolution", range(1, 14))
def test_every_cell_of_a_window_is_read_and_spelled_back(resolution: int) -> None:
    """The grid position is the count's point, and the spelling comes back.

    The count from cells places the same cells by another route --
    following the meridian fold code by code -- so agreeing with it ties the
    frame to the paper's construction and not to itself.
    """
    side = count.SIDES[resolution]
    for cell in WINDOWS[resolution]:
        (hemisphere, i, j), level, text = lattice.locate(cell)
        assert (level, text) == (resolution, cell)
        assert lattice.spell((hemisphere, i, j), resolution) == cell
        x, y = count.index_point(cell)
        row = min(i, j)
        if i == j:
            assert (x, abs(y)) == (0, row * side + side // 3)
        else:
            assert (x, abs(y)) == ((i - j) * side, row * side + side // 2)
        assert (y < 0) == (hemisphere == 1)


# --------------------------------------------------------------------------
# No geometry on the path
# --------------------------------------------------------------------------

#: Every door out of integer arithmetic the three functions could take: the
#: package's rings, shapes, border and existence predicates, the geodesy,
#: and, below, every function of ``math`` a projection asks and every
#: function of the geometry engine's library.
GEOMETRY_DOORS = (
    ("itacart.cells", "_cell_to_boundary"),
    ("itacart.topology", "_cell_to_boundary"),
    ("itacart.boundary", "plane_ring"),
    ("itacart.boundary", "is_valid_cell"),
    ("itacart.topology", "is_valid_cell"),
    ("itacart.boundary", "_cell_shape"),
    ("itacart.topology", "_cell_shape"),
    ("itacart.boundary", "_absorbs_border"),
    ("itacart.topology", "_absorbs_border"),
    ("itacart.boundary", "last_lattice_column"),
    ("itacart.topology", "last_lattice_column"),
    ("itacart.topology", "require_existing_cells"),
    ("itacart.hierarchy", "require_existing_cells"),
    ("itacart.geodesy", "geodetic_to_sinusoidal"),
    ("itacart.geodesy", "sinusoidal_to_geodetic"),
    ("itacart.boundary", "geodetic_to_sinusoidal"),
    ("itacart.boundary", "sinusoidal_to_geodetic"),
)


def _refusing(label: str) -> Callable[..., Any]:
    def refused(*args: object, **kwargs: object) -> Any:
        raise AssertionError(f"{label} was called")

    return refused


def _arm(monkeypatch: pytest.MonkeyPatch) -> None:
    import importlib

    for module_name, name in GEOMETRY_DOORS:
        monkeypatch.setattr(
            importlib.import_module(module_name),
            name,
            _refusing(f"{module_name}.{name}"),
        )
    for name in ("sin", "cos", "tan", "asin", "acos", "atan", "atan2", "pow"):
        monkeypatch.setattr(math, name, _refusing(f"math.{name}"))
    for name in ("sqrt", "hypot", "exp", "log", "fsum", "radians", "degrees"):
        monkeypatch.setattr(math, name, _refusing(f"math.{name}"))
    for name in dir(shapely.lib):
        if not name.startswith("_") and callable(getattr(shapely.lib, name)):
            monkeypatch.setattr(shapely.lib, name, _refusing(f"shapely.lib.{name}"))


def _greenwich_population() -> list[str]:
    """Cells on both sides of the meridian and the equator, resolutions 1 to 13."""
    return [cell for resolution in range(1, 14) for cell in WINDOWS[resolution][::4]]


def test_the_three_functions_and_the_parent_ask_no_geometry(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """With every door armed, the answers are the answers without them.

    Computed first with nothing armed, then again with the package's
    rings, shapes, border and existence predicates, the geodesy, ``math``
    and the geometry engine's library all made to raise; the two runs must
    agree to the last cell, refusals included.
    """

    def run() -> list[object]:
        out: list[object] = []
        for cell in POPULATION:
            for call in (
                lambda: itacart.get_neighbor(cell, "N"),
                lambda: itacart.get_neighbor(cell, "SE"),
                lambda: itacart.grid_disk(cell, 1),
                lambda: itacart.grid_disk(cell, 2, "manhattan"),
                lambda: itacart.grid_ring(cell, 1, "manhattan"),
                lambda: itacart.get_parent_atom_cell(cell),
            ):
                try:
                    out.append(call())
                except ITACaRTError as exc:
                    out.append(type(exc).__name__)
        for cell in ("NE(1784/0300)", "NE(0000/1000)", "NE(2004/0000(3))"):
            try:
                itacart.grid_disk(cell, 0)
            except ITACaRTError as exc:
                out.append(type(exc).__name__)
        return out

    POPULATION = _greenwich_population()
    assert len(POPULATION) > 600
    before = run()
    topology._contacts.cache_clear()
    _arm(monkeypatch)
    assert run() == before


def test_the_armed_doors_are_doors(monkeypatch: pytest.MonkeyPatch) -> None:
    """The control. An armed door that no longer exists arms nothing.

    Every door is still a name of its module, and with them armed the
    measured route the edge relations take cannot answer at the meridian
    triangle, nor can the existence predicate answer at all.
    """
    import importlib

    for module_name, name in GEOMETRY_DOORS:
        assert hasattr(importlib.import_module(module_name), name), (module_name, name)
    topology._contacts.cache_clear()
    _arm(monkeypatch)
    with pytest.raises(AssertionError, match="was called"):
        itacart.are_neighbor_cells("NE(0000/0300)", "NE(0001/0300)")
    with pytest.raises(AssertionError, match="was called"):
        itacart.is_valid_cell("NE(0500/0300)")
    topology._contacts.cache_clear()


# --------------------------------------------------------------------------
# The neighbourhood, against the oracle
# --------------------------------------------------------------------------


@pytest.mark.slow
@pytest.mark.parametrize("resolution", (1, 2, 3, 9, 10, 11, 12, 13))
def test_the_rings_are_the_cells_in_contact(resolution: int) -> None:
    """Edges and vertices, cell by cell, as exact contact finds them.

    Every cell within two columns of the meridian in the windows, both
    hemispheres: the Manhattan ring is the cells sharing an edge, and the
    Chebyshev ring adds the cells meeting at a single point -- the triangle
    above the apex and the one below the middle of the base among them,
    which is where the measured route lost cells at resolutions 11 to 13.
    """
    for cell in WINDOWS[resolution]:
        (_, i, j), _, _ = lattice.locate(cell)
        if abs(i - j) > 2:
            continue
        edges, vertices = oracle(cell)
        assert set(itacart.grid_ring(cell, 1, "manhattan")) == edges, cell
        assert set(itacart.grid_ring(cell, 1)) == edges | vertices, cell


@pytest.mark.parametrize("resolution", range(1, 14))
def test_disk_membership_is_symmetric_over_the_windows(resolution: int) -> None:
    """``b`` in the disk of ``a`` exactly when ``a`` is in the disk of ``b``.

    Enumerated over every cell of the windows, both metrics, radii one and
    two.
    """
    for metric in ("chebyshev", "manhattan"):
        for radius in (1, 2):
            disks = {}
            for cell in WINDOWS[resolution]:
                disks[cell] = set(itacart.grid_disk(cell, radius, metric))
            for cell, disk in disks.items():
                for other in disk:
                    around = disks.get(other)
                    if around is None:
                        around = set(itacart.grid_disk(other, radius, metric))
                    assert cell in around, (cell, other, metric, radius)


@pytest.mark.parametrize("resolution", range(1, 14))
def test_the_cardinal_labels_are_true_compass_points(resolution: int) -> None:
    """The shared edge lies on the side the label names, measured in integers.

    North and south against the ordinate of the cell's centre, east and
    west against its abscissa; the edge is the integer one the oracle
    finds. Diagonals are lattice steps and carry no such promise.
    """
    for cell in WINDOWS[resolution]:
        cx, cy = count.index_point(cell)
        for direction in CARDINALS:
            neighbour = itacart.get_neighbor(cell, direction)
            if neighbour is None:
                continue
            assert contact(cell, neighbour) == "edge", (cell, direction)
            shared = [
                (a, b)
                for a, b in _edges(corners(cell))
                for c, d in _edges(corners(neighbour))
                if _overlap(a, b, c, d)
            ]
            (a, b), *_ = shared
            mx, my = a[0] + b[0], a[1] + b[1]
            if direction in ("N", "S"):
                assert (my > 2 * cy) == (direction == "N"), (cell, direction)
            else:
                assert (mx > 2 * cx) == (direction == "E"), (cell, direction)


@pytest.mark.parametrize("resolution", range(1, 14))
def test_unit_disks_hold_nine_and_five_but_where_the_triangles_meet(
    resolution: int,
) -> None:
    """Nine and five everywhere in the windows, the triangles included.

    The two triangles that meet at the equator are the exception: the middle
    of their shared base is no vertex of another cell, and the base is one
    edge with one cell beyond it, so their disks hold seven and four.
    """
    equator = {
        lattice.spell((0, 0, 0), resolution),
        lattice.spell((1, 0, 0), resolution),
    }
    for cell in WINDOWS[resolution]:
        sizes = (
            len(itacart.grid_disk(cell, 1)),
            len(itacart.grid_disk(cell, 1, "manhattan")),
        )
        assert sizes == ((7, 4) if cell in equator else (9, 5)), cell
        rings = (
            len(itacart.grid_ring(cell, 1)),
            len(itacart.grid_ring(cell, 1, "manhattan")),
        )
        assert rings == ((6, 3) if cell in equator else (8, 4)), cell


# --------------------------------------------------------------------------
# The triangle's directions, and reciprocity
# --------------------------------------------------------------------------


@pytest.mark.parametrize("resolution", (1, 2, 3, 13))
@pytest.mark.parametrize("hemisphere", (0, 1))
def test_a_triangle_names_its_sides_its_base_and_its_corners(
    resolution: int, hemisphere: int
) -> None:
    """Two sides, the eastern half of the base, the base's two corners, no apex.

    Written for a triangle a few rows from the equator; on the grid the
    triangle is ``(y, y)``, its sides ``(y + 1, y)`` and ``(y, y + 1)``, the
    halves of its base ``(y, y - 1)`` and ``(y - 1, y)`` and its base's
    corners ``(y + 1, y - 1)`` and ``(y - 1, y + 1)``.
    """
    y = 300 * lattice._ROWS[resolution] + 1

    def at(i: int, j: int) -> str:
        return lattice.spell((hemisphere, i, j), resolution)

    triangle = at(y, y)
    base, apex = ("S", "N") if hemisphere == 0 else ("N", "S")
    expected = {
        "E": at(y + 1, y),
        "W": at(y, y + 1),
        base: at(y, y - 1),
        base + "E": at(y + 1, y - 1),
        base + "W": at(y - 1, y + 1),
        apex: None,
        apex + "E": None,
        apex + "W": None,
    }
    assert {d: itacart.get_neighbor(triangle, d) for d in expected} == expected
    assert contact(triangle, at(y, y - 1)) == contact(triangle, at(y - 1, y)) == "edge"
    assert contact(triangle, at(y + 1, y + 1)) == "vertex"
    assert contact(triangle, at(y - 1, y - 1)) == "vertex"
    assert {at(y + 1, y + 1), at(y - 1, y - 1)} <= set(itacart.grid_ring(triangle, 1))


@pytest.mark.parametrize("resolution", range(1, 14))
def test_reciprocity_fails_only_where_two_cells_share_a_triangle(
    resolution: int,
) -> None:
    """Measured, and pinned by equality.

    Over every cell of the windows and every direction, the step back from
    the answer returns to the origin, with two exceptions, both at a
    triangle. The cell under the western half of its base steps poleward
    onto it, and the triangle steps back onto the eastern half. And the two
    cells beside it meet at its apex, which each sees at its own poleward
    corner: east of the meridian that corner is the poleward-west diagonal,
    west of it the poleward-east one, and neither is the other's opposite.
    """
    failures = set()
    for cell in WINDOWS[resolution]:
        for direction, back in OPPOSITE.items():
            neighbour = itacart.get_neighbor(cell, direction)
            if neighbour is None:
                continue
            if itacart.get_neighbor(neighbour, back) != cell:
                failures.add((cell, direction))
    expected = set()
    for cell in WINDOWS[resolution]:
        (hemisphere, i, j), _, _ = lattice.locate(cell)
        poleward = "N" if hemisphere == 0 else "S"
        if j == i + 1:
            # West of the meridian, beside the triangle at (i, i) and under
            # the base of the one at (j, j).
            expected.add((cell, poleward))
            expected.add((cell, poleward + "E"))
        if i == j + 1:
            # East of the meridian, beside the triangle at (j, j).
            expected.add((cell, poleward + "W"))
    assert failures == expected
    assert failures, "the windows hold western base halves at every resolution"


# --------------------------------------------------------------------------
# Greenwich
# --------------------------------------------------------------------------

#: The pairs the measured route left asymmetric at resolutions 11 and 13: in
#: each, the first cell's disk lacked the second and the second's held the
#: first. Both are meridian triangles, the second right under the first, and
#: they meet where the first's base has its middle.
GREENWICH_PAIRS = (
    (
        "NE(0000/0665(1(E5(1(A1(4(C3(1(C3(4(E5)))))))))))",
        "NE(0000/0665(1(E5(1(A1(4(C3(1(C3(4(D4)))))))))))",
    ),
    (
        "SE(0000/0665(1(E5(1(A1(4(C3(1(C3(4(E5)))))))))))",
        "SE(0000/0665(1(E5(1(A1(4(C3(1(C3(4(D4)))))))))))",
    ),
    (
        "NE(0000/0332(1(A1(1(B2(1(B2(1(D4(1(E5(1(A1)))))))))))))",
        "NE(0000/0332(1(A1(1(B2(1(B2(1(D4(1(D4(4(E5)))))))))))))",
    ),
    (
        "SE(0000/0332(1(A1(1(B2(1(B2(1(D4(1(E5(1(A1)))))))))))))",
        "SE(0000/0332(1(A1(1(B2(1(B2(1(D4(1(D4(4(E5)))))))))))))",
    ),
)


@pytest.mark.parametrize(("first", "second"), GREENWICH_PAIRS)
def test_the_greenwich_pairs_are_symmetric(first: str, second: str) -> None:
    """Each pair, in both disks, and touching where the oracle says it does."""
    assert contact(first, second) == "vertex"
    assert second in itacart.grid_disk(first, 1)
    assert first in itacart.grid_disk(second, 1)
    assert second not in itacart.grid_disk(first, 1, "manhattan")


def test_a_fine_triangle_keeps_both_halves_of_its_base() -> None:
    """At resolution 12 the measured route read both halves as single points.

    The triangle's base lies one unit in the last place above the tops of
    the two cells under it, and its middle is no vertex of the triangle's
    ring, so no snapping of vertex to vertex closes the gap. In integers
    there is no gap to close.
    """
    triangle = "NE(0000/0302(4(D4(1(E5(1(C3(1(B2(4(C3(1))))))))))))"
    halves = {
        "NE(0000/0302(4(D4(1(E5(1(C3(1(B2(4(B3(3))))))))))))",
        "NE(0000/0302(4(D4(1(E5(1(C3(1(B2(4(C2(3))))))))))))",
    }
    for half in halves:
        assert contact(triangle, half) == "edge"
    assert halves <= set(itacart.grid_ring(triangle, 1, "manhattan"))
    eastern = "NE(0000/0302(4(D4(1(E5(1(C3(1(B2(4(B3(3))))))))))))"
    assert itacart.get_neighbor(triangle, "S") == eastern


@pytest.mark.slow
@pytest.mark.parametrize("resolution", (11, 12, 13))
def test_the_edge_relations_read_the_whole_base_of_a_fine_triangle(
    resolution: int,
) -> None:
    """``cell_to_edges`` and ``are_neighbor_cells`` read the integer frame too.

    Every meridian triangle of the windows: its directed edges lead to the
    cells sharing an edge with it, both halves of the base included, and
    each of them is a neighbour from either side.
    """
    for cell in WINDOWS[resolution]:
        if count.index_point(cell)[0] != 0:
            continue
        edges, _ = oracle(cell)
        heads = {edge.split(">")[1] for edge in itacart.cell_to_edges(cell)}
        assert heads == edges, cell
        for other in edges:
            assert itacart.are_neighbor_cells(cell, other)
            assert itacart.are_neighbor_cells(other, cell)


def test_the_edge_relations_still_answer_along_the_border() -> None:
    """Where the frame stops, the measured contact sets answer, as before."""
    trapezoid = f"NE({count.last_column('NE', 300):04d}/0300)"
    heads = {edge.split(">")[1] for edge in itacart.cell_to_edges(trapezoid)}
    assert heads == set(topology._edge_neighbors(trapezoid))
    assert all(itacart.are_neighbor_cells(trapezoid, other) for other in heads)
    with pytest.raises(DomainError, match=INTEGER_DOMAIN):
        itacart.grid_ring(trapezoid, 1, "manhattan")


# --------------------------------------------------------------------------
# The domain and the refusals
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("cell", "words"),
    [
        ("NE(2003/0000)", "absorbs the domain border"),
        ("NE(2003/0000(3(A1)))", "absorbs the domain border"),
        ("NE(2004/0000(3))", "absorbs the domain border"),
        ("NE(0001/0999)", "absorbs the domain border"),
        ("NE(0002/0999(1))", "absorbs the domain border"),
        ("SW(1910/0171)", "absorbs the domain border"),
        ("NE(0000/1000)", "the polar row"),
        ("SE(0000/1000(1))", "the polar row"),
    ],
)
def test_a_cell_of_the_border_families_is_refused_at_any_radius(
    cell: str, words: str
) -> None:
    """The origin is refused whatever the radius, radius zero included."""
    for call in (
        lambda: itacart.grid_disk(cell, 0),
        lambda: itacart.grid_ring(cell, 0),
        lambda: itacart.grid_disk(cell, 1, "manhattan"),
        lambda: itacart.get_neighbor(cell, "W"),
    ):
        with pytest.raises(DomainError, match=words):
            call()


@pytest.mark.parametrize(
    "cell",
    ["NE(2004/0000)", "NE(1786/0300(3))", "NW(0000/0300)", "NW(0001/1000(1))"],
)
def test_a_spelling_that_names_no_cell_is_refused_as_such(cell: str) -> None:
    """The bare next column, a column past it, and two that never exist."""
    with pytest.raises(NonExistentCellError, match="names no cell"):
        itacart.grid_disk(cell, 0)


def test_a_step_into_the_border_or_past_a_row_s_end_is_refused() -> None:
    """The column before the last answers until a step reaches the last."""
    last = count.last_column("NE", 300)
    before = f"NE({last - 1:04d}/0300)"
    assert itacart.get_neighbor(before, "W") == f"NE({last - 2:04d}/0300)"
    with pytest.raises(DomainError, match="absorbs the domain border, in row 300"):
        itacart.get_neighbor(before, "E")
    with pytest.raises(DomainError, match=INTEGER_DOMAIN):
        itacart.grid_disk(before, 1)
    far = f"NE({last - 3:04d}/0300)"
    assert len(itacart.grid_disk(far, 1)) == 9
    with pytest.raises(DomainError, match=INTEGER_DOMAIN):
        itacart.grid_disk(far, 2)


@pytest.mark.slow
def test_the_rows_at_the_zone_limits_answer_only_what_the_measure_confirms() -> None:
    """Enumerated: the eight rows around the extension zones, near the seam.

    Every cell of the last eight columns of each of the eight rows, in all
    four quadrants, both metrics. Each disk is either refused or equal to
    the measured disk -- never answered with a cell the extension moved into
    the other quadrant, which the arithmetic cannot name.
    """
    answered = refused = 0
    for row in (170, 171, 237, 238, 708, 709, 799, 800):
        for quadrant in ("NE", "NW", "SE", "SW"):
            last = count.last_column(quadrant, row)
            for column in range(last - 8, last):
                cell = f"{quadrant}({column:04d}/{row:04d})"
                for metric in ("chebyshev", "manhattan"):
                    try:
                        disk = set(itacart.grid_disk(cell, 1, metric))
                    except DomainError:
                        refused += 1
                        continue
                    measured = {cell, *topology._touching(cell, metric)}
                    assert disk == measured, (cell, metric)
                    answered += 1
    assert (answered, refused) == (ANSWERED_AT_ZONE_LIMITS, REFUSED_AT_ZONE_LIMITS)


#: Pinned by equality, so the line between the two moves only on purpose.
ANSWERED_AT_ZONE_LIMITS = 306
REFUSED_AT_ZONE_LIMITS = 206


@pytest.mark.parametrize(
    "call",
    [
        lambda index: itacart.get_neighbor(index, "N"),
        lambda index: itacart.grid_disk(index, 1),
        lambda index: itacart.grid_ring(index, 1),
        lambda index: itacart.get_parent_atom_cell(index),
    ],
)
def test_the_comma_is_refused_before_anything_else_is_read(
    call: Callable[[str], Any],
) -> None:
    """Several cells, well formed or not, are refused for being several."""
    for index in ("NE(0500/0300,0501/0300)", "NE(0500/0300(1,2))", "garbage,more"):
        with pytest.raises(NonAtomicIndexError):
            call(index)
    with pytest.raises(InvalidIndexError):
        call(42)  # type: ignore[arg-type]


def test_the_index_is_judged_before_the_arguments() -> None:
    """The order the earlier functions kept: the cell first, then the rest."""
    with pytest.raises(NonExistentCellError):
        itacart.grid_disk("NW(0000/0300)", -1)
    with pytest.raises(DomainError):
        itacart.grid_disk("NE(2003/0000)", -1, "taxicab")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="must not be negative"):
        itacart.grid_disk("NE(0500/0300)", -1, "taxicab")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="not a lattice metric"):
        itacart.grid_ring("NE(0500/0300)", 1, "taxicab")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="not a lattice direction"):
        itacart.get_neighbor("NE(0500/0300)", "up")  # type: ignore[arg-type]
    with pytest.raises(ResolutionError, match="quadrant has no lattice neighbour"):
        itacart.grid_disk("SW", 0)


def test_the_origin_is_returned_as_it_was_written() -> None:
    """The parser's reading of it, without the whitespace it ignores."""
    assert itacart.grid_disk(" NE(500/300) ", 0) == ["NE(500/300)"]
    assert "NE(500/300)" in itacart.grid_disk("NE(500/300)", 1)
    assert itacart.get_neighbor("NE(500/300)", "E") == "NE(0501/0300)"


# --------------------------------------------------------------------------
# The reader that skips the parse tree
# --------------------------------------------------------------------------


def _mutations(rng: random.Random, text: str) -> str:
    alphabet = "NESW()/0123456789ABCDEF12345 ,٣"
    chars = list(text)
    for _ in range(rng.randint(1, 3)):
        kind = rng.randrange(4)
        position = rng.randrange(len(chars) + 1)
        if kind == 0 and chars:
            del chars[min(position, len(chars) - 1)]
        elif kind == 1:
            chars.insert(position, rng.choice(alphabet))
        elif kind == 2 and chars:
            chars[min(position, len(chars) - 1)] = rng.choice(alphabet)
        else:
            chars.append(rng.choice(")( "))
    return "".join(chars)


def _read(reader: Callable[[str], list[str]], text: str) -> object:
    try:
        return reader(text)
    except ITACaRTError as exc:
        return (type(exc).__name__, str(exc))


def test_the_reader_accepts_exactly_what_the_parser_accepts() -> None:
    """Spellings generated by mutation, read by both, answered alike.

    Well formed and not: deleted, inserted and replaced characters, stray
    parentheses and whitespace, digits outside ASCII, codes from the wrong
    alphabet, columns past the grammar's ceiling and depths past 13. The
    two readers return the same components or raise the same exception
    with the same message.
    """
    rng = random.Random(15)
    seeds = [
        cell for resolution in (1, 2, 3, 12, 13) for cell in WINDOWS[resolution][:6]
    ] + ["NE", "NE(2004/1000(4))", "SW(5/7)", " NW(0001/0002(1(A1))) "]
    accepted = refused = 0
    for _ in range(6_000):
        text = _mutations(rng, rng.choice(seeds))
        if "," in text:
            continue
        mine, theirs = _read(_atomic_components, text), _read(split_components, text)
        assert mine == theirs, text
        if isinstance(theirs, list):
            accepted += 1
        else:
            refused += 1
    assert accepted > 400 and refused > 3_000


# --------------------------------------------------------------------------
# The parent of one cell
# --------------------------------------------------------------------------


def test_the_atom_parent_is_the_parent() -> None:
    """Over the windows, the border families and the caps, every target.

    Including the spellings the next column carries, the bare prefixes the
    truncation can return, and whitespace the parser ignores.
    """
    population = [
        cell for resolution in range(1, 14) for cell in WINDOWS[resolution][::3]
    ] + [
        "NE(2004/0000(3))",
        "NE(2003/0000(1(A1)))",
        "NE(0000/1000(1(B2(4))))",
        " SW(0005/0007(2)) ",
        "NE(5/7(1))",
    ]
    for cell in population:
        resolution = len(split_components(cell)) - 1
        assert itacart.get_parent_atom_cell(cell) == itacart.get_parent(cell)
        for target in range(0, resolution + 1):
            assert itacart.get_parent_atom_cell(cell, target) == itacart.get_parent(
                cell, target
            )


def test_the_atom_parent_refuses_what_the_parent_refuses() -> None:
    """The same exception, for the same reason, on one cell."""
    for index, target, error in (
        ("NE", None, MinResolutionError),
        ("NE(0500/0300)", -1, MinResolutionError),
        ("NE(0500/0300)", 2, ResolutionError),
        ("NE(0500/0300(9))", None, InvalidIndexError),
        ("XX(0500/0300)", None, InvalidIndexError),
    ):
        with pytest.raises(error):
            itacart.get_parent(index, target)
        with pytest.raises(error):
            itacart.get_parent_atom_cell(index, target)

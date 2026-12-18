"""Neighbourhood on the lattice, in integer arithmetic.

The engine behind :func:`itacart.get_neighbor`, :func:`itacart.grid_disk`
and :func:`itacart.grid_ring`. A cell is read from its index into whole
numbers, stepped in whole numbers and written back as an index. No contour
is built, no geodesic is run and no floating-point number is compared;
nothing here imports ``math``, Shapely or numpy. The answer is therefore
the same on every machine, which a contact measured between two rings of
floating-point vertices could not promise.

The frame
---------

On the sinusoidal plane a hemisphere is tiled, at every resolution, by
rows of cells one side tall. Each row holds a prime-meridian triangle in
its middle and ordinary parallelograms on both sides of it, leaning
towards the meridian, and ends at the cells that absorb the domain border.
Number a cell of the eastern side by its column ``x >= 1`` and its row
``y``, a cell of the western side by its column ``m >= 1`` and its row,
and send them to::

    eastern (x, y)   ->  (i, j) = (x + y, y)
    western (m, y)   ->  (i, j) = (y, m + y)
    triangle of y    ->  (i, j) = (y, y)

In ``(i, j)`` the hemisphere is a square grid. Two cells share an edge
exactly when they differ by one in one coordinate, and meet at a single
vertex exactly when they differ by one in both. The eastern side lies
below the diagonal, the western side above it, and the triangles on it,
each a whole square: its two sides are the edges towards ``(i + 1, j)``
and ``(i, j + 1)``, the two halves of its base the edges towards
``(i - 1, j)`` and ``(i, j - 1)``, its apex the corner towards
``(i + 1, j + 1)`` and the middle of its base the corner towards
``(i - 1, j - 1)``. On each side of the meridian this is the rectified
frame :func:`itacart.grid_distance` measures in; folding it about the
diagonal makes the two sides one grid.

The hierarchy is the square grid's too. The parent of ``(i, j)`` at a
level that refines by ``n`` is ``(i // n, j // n)``, on both sides of the
meridian and under a triangle alike, and the child's code is the pair of
remainders: ``(column, row) = (i % n, j % n)`` under an eastern parent or
a triangle, and the same pair transposed under a western one. The
transposition is the meridian fold of Figure 4(c) of the paper, which
lays the western children of a triangle out as the transpose of the
eastern ones.

The two hemispheres meet at the equator, row 0 against row 0. A step to
``j = -1`` lands on ``(i, 0)`` of the other hemisphere and a step to
``i = -1`` on ``(0, j)``; the corner ``(-1, -1)`` below the equator's
own triangle is no cell, because the middle of that triangle's base is no
vertex of any other.

Directions
----------

Compass directions name displacements of that grid, and the frame is
folded, so the side of the meridian and the hemisphere decide which
displacement a name means. East of the meridian, in the north, east is
``+i`` and north is ``+j``; west of it, north is ``+i`` and west is
``+j``; in the south the names along the meridian change places with
their opposites. A triangle has an apex and a base rather than four
sides. Its east and west are its two sides; the direction of its base,
south in the north and north in the south, names the eastern half of the
base; the corners of the base are the two diagonals on that side; and the
apex side names no cell. The triangles at the apex and under the middle
of the base meet it at a single point, which no diagonal names, so only
the disk reaches them.

The domain
----------

The resolution-1 cells in the last lattice column of every row absorb the
domain border, and the polar row holds the caps. Neither is answered:
:func:`itacart._lattice_count.standing`, the predicate the count from
cells asks as well, sorts every resolution-1 address, and a neighbourhood
that starts in one of those cells or in a descendant of one, or that
steps into one or past the last column of a row, is refused with
:class:`~itacart.exceptions.DomainError`. That is where the lattice stops
describing the grid: a trapezoid can face three cells along one side, and
the extension zones lengthen a row in one quadrant while they shorten it
in the other.
"""

from __future__ import annotations

from typing import Final, Literal

from ._lattice_count import standing
from .constants import MAX_RESOLUTION, RES1_DIGITS, RES1_SEPARATOR, refinement_alphabet
from .exceptions import DomainError, NonExistentCellError, ResolutionError
from .index import _atomic_components, _require_one_cell, join_components
from .resolutions import linear_refinement_ratio

Metric = Literal["chebyshev", "manhattan"]
Direction = Literal["N", "S", "E", "W", "NE", "NW", "SE", "SW"]

Position = tuple[int, int, int]
"""A cell at a known resolution: hemisphere (0 north, 1 south), ``i``, ``j``."""

_LEVELS: Final[range] = range(2, MAX_RESOLUTION + 1)

_SIDE: Final[dict[int, int]] = {
    level: linear_refinement_ratio(level) for level in _LEVELS
}
"""How many children a parent has along one side, at each level below 1."""


def _rows() -> dict[int, int]:
    """Rows of each resolution in one resolution-1 row."""
    rows = {1: 1}
    for level in _LEVELS:
        rows[level] = rows[level - 1] * _SIDE[level]
    return rows


_ROWS: Final[dict[int, int]] = _rows()

_READ: Final[dict[int, dict[str, tuple[int, int]]]] = {
    level: {
        code: (position % _SIDE[level], position // _SIDE[level])
        for position, code in enumerate(refinement_alphabet(level))
    }
    for level in _LEVELS
}
"""The ``(column, row)`` of every code inside its parent, zero-based."""

_WRITE: Final[dict[int, tuple[str, ...]]] = {
    level: tuple(refinement_alphabet(level)) for level in _LEVELS
}
"""Every code by ``row * side + column``: the alphabets are row-major."""

_EDGES: Final[tuple[tuple[int, int], ...]] = ((1, 0), (0, 1), (-1, 0), (0, -1))
_CORNERS: Final[tuple[tuple[int, int], ...]] = ((1, 1), (-1, 1), (-1, -1), (1, -1))


def _compass(
    north: tuple[int, int] | None,
    east: tuple[int, int] | None,
    south: tuple[int, int] | None,
    west: tuple[int, int] | None,
    north_east: tuple[int, int] | None,
    north_west: tuple[int, int] | None,
    south_east: tuple[int, int] | None,
    south_west: tuple[int, int] | None,
) -> dict[str, tuple[int, int] | None]:
    return {
        "N": north,
        "E": east,
        "S": south,
        "W": west,
        "NE": north_east,
        "NW": north_west,
        "SE": south_east,
        "SW": south_west,
    }


_COMPASS: Final[dict[tuple[str, int], dict[str, tuple[int, int] | None]]] = {
    # East of the meridian: +i away from it, +j towards the pole.
    ("E", 0): _compass(
        (0, 1), (1, 0), (0, -1), (-1, 0), (1, 1), (-1, 1), (1, -1), (-1, -1)
    ),
    ("E", 1): _compass(
        (0, -1), (1, 0), (0, 1), (-1, 0), (1, -1), (-1, -1), (1, 1), (-1, 1)
    ),
    # West of it, folded: +i towards the pole, +j away from the meridian.
    ("W", 0): _compass(
        (1, 0), (0, -1), (-1, 0), (0, 1), (1, -1), (1, 1), (-1, -1), (-1, 1)
    ),
    ("W", 1): _compass(
        (-1, 0), (0, -1), (1, 0), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)
    ),
    # The triangle: two sides, the eastern half of the base, the two corners
    # of the base, and nothing on the side of the apex.
    ("T", 0): _compass(None, (1, 0), (0, -1), (0, 1), None, None, (1, -1), (-1, 1)),
    ("T", 1): _compass((0, -1), (1, 0), None, (0, 1), (1, -1), (-1, 1), None, None),
}

_BASE: Final[str] = f"{{:0{RES1_DIGITS}d}}{RES1_SEPARATOR}{{:0{RES1_DIGITS}d}}"


# --------------------------------------------------------------------------
# From an index to the grid and back
# --------------------------------------------------------------------------


def locate(index: object) -> tuple[Position, int, str]:
    """Where a cell lies on the grid of its resolution.

    The index is read with no parse tree and placed with integer
    arithmetic alone. The checks run in a fixed order: a value that is not
    a string, then a sibling separator, then the spelling, then a whole
    quadrant, then the domain.

    Args:
        index: Atomic index string.

    Returns:
        The position, the resolution, and the spelling as the parser
        reads it, without the whitespace it ignores.

    Raises:
        InvalidIndexError: If the index is not a string, or is malformed.
        NonAtomicIndexError: If the index separates several cells.
        ResolutionError: If the index is a whole quadrant.
        NonExistentCellError: If the index names no cell.
        DomainError: If the cell lies in a resolution-1 cell that absorbs
            the domain border, or in the polar row.
    """
    text = _require_one_cell(index).strip()
    components = _atomic_components(text)
    if len(components) < 2:
        raise ResolutionError(
            f"{text!r} is a quadrant; a quadrant has no lattice neighbour"
        )
    quadrant, base, *codes = components
    column_text, _, row_text = base.partition(RES1_SEPARATOR)
    column, row = int(column_text), int(row_text)
    place = standing(quadrant, column, row, bool(codes))
    if place == "absent":
        raise NonExistentCellError(f"{text!r} names no cell")
    if place != "ordinary":
        raise DomainError(f"{text!r} lies in {_family(place)}; {_DOMAIN}")
    if quadrant[1] == "W":
        i, j = row, column + row
    else:
        i, j = column + row, row
    for level, code in enumerate(codes, 2):
        side = _SIDE[level]
        column, row = _READ[level][code]
        if i < j:
            i, j = i * side + row, j * side + column
        else:
            i, j = i * side + column, j * side + row
    return (1 if quadrant[0] == "S" else 0, i, j), len(components) - 1, text


def spell(position: Position, resolution: int) -> str:
    """The index of the cell at a position: the inverse of :func:`locate`."""
    hemisphere, i, j = position
    codes: list[str] = []
    for level in range(resolution, 1, -1):
        side = _SIDE[level]
        parent_i, low_i = divmod(i, side)
        parent_j, low_j = divmod(j, side)
        if parent_i < parent_j:
            codes.append(_WRITE[level][low_i * side + low_j])
        else:
            codes.append(_WRITE[level][low_j * side + low_i])
        i, j = parent_i, parent_j
    codes.reverse()
    half = "S" if hemisphere else "N"
    if i < j:
        return join_components([half + "W", _BASE.format(j - i, i), *codes])
    return join_components([half + "E", _BASE.format(i - j, j), *codes])


def _step(position: Position, shift: tuple[int, int]) -> Position | None:
    """The cell one displacement away, across the equator if it gets there."""
    hemisphere, i, j = position
    i, j = i + shift[0], j + shift[1]
    if i < 0:
        return None if j < 0 else (1 - hemisphere, 0, j)
    if j < 0:
        return (1 - hemisphere, i, 0)
    return (hemisphere, i, j)


# --------------------------------------------------------------------------
# The domain
# --------------------------------------------------------------------------

_DOMAIN: Final[str] = (
    "the neighbourhood is answered in integers on the ordinary grid, which "
    "stops short of the cells that absorb the domain border at the end of "
    "every row and of the polar row"
)


def _family(place: str) -> str:
    if place == "polar":
        return "the polar row"
    return "a resolution-1 cell that absorbs the domain border"


def _require_answered(position: Position, resolution: int, origin: str) -> None:
    """Refuse a step into the cells the lattice does not describe, or past them.

    The resolution-1 cell a position lies in is its ancestor on the
    square grid, read with two integer divisions.
    """
    hemisphere, i, j = position
    rows = _ROWS[resolution]
    top_i, top_j = i // rows, j // rows
    half = "S" if hemisphere else "N"
    if top_i < top_j:
        quadrant, column, row = half + "W", top_j - top_i, top_i
    else:
        quadrant, column, row = half + "E", top_i - top_j, top_j
    place = standing(quadrant, column, row, False)
    if place == "ordinary":
        return
    if place == "absent":
        where = f"past the last column of row {row} of {quadrant}"
    else:
        where = _family(place) + f", in row {row} of {quadrant}"
    raise DomainError(f"the neighbourhood of {origin!r} reaches {where}; {_DOMAIN}")


# --------------------------------------------------------------------------
# The three questions
# --------------------------------------------------------------------------


def neighbour(index: object, direction: str) -> str | None:
    """The cell one step away in a compass direction, or ``None``.

    Raises:
        ValueError: If ``direction`` is not one of the eight, once the
            index has passed its own checks.
    """
    position, resolution, text = locate(index)
    hemisphere, i, j = position
    side = "E" if i > j else "W" if i < j else "T"
    table = _COMPASS[side, hemisphere]
    if direction not in table:
        raise ValueError(
            f"{direction!r} is not a lattice direction; expected one of "
            f"{sorted(table)}"
        )
    shift = table[direction]
    if shift is None:
        return None
    target = _step(position, shift)
    # Only the corner below the middle of an equator triangle's base steps
    # off the grid, and no direction names that corner.
    assert target is not None
    _require_answered(target, resolution, text)
    return spell(target, resolution)


def shells(index: object, k_distance: int, metric: str) -> list[list[str]]:
    """Cells at each number of steps from one origin, up to ``k_distance``.

    Breadth first over the grid, the way the earlier functions composed
    their steps, so a shell holds exactly the cells first reached at its
    distance. Every cell reached is checked against the domain as it is
    reached, so a disk that would step into the border is refused however
    far out the step is.

    Returns:
        One sorted list of spellings per distance, the first holding the
        origin alone, spelled as the parser reads it.

    Raises:
        ValueError: If ``k_distance`` is negative or ``metric`` is unknown,
            once the index has passed its own checks.
    """
    origin, resolution, text = locate(index)
    if k_distance < 0:
        raise ValueError(f"k_distance must not be negative, got {k_distance}")
    if metric == "chebyshev":
        shifts = _EDGES + _CORNERS
    elif metric == "manhattan":
        shifts = _EDGES
    else:
        raise ValueError(
            f"{metric!r} is not a lattice metric; expected chebyshev or manhattan"
        )
    seen = {origin}
    frontier = [origin]
    reached: list[list[Position]] = []
    for _ in range(k_distance):
        shell: list[Position] = []
        for position in frontier:
            for shift in shifts:
                target = _step(position, shift)
                if target is None or target in seen:
                    continue
                _require_answered(target, resolution, text)
                seen.add(target)
                shell.append(target)
        reached.append(shell)
        frontier = shell
    spelled = [[text]]
    spelled.extend(sorted(spell(p, resolution) for p in shell) for shell in reached)
    return spelled

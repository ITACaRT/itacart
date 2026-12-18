"""Exact cell counts on the lattice of the plane, in integers.

The engine behind :func:`itacart.count_cells_in_rings`,
:func:`itacart.count_cells_in_blob` and the exact reading that
:func:`itacart.count_internal_cells` and :func:`itacart.polyfill` give a
polygon whose every vertex lies on the lattice. Nothing here imports
``math``, Shapely or numpy, and no decision passes through a float: the
coordinates are Python integers, which do not overflow, and every
comparison between them is exact.

The unit
--------

Coordinates are counted in sixths of a centimetre on the sinusoidal
plane. Every side of the hierarchy is a whole number of centimetres, from
one centimetre to ten kilometres, so in this unit every corner and every
centre of an ordinary cell is a pair of integers, at every resolution,
and so is the centroid of every prime-meridian triangle, which lies a
third of a side above the triangle's base. The five-millimetre grid the
vertex snap uses is every third point of the unit.

The decision points
-------------------

At a resolution whose side is ``S`` units, the ordinary cells have their
centres at ``(m*S, (2n + 1)*S/2)`` for whole ``m`` and ``n`` with ``m``
not zero, in all four quadrants alike: the lattice is one lattice of the
plane, and the equator and the prime meridian cut nothing in it. Column
``m = 0`` holds no centre; the meridian triangles sit there instead, one
per row, with their centroids at ``(0, +-(3j + 1)*S/3)`` for whole
``j >= 0``. That is the whole set of points a count decides, as long as
the polygon stays in the ordinary part of the grid (see
:func:`ordinary_domain`).

The rule
--------

A cell is counted when its decision point lies inside the polygon. A
point on the outline is moved infinitesimally east and, should the
outline there run exactly east-west, infinitesimally north as well: the
point ``p`` counts when ``p + (e, e*e)`` is inside for every small enough
``e > 0``. West and south edges keep the points on them, east and north
edges do not, and two polygons that share an edge share none of its
points, so counts add up exactly across any cut, the equator and the
prime meridian included.

"Inside" is the fill rule: for each polygon of a multipolygon, the points
its exterior ring winds around a non-zero number of times, less the
points any of its holes winds around; then the union over the polygons.
A ring's direction does not matter. On a valid polygon this is the plain
interior; on one whose rings cross, touch or overlap, it is the area the
structure of the rings implies, which is also what
``shapely.make_valid(method="structure")`` builds.

The count
---------

The plane is swept in vertical slabs between the abscissas of the
vertices and of the points where two edges cross. Inside a slab the
edges keep their vertical order, so the fill rule is constant between two
consecutive edges; each band it keeps adds, over the slab's columns, the
number of decision points between its two edges, which is a sum of
floors of a linear function of the column and is summed in logarithmic
time. The cost grows with the number of vertices and crossings, not with
the area.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Final, Iterable, Sequence

from .boundary import child_position, meridian_child
from .constants import MAX_RESOLUTION, RES1_SEPARATOR
from .exceptions import (
    DomainError,
    InvalidIndexError,
    NonExistentCellError,
    ResolutionError,
)
from .index import split_components
from .resolutions import linear_refinement_ratio

Point = tuple[int, int]
"""A point of the plane, in sixths of a centimetre."""

UNITS_PER_METRE: Final[int] = 600
"""Sixths of a centimetre in a metre."""

GRID_STEP: Final[int] = 3
"""The five-millimetre step of the vertex snap, in units."""


def _sides() -> tuple[int, ...]:
    """The side of every resolution in units; index 0 is unused."""
    side = 10_000 * UNITS_PER_METRE
    sides = [0, side]
    for level in range(2, MAX_RESOLUTION + 1):
        side //= linear_refinement_ratio(level)
        sides.append(side)
    return tuple(sides)


SIDES: Final[tuple[int, ...]] = _sides()
"""The side of each resolution, in units: ``SIDES[13] == 6``."""


# --------------------------------------------------------------------------
# Where the ordinary grid ends
# --------------------------------------------------------------------------


def _table(text: str) -> tuple[int, ...]:
    """The whole numbers a block of text lists, in order."""
    return tuple(int(value) for value in text.split())


# The last lattice column of every resolution-1 row, as
# :func:`itacart.last_lattice_column` gives it at the side of resolution 1,
# written out so that a count from cells never runs the border arithmetic.
# The plain rows are shared by all four quadrants; the rows an extension
# zone lengthens in one quadrant, and shortens in the other, follow in
# ``_ZONE_LAST_COLUMN``. The suite compares both, row by row, with the
# function, and pins how far the closest row is from flipping: a ten
# thousandth of a column. Ten rows to a line, from the first row of the
# table: row 0 for the plain rows, and the zone's first row for a zone.
_PLAIN_LAST_COLUMN: Final[tuple[int, ...]] = _table("""
    2003 2003 2003 2003 2003 2003 2003 2003 2003 2003
    2003 2003 2003 2003 2003 2003 2003 2003 2002 2002
    2002 2002 2002 2002 2002 2002 2002 2001 2001 2001
    2001 2001 2001 2001 2000 2000 2000 2000 2000 1999
    1999 1999 1999 1999 1998 1998 1998 1998 1998 1997
    1997 1997 1997 1996 1996 1996 1995 1995 1995 1995
    1994 1994 1994 1993 1993 1993 1992 1992 1992 1991
    1991 1991 1990 1990 1990 1989 1989 1989 1988 1988
    1987 1987 1987 1986 1986 1985 1985 1985 1984 1984
    1983 1983 1982 1982 1981 1981 1980 1980 1979 1979
    1979 1978 1978 1977 1976 1976 1975 1975 1974 1974
    1973 1973 1972 1972 1971 1971 1970 1969 1969 1968
    1968 1967 1966 1966 1965 1965 1964 1963 1963 1962
    1961 1961 1960 1960 1959 1958 1958 1957 1956 1956
    1955 1954 1953 1953 1952 1951 1951 1950 1949 1948
    1948 1947 1946 1945 1945 1944 1943 1942 1942 1941
    1940 1939 1939 1938 1937 1936 1935 1935 1934 1933
    1932 1931 1930 1930 1929 1928 1927 1926 1925 1924
    1923 1923 1922 1921 1920 1919 1918 1917 1916 1915
    1914 1913 1913 1912 1911 1910 1909 1908 1907 1906
    1905 1904 1903 1902 1901 1900 1899 1898 1897 1896
    1895 1894 1893 1892 1891 1890 1889 1888 1887 1885
    1884 1883 1882 1881 1880 1879 1878 1877 1876 1875
    1873 1872 1871 1870 1869 1868 1867 1865 1864 1863
    1862 1861 1860 1858 1857 1856 1855 1854 1853 1851
    1850 1849 1848 1846 1845 1844 1843 1842 1840 1839
    1838 1837 1835 1834 1833 1831 1830 1829 1828 1826
    1825 1824 1822 1821 1820 1818 1817 1816 1814 1813
    1812 1810 1809 1808 1806 1805 1804 1802 1801 1799
    1798 1797 1795 1794 1792 1791 1790 1788 1787 1785
    1784 1782 1781 1780 1778 1777 1775 1774 1772 1771
    1769 1768 1766 1765 1763 1762 1760 1759 1757 1756
    1754 1753 1751 1750 1748 1747 1745 1744 1742 1740
    1739 1737 1736 1734 1733 1731 1729 1728 1726 1725
    1723 1721 1720 1718 1716 1715 1713 1712 1710 1708
    1707 1705 1703 1702 1700 1698 1697 1695 1693 1692
    1690 1688 1687 1685 1683 1681 1680 1678 1676 1675
    1673 1671 1669 1668 1666 1664 1662 1661 1659 1657
    1655 1653 1652 1650 1648 1646 1645 1643 1641 1639
    1637 1635 1634 1632 1630 1628 1626 1624 1623 1621
    1619 1617 1615 1613 1611 1610 1608 1606 1604 1602
    1600 1598 1596 1594 1593 1591 1589 1587 1585 1583
    1581 1579 1577 1575 1573 1571 1569 1567 1565 1563
    1561 1559 1557 1556 1554 1552 1550 1548 1546 1544
    1542 1540 1537 1535 1533 1531 1529 1527 1525 1523
    1521 1519 1517 1515 1513 1511 1509 1507 1505 1503
    1501 1498 1496 1494 1492 1490 1488 1486 1484 1482
    1479 1477 1475 1473 1471 1469 1467 1465 1462 1460
    1458 1456 1454 1452 1449 1447 1445 1443 1441 1438
    1436 1434 1432 1430 1427 1425 1423 1421 1419 1416
    1414 1412 1410 1407 1405 1403 1401 1398 1396 1394
    1392 1389 1387 1385 1383 1380 1378 1376 1373 1371
    1369 1367 1364 1362 1360 1357 1355 1353 1350 1348
    1346 1343 1341 1339 1336 1334 1332 1329 1327 1325
    1322 1320 1318 1315 1313 1310 1308 1306 1303 1301
    1298 1296 1294 1291 1289 1286 1284 1282 1279 1277
    1274 1272 1269 1267 1265 1262 1260 1257 1255 1252
    1250 1247 1245 1242 1240 1238 1235 1233 1230 1228
    1225 1223 1220 1218 1215 1213 1210 1208 1205 1203
    1200 1198 1195 1193 1190 1187 1185 1182 1180 1177
    1175 1172 1170 1167 1165 1162 1159 1157 1154 1152
    1149 1147 1144 1141 1139 1136 1134 1131 1128 1126
    1123 1121 1118 1115 1113 1110 1108 1105 1102 1100
    1097 1094 1092 1089 1086 1084 1081 1079 1076 1073
    1071 1068 1065 1063 1060 1057 1055 1052 1049 1047
    1044 1041 1038 1036 1033 1030 1028 1025 1022 1020
    1017 1014 1011 1009 1006 1003 1001  998  995  992
     990  987  984  981  979  976  973  970  968  965
     962  959  957  954  951  948  946  943  940  937
     934  932  929  926  923  921  918  915  912  909
     907  904  901  898  895  893  890  887  884  881
     878  876  873  870  867  864  861  859  856  853
     850  847  844  841  839  836  833  830  827  824
     821  819  816  813  810  807  804  801  798  796
     793  790  787  784  781  778  775  772  770  767
     764  761  758  755  752  749  746  743  740  737
     735  732  729  726  723  720  717  714  711  708
     705  702  699  696  693  691  688  685  682  679
     676  673  670  667  664  661  658  655  652  649
     646  643  640  637  634  631  628  625  622  619
     616  613  610  607  604  601  598  595  592  589
     586  583  580  577  574  571  568  565  562  559
     556  553  550  547  544  541  538  535  532  529
     526  523  520  517  514  511  508  505  502  499
     495  492  489  486  483  480  477  474  471  468
     465  462  459  456  453  450  447  444  440  437
     434  431  428  425  422  419  416  413  410  407
     404  401  397  394  391  388  385  382  379  376
     373  370  367  364  360  357  354  351  348  345
     342  339  336  333  329  326  323  320  317  314
     311  308  305  302  298  295  292  289  286  283
     280  277  274  270  267  264  261  258  255  252
     249  246  242  239  236  233  230  227  224  221
     217  214  211  208  205  202  199  196  192  189
     186  183  180  177  174  171  167  164  161  158
     155  152  149  146  142  139  136  133  130  127
     124  120  117  114  111  108  105  102   98   95
      92   89   86   83   80   76   73   70   67   64
      61   58   55   51   48   45   42   39   36   33
      29   26   23   20   17   14   11    7    4    1
       0
    """)

_ZONE_LAST_COLUMN: Final[dict[str, tuple[int, tuple[int, ...]]]] = {
    "NE": (
        709,
        _table("""
             933  930  927  924  921  918  915  912  909  906
             903  900  897  894  891  888  885  881  878  875
             872  869  866  863  860  857  854  851  848  845
             842  839  836  833  830  827  824  821  817  814
             811  808  805  802  799  796  793  790  787  784
             780  777  774  771  768  765  762  759  756  753
             749  746  743  740  737  734  731  728  725  721
             718  715  712  709  706  703  699  696  693  690
             687  684  681  677  674  671  668  665  662  658
             655
            """),
    ),
    "NW": (
        709,
        _table("""
             830  827  825  822  819  817  814  811  809  806
             803  800  798  795  792  790  787  784  782  779
             776  774  771  768  765  763  760  757  755  752
             749  746  744  741  738  736  733  730  727  725
             722  719  716  714  711  708  706  703  700  697
             695  692  689  686  683  681  678  675  672  670
             667  664  661  659  656  653  650  647  645  642
             639  636  634  631  628  625  622  620  617  614
             611  608  606  603  600  597  594  592  589  586
             583
            """),
    ),
    "SE": (
        171,
        _table("""
            1953 1952 1951 1950 1949 1948 1947 1947 1946 1945
            1944 1943 1942 1941 1940 1939 1938 1938 1937 1936
            1935 1934 1933 1932 1931 1930 1929 1928 1927 1926
            1925 1924 1923 1922 1921 1920 1919 1918 1917 1916
            1915 1914 1913 1912 1911 1910 1909 1907 1906 1905
            1904 1903 1902 1901 1900 1899 1898 1897 1895 1894
            1893 1892 1891 1890 1889 1887 1886
            """),
    ),
    "SW": (
        171,
        _table("""
            1910 1909 1908 1907 1906 1906 1905 1904 1903 1902
            1901 1900 1899 1899 1898 1897 1896 1895 1894 1893
            1892 1891 1890 1889 1889 1888 1887 1886 1885 1884
            1883 1882 1881 1880 1879 1878 1877 1876 1875 1874
            1873 1872 1871 1870 1869 1868 1867 1866 1865 1863
            1862 1861 1860 1859 1858 1857 1856 1855 1854 1853
            1852 1850 1849 1848 1847 1846 1845
            """),
    ),
}


POLAR_ROW: Final[int] = len(_PLAIN_LAST_COLUMN) - 1
"""The resolution-1 row the pole lies in, the last row of the lattice."""


def last_column(quadrant: str, row: int) -> int:
    """The last lattice column of a resolution-1 row, read from the table.

    Rows past the polar row have no column at all and are not asked for.
    """
    first, values = _ZONE_LAST_COLUMN[quadrant]
    if first <= row < first + len(values):
        return values[row - first]
    return _PLAIN_LAST_COLUMN[row]


def _first_column(quadrant: str) -> int:
    """The first column of a quadrant: the meridian column is the east's."""
    return 1 if quadrant[1] == "W" else 0


def standing(quadrant: str, column: int, row: int, refined: bool) -> str:
    """Where a resolution-1 address stands, from the table alone.

    One of four answers, and the one predicate the count from cells and
    the integer neighbourhood both ask:

    - ``"ordinary"``: a cell of the ordinary grid, or a descendant of one;
    - ``"border"``: the cell in the last lattice column of its row, which
      absorbs the domain border, or a descendant of it. Its children can
      be spelled under the next column -- ``NE(2004/0000(3))`` is a child
      of ``NE(2003/0000)`` -- so with ``refined`` set, the next column is
      the border too, whether or not that particular spelling exists;
    - ``"polar"``: the polar row, which holds the two caps;
    - ``"absent"``: a column before the first of its quadrant, past the
      next one, the next one without a refinement code, or any column of
      a polar row the quadrant does not reach. No such address names a
      cell.

    Args:
        quadrant: One of ``NE``, ``NW``, ``SE``, ``SW``.
        column: Resolution-1 column.
        row: Resolution-1 row.
        refined: Whether the address goes on below resolution 1.
    """
    if row > POLAR_ROW:
        return "absent"
    first, last = _first_column(quadrant), last_column(quadrant, row)
    if (
        column < first
        or last < first
        or column > last + 1
        or (column == last + 1 and not refined)
    ):
        return "absent"
    if row == POLAR_ROW:
        return "polar"
    if column >= last:
        return "border"
    return "ordinary"


def _require_ordinary(
    quadrant: str, column: int, row: int, cell: str, refined: bool = False
) -> None:
    """Refuse a cell that does not exist, or one outside the ordinary grid.

    A resolution-1 cell in the last lattice column of its row absorbs the
    domain border, and the polar row holds the caps: the centroid of such
    a cell, or of a descendant that inherits the border, follows no
    lattice formula, so a count from cells stops short of them. A child
    of the border cell spelled under the next column is one of those
    descendants, and is refused as one rather than as a spelling that
    names nothing.
    """
    place = standing(quadrant, column, row, refined)
    if place == "absent":
        raise NonExistentCellError(f"{cell!r} names no cell")
    if place == "polar":
        raise DomainError(
            f"{cell!r} lies in the polar row, whose cells have no centre on "
            "the lattice; a count from cells covers the ordinary grid only"
        )
    if place == "border" and column > last_column(quadrant, row):
        raise DomainError(
            f"{cell!r} is a child of the cell in the last lattice column of "
            "its row, spelled under the next column; that cell absorbs the "
            "domain border and has no centre on the lattice; a count from "
            "cells covers the ordinary grid only"
        )
    if place == "border":
        raise DomainError(
            f"{cell!r} lies in the last lattice column of its row, which "
            "absorbs the domain border and has no centre on the lattice; a "
            "count from cells covers the ordinary grid only"
        )


# --------------------------------------------------------------------------
# From an index to a point
# --------------------------------------------------------------------------


def cell_point(
    quadrant: str, column: int, row: int, codes: Sequence[str], cell: str = ""
) -> Point:
    """The decision point of one cell, in units.

    The centre of an ordinary cell, or the centroid of a prime-meridian
    triangle, from the quadrant, the resolution-1 column and row and the
    refinement codes alone, in integer arithmetic. A meridian cell is
    followed down the fold of :func:`itacart.boundary.meridian_child`
    until a code steps off the meridian, from which point it is an
    ordinary parallelogram on the side the offset names.

    Args:
        quadrant: One of ``NE``, ``NW``, ``SE``, ``SW``.
        column: Resolution-1 column.
        row: Resolution-1 row.
        codes: Refinement codes from resolution 2 down.
        cell: The spelling, for the error messages.

    Raises:
        NonExistentCellError: If the address names no cell.
        DomainError: If the cell lies in a resolution-1 cell that absorbs
            the domain border, or in the polar row.
    """
    _require_ordinary(quadrant, column, row, cell, bool(codes))
    y_sign = -1 if quadrant[0] == "S" else 1
    unit = SIDES[1]
    side = unit
    if column == 0:
        base = row * unit
        for position, code in enumerate(codes):
            level = 2 + position
            size = linear_refinement_ratio(level)
            sub = side // size
            sub_row, offset = meridian_child(*child_position(code, level), size)
            base += sub_row * sub
            side = sub
            if offset:
                u = abs(offset) * sub + base
                v = base
                for depth, deeper in enumerate(codes[position + 1 :]):  # noqa: E203
                    deeper_level = level + 1 + depth
                    side //= linear_refinement_ratio(deeper_level)
                    child_row, child_column = child_position(deeper, deeper_level)
                    u += child_column * side
                    v += child_row * side
                x_sign = 1 if offset > 0 else -1
                return x_sign * (u - v), y_sign * (v + side // 2)
        return 0, y_sign * (base + side // 3)
    u = (column + row) * unit
    v = row * unit
    for position, code in enumerate(codes):
        level = 2 + position
        side //= linear_refinement_ratio(level)
        child_row, child_column = child_position(code, level)
        u += child_column * side
        v += child_row * side
    x_sign = -1 if quadrant[1] == "W" else 1
    return x_sign * (u - v), y_sign * (v + side // 2)


def index_point(cell: str) -> Point:
    """The decision point of the cell an atomic index names.

    Raises:
        InvalidIndexError: If the string is not a well-formed index.
        NonAtomicIndexError: If it names more than one cell.
        ResolutionError: If it names a whole quadrant.
        NonExistentCellError: If it names no cell.
        DomainError: If the cell lies outside the ordinary grid.
    """
    components = split_components(cell)
    if len(components) < 2:
        raise ResolutionError(
            f"{cell!r} is a whole quadrant (resolution 0), which has no "
            "position on the lattice"
        )
    quadrant, base, *codes = components
    column_text, _, row_text = base.partition(RES1_SEPARATOR)
    return cell_point(quadrant, int(column_text), int(row_text), codes, cell)


def vertex_point(vertex: object) -> Point:
    """The decision point of a vertex given as an index or an integer.

    An integer is read as the :mod:`itacart.integer_index` writes it:
    checked against the range of the index and spelled out, with no
    question to the geometry, and then read like the spelling.
    """
    from .integer_index import _as_integer, _checked, _spelling

    if isinstance(vertex, str):
        return index_point(vertex)
    if _as_integer(vertex) is not None:
        return index_point(_spelling(_checked(vertex)))
    raise InvalidIndexError(
        "a vertex is an atomic index or an integer of the integer index, "
        f"not {type(vertex).__name__}"
    )


# --------------------------------------------------------------------------
# The ordinary grid
# --------------------------------------------------------------------------


def ordinary_domain(rings: Iterable[Sequence[Point]]) -> bool:
    """Whether a polygon stays clear of the cells that absorb the border.

    The question is put to the box around every vertex, in each quadrant
    it reaches: no resolution-1 cell the box reaches may lie in the last
    lattice column of its row, nor in the polar row. Inside that, every
    decision point the polygon can hold is a lattice point and names one
    cell. The box makes the answer conservative, by up to a
    resolution-1 cell, about ten kilometres; a polygon with a point on the
    boundary between two resolution-1 cells reaches only the cells on its
    own side, because no decision point lies on such a boundary.
    """
    points = [point for ring in rings for point in ring]
    xs = [x for x, _ in points]
    ys = [y for _, y in points]
    x_low, x_high, y_low, y_high = min(xs), max(xs), min(ys), max(ys)
    unit = SIDES[1]
    for hemisphere, v_low, v_high in (
        ("N", max(y_low, 0), y_high),
        ("S", max(-y_high, 0), -y_low),
    ):
        if v_high <= 0:
            continue
        row_low = v_low // unit
        row_high = (v_high - 1) // unit
        if row_high >= POLAR_ROW:
            return False
        for side, a_low, a_high in (
            ("E", max(x_low, 0), x_high),
            ("W", max(-x_high, 0), -x_low),
        ):
            if a_high <= 0:
                continue
            quadrant = hemisphere + side
            for row in range(row_low, row_high + 1):
                u_high = a_high + min(v_high, (row + 1) * unit)
                if (u_high - 1) // unit - row >= last_column(quadrant, row):
                    return False
    return True


# --------------------------------------------------------------------------
# The count
# --------------------------------------------------------------------------


def floor_sum(count: int, divisor: int, slope: int, offset: int) -> int:
    """``sum(floor((slope * i + offset) / divisor) for i in range(count))``.

    In logarithmic time, by the Euclid-like reduction that swaps the roles
    of the slope and the divisor at each step. ``divisor`` must be
    positive; the slope and the offset may have any sign.
    """
    total = 0
    n, m, a, b = count, divisor, slope, offset
    while n > 0:
        if a >= m or a < 0:
            quotient, a = divmod(a, m)
            total += quotient * (n * (n - 1) // 2)
        if b >= m or b < 0:
            quotient, b = divmod(b, m)
            total += quotient * n
        y_max = a * n + b
        if y_max < m:
            break
        n, b = divmod(y_max, m)
        m, a = a, m
    return total


class _Edge:
    """One non-vertical edge, left end first, with what the count needs.

    ``direction`` is +1 when the ring runs east along the edge and -1 when
    it runs west; ``ring`` numbers the ring the edge belongs to. A vertical
    edge is never stored: the column a point is moved into lies east of
    the point's own, so no vertical edge ever separates it from the
    points below it.
    """

    __slots__ = ("x0", "y0", "x1", "dx", "dy", "slope", "direction", "ring")

    def __init__(
        self, x0: int, y0: int, x1: int, y1: int, direction: int, ring: int
    ) -> None:
        self.x0 = x0
        self.y0 = y0
        self.x1 = x1
        self.dx = x1 - x0
        self.dy = y1 - y0
        self.slope = Fraction(self.dy, self.dx)
        self.direction = direction
        self.ring = ring

    def height(self, x: Fraction) -> Fraction:
        """The ordinate of the edge's line at ``x``."""
        return self.y0 + (x - self.x0) * self.slope

    def keeps_below(self, x: int, y: int) -> bool:
        """Whether the edge passes below ``(x, y)`` moved east, then north.

        The point must lie in the edge's columns, ``x0 <= x < x1``. On the
        edge itself the move decides: east carries the point above an edge
        that falls or runs flat, and below one that rises.
        """
        line = self.y0 * self.dx + (x - self.x0) * self.dy
        target = y * self.dx
        return line < target or (line == target and self.dy <= 0)


class _Rings:
    """The rings of a polygon or multipolygon, as edges, and the fill rule."""

    def __init__(self, polygons: Sequence[Sequence[Sequence[Point]]]) -> None:
        self.part: list[int] = []
        self.exterior: list[bool] = []
        self.edges: list[_Edge] = []
        for part, polygon in enumerate(polygons):
            for position, ring in enumerate(polygon):
                number = len(self.part)
                self.part.append(part)
                self.exterior.append(position == 0)
                for (xa, ya), (xb, yb) in zip(ring, list(ring[1:]) + list(ring[:1])):
                    if xa < xb:
                        self.edges.append(_Edge(xa, ya, xb, yb, 1, number))
                    elif xb < xa:
                        self.edges.append(_Edge(xb, yb, xa, ya, -1, number))

    def filled(self, winding: dict[int, int]) -> bool:
        """The fill rule, from the winding number of every ring at a point.

        A polygon holds the point when its exterior winds around it and
        none of its holes does; the multipolygon holds it when one of its
        polygons does.
        """
        outer: set[int] = set()
        holed: set[int] = set()
        for ring, turns in winding.items():
            if turns:
                (outer if self.exterior[ring] else holed).add(self.part[ring])
        return bool(outer - holed)


def _order(edges: Sequence[_Edge], x: Fraction, after: bool) -> list[_Edge]:
    """The edges bottom to top just east of ``x``, or just west of it."""
    if after:
        return sorted(edges, key=lambda edge: (edge.height(x), edge.slope))
    return sorted(edges, key=lambda edge: (edge.height(x), -edge.slope))


def _crossings(
    start: Sequence[_Edge], left: Fraction, right: Fraction
) -> list[Fraction]:
    """Where two edges of a slab cross strictly inside it.

    ``start`` is the slab's edges in their order just east of ``left``.
    Two edges that span the slab cross inside it exactly when that order
    and the order just west of ``right`` disagree about them, so only the
    pairs whose order flips are solved for.
    """
    end = _order(start, right, after=False)
    if all(a is b for a, b in zip(start, end)):
        return []
    rank = {id(edge): position for position, edge in enumerate(end)}
    found: set[Fraction] = set()
    for i, lower in enumerate(start):
        for upper in start[i + 1 :]:  # noqa: E203
            # A pair whose order flips is not parallel -- parallel edges keep
            # their order, and the sort is stable for the collinear ones --
            # and it crosses once, strictly inside the slab.
            if rank[id(lower)] > rank[id(upper)]:
                found.add(
                    (
                        upper.y0
                        - lower.y0
                        + lower.x0 * lower.slope
                        - upper.x0 * upper.slope
                    )
                    / (lower.slope - upper.slope)
                )
    return sorted(found)


def _ceiling(x: Fraction, side: int) -> int:
    """The first column at or east of ``x``."""
    return -((-x) // side)


class _Counter:
    """The count of one resolution over one set of rings."""

    def __init__(self, rings: _Rings, resolution: int) -> None:
        self.rings = rings
        self.side = SIDES[resolution]

    def _below(self, edge: _Edge, first: int, stop: int, meridian: bool) -> int:
        """How many decision points lie below ``edge`` over columns ``first..stop-1``.

        Counted from a floor every edge shares, so that only differences
        mean anything. In column ``m`` the ordinary points are
        ``(2n + 1) * side / 2`` and the edge keeps below it every ``n`` up
        to ``floor((N - side * dx / 2 - strict) / (side * dx))``, where
        ``N / dx`` is the edge's height there and ``strict`` is 1 when a
        point on the edge counts as above it. Column 0 holds the meridian
        centroids instead, ``(3j + 1) * side / 3`` north and its mirror
        south.
        """
        side, dx, dy = self.side, edge.dx, edge.dy
        strict = 1 if dy <= 0 else 0
        slope = side * dy
        offset = edge.y0 * dx - edge.x0 * dy - (side // 2) * dx - strict
        divisor = side * dx
        total = floor_sum(stop - first, divisor, slope, slope * first + offset)
        if meridian:
            total -= offset // divisor
            bound = (edge.y0 * dx - edge.x0 * dy - strict) // ((side // 3) * dx)
            total += (bound + 2) // 3 if bound >= 0 else -((1 - bound) // 3)
        return total

    def _bands(self, order: Sequence[_Edge], first: int, stop: int) -> int:
        """The points of the bands the fill rule keeps, over some columns."""
        rings = self.rings
        meridian = first <= 0 < stop
        winding: dict[int, int] = {}
        outer: dict[int, int] = {}
        holes: dict[int, int] = {}
        kept = 0
        total = 0
        for edge in order:
            below = kept > 0
            ring = edge.ring
            old = winding.get(ring, 0)
            new = old + edge.direction
            winding[ring] = new
            if (old == 0) != (new == 0):
                part = rings.part[ring]
                before = outer.get(part, 0) > 0 and holes.get(part, 0) == 0
                change = 1 if new else -1
                if rings.exterior[ring]:
                    outer[part] = outer.get(part, 0) + change
                else:
                    holes[part] = holes.get(part, 0) + change
                after = outer.get(part, 0) > 0 and holes.get(part, 0) == 0
                kept += int(after) - int(before)
            if below != (kept > 0):
                points = self._below(edge, first, stop, meridian)
                total += points if below else -points
        return total

    def count(self) -> int:
        """Sweep the slabs between the abscissas of the vertices."""
        side = self.side
        edges = self.rings.edges
        starts: dict[int, list[_Edge]] = {}
        for edge in edges:
            starts.setdefault(edge.x0, []).append(edge)
        abscissas = sorted({e.x0 for e in edges} | {e.x0 + e.dx for e in edges})
        total = 0
        active: list[_Edge] = []
        for left, right in zip(abscissas, abscissas[1:]):
            active = [edge for edge in active if edge.x1 > left]
            active.extend(starts.get(left, ()))
            first, stop = -((-left) // side), -((-right) // side)
            if first >= stop:
                continue
            low, high = Fraction(left), Fraction(right)
            start = _order(active, low, after=True)
            inner = _crossings(start, low, high)
            if not inner:
                total += self._bands(start, first, stop)
                continue
            bounds = [low, *inner, high]
            for low, high in zip(bounds, bounds[1:]):
                first, stop = _ceiling(low, side), _ceiling(high, side)
                if first < stop:
                    total += self._bands(_order(active, low, after=True), first, stop)
        return total


def count(polygons: Sequence[Sequence[Sequence[Point]]], resolution: int) -> int:
    """The number of cells of ``resolution`` a polygon of points holds.

    ``polygons`` is a list of polygons, each a list of rings whose first
    is the exterior, each ring a list of points in units. The caller has
    checked the resolution and that :func:`ordinary_domain` holds.
    """
    return _Counter(_Rings(polygons), resolution).count()


class Oracle:
    """The same rule, asked point by point, for a fill that names cells.

    Edges are kept in buckets of columns, so that a question reads only
    the edges that can pass below the point.
    """

    def __init__(self, polygons: Sequence[Sequence[Sequence[Point]]]) -> None:
        self.rings = _Rings(polygons)
        edges = self.rings.edges
        self.buckets: dict[int, list[_Edge]] = {}
        if not edges:
            self.low, self.width = 0, 1
            return
        self.low = min(edge.x0 for edge in edges)
        high = max(edge.x1 for edge in edges)
        self.width = max(1, -(-(high - self.low) // len(edges)))
        for edge in edges:
            first = (edge.x0 - self.low) // self.width
            last = (edge.x1 - 1 - self.low) // self.width
            for bucket in range(first, last + 1):
                self.buckets.setdefault(bucket, []).append(edge)

    def keeps(self, point: Point) -> bool:
        """Whether the rule counts the cell whose decision point this is."""
        x, y = point
        winding: dict[int, int] = {}
        for edge in self.buckets.get((x - self.low) // self.width, ()):
            if edge.x0 <= x < edge.x1 and edge.keeps_below(x, y):
                winding[edge.ring] = winding.get(edge.ring, 0) + edge.direction
        return self.rings.filled(winding)


def _cross(origin: Point, a: Point, b: Point) -> int:
    """Twice the signed area of the triangle ``origin, a, b``."""
    return (a[0] - origin[0]) * (b[1] - origin[1]) - (a[1] - origin[1]) * (
        b[0] - origin[0]
    )


def _meets_open(a: Point, b: Point, corners: Sequence[Point]) -> bool:
    """Whether the closed segment ``ab`` meets an open convex polygon.

    ``corners`` run counter-clockwise. The two are apart when the segment
    lies on the outer closed side of one of the polygon's edge lines, or
    the polygon lies on one closed side of the segment's line. Every
    ``False`` is such a separation, so it is never wrong; a ``True`` for a
    pair some other line would separate only costs a deeper look.
    """
    for p, q in zip(corners, [*corners[1:], *corners[:1]]):
        if _cross(p, q, a) <= 0 and _cross(p, q, b) <= 0:
            return False
    sides = [_cross(a, b, corner) for corner in corners]
    return not (min(sides) >= 0 or max(sides) <= 0)


#: A segment in a region's frame with its box: ``(a0, a1, b0, b1, u_low,
#: u_high, v_low, v_high)``.
_Segment = tuple[int, int, int, int, int, int, int, int]


class Region:
    """The rule over whole convex cells, for the pruning of a descent.

    A fill descends from coarse cells to fine ones and stops early where
    it can: a cell no edge of the polygon passes through lies wholly on
    one side of the outline, so the rule decides every decision point in
    it at once, by asking about any one point inside. This is that
    question, answered in integers like the rule itself, so a fill that
    uses it names exactly the cells the count counts, whether or not the
    polygon is valid on the plane.

    Cells are given by their corners in the frame of one quadrant's
    lattice -- ``u = sx*x + sy*y``, ``v = sy*y``, with the quadrant's signs
    -- or, with no quadrant, on the plane itself; the squares of a descent,
    which are most of the questions, by their two extreme corners. Every
    edge of every ring is kept here, the vertical ones too: they decide
    nothing about a point, but they do split a cell.
    """

    def __init__(
        self,
        polygons: Sequence[Sequence[Sequence[Point]]],
        oracle: Oracle,
        quadrant: str | None,
    ) -> None:
        self.oracle = oracle
        self.x_sign = 0 if quadrant is None else (-1 if quadrant[1] == "W" else 1)
        self.y_sign = 0 if quadrant is None else (-1 if quadrant[0] == "S" else 1)
        segments: list[_Segment] = []
        for polygon in polygons:
            for ring in polygon:
                for a, b in zip(ring, [*ring[1:], *ring[:1]]):
                    if a != b:
                        (a0, a1), (b0, b1) = self._frame(a), self._frame(b)
                        segments.append(
                            (
                                a0,
                                a1,
                                b0,
                                b1,
                                min(a0, b0),
                                max(a0, b0),
                                min(a1, b1),
                                max(a1, b1),
                            )
                        )
        self.segments = segments
        self.buckets: dict[int, list[_Segment]] = {}
        self.low = min(segment[4] for segment in segments)
        high = max(segment[5] for segment in segments)
        self.width = max(1, -(-(high - self.low) // len(segments)))
        for segment in segments:
            first = (segment[4] - self.low) // self.width
            last = (segment[5] - self.low) // self.width
            for bucket in range(first, last + 1):
                self.buckets.setdefault(bucket, []).append(segment)

    def _frame(self, point: Point) -> Point:
        """A plane point in this region's frame."""
        if not self.x_sign:
            return point
        x, y = point
        return self.x_sign * x + self.y_sign * y, self.y_sign * y

    def _plane(self, point: Point) -> Point:
        """A point of this region's frame on the plane."""
        if not self.x_sign:
            return point
        u, v = point
        return self.x_sign * (u - v), self.y_sign * v

    def _candidates(self, u_low: int, u_high: int) -> Iterable[_Segment]:
        """The segments whose columns may reach from ``u_low`` to ``u_high``."""
        first = (u_low - self.low) // self.width
        last = (u_high - self.low) // self.width
        if last - first >= len(self.buckets):
            return self.segments
        return (
            segment
            for bucket in range(first, last + 1)
            for segment in self.buckets.get(bucket, ())
        )

    def meets(self, corners: Sequence[Point]) -> bool:
        """Whether an edge of the polygon passes through an open convex cell."""
        ring = list(corners)
        if sum(_cross((0, 0), p, q) for p, q in zip(ring, [*ring[1:], *ring[:1]])) < 0:
            ring.reverse()
        u_low, u_high = min(c[0] for c in ring), max(c[0] for c in ring)
        v_low, v_high = min(c[1] for c in ring), max(c[1] for c in ring)
        for a0, a1, b0, b1, low, high, bottom, top in self._candidates(u_low, u_high):
            if high <= u_low or low >= u_high or top <= v_low or bottom >= v_high:
                continue
            if _meets_open((a0, a1), (b0, b1), ring):
                return True
        return False

    def meets_box(self, u_low: int, v_low: int, u_high: int, v_high: int) -> bool:
        """Whether an edge of the polygon passes through an open square.

        A segment and a square of the frame lie apart along one of the
        square's axes, which their boxes tell, or along the segment's
        normal, when the four corners lie on one closed side of its line.
        """
        for a0, a1, b0, b1, low, high, bottom, top in self._candidates(u_low, u_high):
            if high <= u_low or low >= u_high or top <= v_low or bottom >= v_high:
                continue
            du, dv = b0 - a0, b1 - a1
            south, north = du * (v_low - a1), du * (v_high - a1)
            west, east = dv * (u_low - a0), dv * (u_high - a0)
            sides = (south - west, south - east, north - east, north - west)
            if min(sides) < 0 < max(sides):
                return True
        return False

    def holds(self, corners: Sequence[Point]) -> bool:
        """The rule at the cell's centroid, for a cell no edge passes through.

        The centroid of a cell of the hierarchy is a whole number of units:
        a square's side and a triangle's are whole multiples of six.
        """
        count = len(corners)
        centroid = (
            sum(c[0] for c in corners) // count,
            sum(c[1] for c in corners) // count,
        )
        return self.oracle.keeps(self._plane(centroid))

    def holds_box(self, u_low: int, v_low: int, u_high: int, v_high: int) -> bool:
        """The rule at a square's centre, for a square no edge passes through."""
        centre = (u_low + u_high) // 2, (v_low + v_high) // 2
        return self.oracle.keeps(self._plane(centre))


__all__ = [
    "GRID_STEP",
    "POLAR_ROW",
    "Oracle",
    "Point",
    "Region",
    "SIDES",
    "UNITS_PER_METRE",
    "cell_point",
    "count",
    "floor_sum",
    "index_point",
    "last_column",
    "ordinary_domain",
    "vertex_point",
]

# Changelog

Format based on [Keep a Changelog](https://keepachangelog.com/1.1.0/);
versioning follows [SemVer](https://semver.org/).

## [1.3.0] - 2026-12-18

The neighbourhood in integer arithmetic. `get_neighbor`, `grid_disk` and
`grid_ring` read the index into whole numbers, take their steps on the lattice
and write the cells back, with no cell outline, geodesic or floating-point
comparison on the way: the answer is the same on every machine, and it comes
two to three orders of magnitude sooner. They take one cell, and they answer
on the ordinary grid, short of the cells that absorb the domain border and of
the polar row, as the counts from cells do. A new `get_parent_atom_cell` gives
the parent of one cell without parsing a composition. The meridian triangles
of resolutions 11 to 13 get all their neighbours back, in the disks and in
the edge relations. Every other public function answers as in 1.2.2, and the
indices, the integer index, the TreeBlob, the DataTreeBlob, the GeometryBlob
and the hashes do not change.

### Added

- **`get_parent_atom_cell(index, target_res=None)`**, the parent of one cell
  read off its spelling: the same prefix `get_parent` returns for every atomic
  index, `target_res` included, and the same refusals, at thirteen times its
  speed at resolution 13 (281 000 against 21 000 calls a second on the
  population below). An index with a comma is refused with
  `NonAtomicIndexError`.

### Changed

What changes for a caller of 1.2.2, measured.

- **One cell.** `get_neighbor`, `grid_disk` and `grid_ring` refuse an index
  holding several cells with `NonAtomicIndexError`, and they look for the
  comma before anything else is read, so a malformed index with a comma is
  refused for the comma. `get_neighbor` returns `str | None` and the other two
  `list[str]`; for several cells, call them once per cell of `decompose()`.
  `dedupe` and `flatten` stay in the signatures and have no effect.
- **The ordinary grid.** The three refuse with `DomainError` a cell lying in a
  resolution-1 cell that absorbs the domain border -- the last lattice column
  of every row, in every quadrant, the extension zones included -- or in the
  polar row, and every descendant of either, the children spelled under the
  next column included, whatever `k_distance` is, zero included; and they
  refuse a step into such a cell or past the last column of a row, which at
  the latitude limits of the extension zones is a step into the other
  quadrant. At resolution 1 that is 4 002 of the 5 100 221 cells as origins --
  4 000 of the last column and the two polar caps -- and 8 837 more whose
  unit disk reaches them under `chebyshev` (5 709 under `manhattan`). 1.2.2
  answered all of them, by measuring the cell outlines. `are_neighbor_cells`,
  `cell_to_edges` and `cells_to_directed_edge` read the integer frame on the
  ordinary grid and fall back to that route along the border, so they still
  answer there; `deflect` keeps it throughout.
- **Two directions of a meridian triangle.** On the side of its base a
  triangle names the two corners of the base: `SE` and `SW` in the north, `NE`
  and `NW` in the south. 1.2.2 returned, for `SE` in the north and `NW` in the
  south, the triangle below, which touches the base only at its middle: a tie
  between two floating-point distances, broken one way in each hemisphere. The
  triangle below is in the `chebyshev` disk, as before.
- **Everything else answers as in 1.2.2.** On 1 430 cells -- twenty per
  quadrant and resolution, thirty more per resolution at the prime meridian
  and the equator, resolutions 1 to 13 -- eight directions and the two unit
  disks of each, 14 300 answers in all, 14 193 are identical. The other 107
  are the 63 triangle directions above, 40 refusals of four cells of the last
  column, and the 4 answers about a triangle at resolution 12 that the next
  section corrects, each equal to the exact contact between the cells. The
  edges `cell_to_edges` gives, and `are_neighbor_cells` asked from both sides,
  are identical for 1 429 of the 1 430 cells; the other is that triangle.

### Fixed

- **Greenwich.** At resolutions 11 to 13 a meridian triangle could lose
  neighbours in 1.2.2: the triangle below it, met at the middle of its base,
  and, under `manhattan`, the two cells under the halves of its base, read as
  touching it at a point. The base lies one or two units in the last place of
  the latitude above the cells under it, and the middle of the base is no
  vertex of the triangle's ring, which a vertex-to-vertex snap cannot repair.
  The disks of the two cells then disagreed about each other. Enumerated over
  every cell within three columns of the prime meridian in windows of 24 rows
  at five latitudes, both hemispheres, resolutions 9 to 13 -- 8 190 cells, 1 170
  of them triangles -- 1.2.2 got 90 of the 702 triangles of resolutions 11 to
  13 wrong under `chebyshev` and 82 under `manhattan`, always by missing cells,
  never by adding one, and 242 pairs of disks disagreed; resolutions 9 and 10,
  and every cell that is not a triangle, were right. `cell_to_edges` lost the
  same 82 triangles' base halves. In 1.3.0 every disk and every edge set is
  the exact contact between the cells, and every pair is symmetric.
- The docstrings of the three functions say what they do. Those of `grid_disk`
  and `grid_ring` promised a `DomainError` at the cells along the border that
  1.2.2 never raised, and that of `get_neighbor` a `ResolutionError` below
  resolution 1, where it answered.
- `count_cells_in_rings` and `count_cells_in_blob` refused a child of a
  last-column cell spelled under the next column, such as `NE(2004/0000(3))`,
  as a spelling that names no cell. The cell exists; it is refused as lying in
  the cell that absorbs the border, with the `DomainError` the other cells
  along the border get.

### Performance

Calls a second, 1.2.2 against 1.3.0, on 300 distinct cells per line from
`geo_to_cell` at longitudes U(-60, 60) and latitudes U(-50, 50), seed
20261217, with every cache of the package emptied before each line; the two
versions side by side on one machine, Linux, Python 3.13, two cores.

| | Res 3 | Res 9 | Res 13 |
|---|---:|---:|---:|
| `get_neighbor(c, "N")` | 658 → 149 789 | 168 → 86 208 | 100 → 80 453 |
| `grid_disk(c, 1)` | 202 → 33 013 | 68 → 25 224 | 44 → 22 480 |
| `grid_disk(c, 1, "manhattan")` | 205 → 58 108 | 70 → 39 660 | 44 → 35 421 |
| `grid_ring(c, 1)` | 215 → 39 854 | 70 → 26 700 | 40 → 22 988 |
| `grid_ring(c, 1, "manhattan")` | 211 → 63 939 | 70 → 43 651 | 42 → 40 557 |

A unit disk at resolution 13 makes 432 function calls under `chebyshev` and
231 under `manhattan`, against 210 496 in 1.2.2, and no cache is kept: a cell
asked twice costs what it cost the first time.

### Known limitations

- **The ordinary grid** is where the three functions answer, as above. Along
  the border, `are_neighbor_cells` and `cell_to_edges` answer from the cell
  outlines, as in 1.2.2.

## [1.2.2] - 2026-12-15

An exact count for a polygon whose vertices are cells. Two new functions count
such a polygon from its cells, in integers, and `count_internal_cells` and
`polyfill` give a polygon in degrees whose every vertex lies on the lattice
the same reading. Counts and fills of such a polygon change where release
1.2.1 departed from the exact count; every other polygon is read as in 1.2.1.
The GeometryBlob, the encoder and the decoder, the indices, the TreeBlob, the
DataTreeBlob and the hashes do not change.

### Added

- **`count_cells_in_rings(rings, resolution, geometry_type="POLYGON")`**
  counts the cells of `resolution` a polygon of cells holds. A ring is a list
  of atomic indices or of integers of the integer index, mixed if need be; a
  POLYGON is a list of rings, exterior first, and a MULTIPOLYGON a list of
  polygons, as `encode_geometry` takes them. Points and lines count 0.
- **`count_cells_in_blob(blob, resolution)`** counts the polygon a GeometryBlob
  carries, read from its bytes: the components and the order of their parts
  give the exteriors and the holes. The header's edge and densification models
  do not change the count, because the densification a producer declares is in
  the cells it wrote.
- Both read a vertex at the centre of its cell, or at the centroid of a
  prime-meridian triangle, in whole sixths of a centimetre computed from the
  index. No float, trigonometric function or geometry engine takes part in a
  decision, so the count is exact and the same on every machine. Every edge
  runs straight on the sinusoidal plane between two vertices, whatever its
  length, and nothing is densified. A centre on the outline is moved an
  infinitesimal distance east and, on an edge running exactly east-west,
  north: west and south edges keep the centres on them, east and north edges
  do not, in every quadrant alike, so counts add up across any cut, the
  equator and the prime meridian included. The vertices may be cells of any
  resolution, and the cells counted of any other, 1 to 13.
- **A fill rule for rings that cross or touch**, as a polygon's rings can
  once its vertices are moved to the centres of their cells: for each polygon,
  the cells its exterior winds around and none of its holes does; then every
  cell some polygon holds. A ring's direction does not matter. On synthetic
  polygons it is the area `shapely.make_valid(method="structure")` builds from
  the same rings, at every decision point off the outline.

### Changed

- **A polygon in degrees whose every vertex lies on the lattice is counted
  exactly.** `count_internal_cells`, and `polyfill` under `center`, read a
  polygon whose every vertex the vertex move of 1.2.1 reaches -- within a
  micrometre of a point of the five-millimetre plane grid or of a meridian
  centroid, in every ring of every part -- and which stays clear of the cells
  that absorb the domain border and of the polar row, as the functions above
  read its cells: in integers, every edge straight, nothing densified, a
  centre on the outline moved east and then north. `polyfill` names exactly
  the cells the count counts, and the squares its descent keeps or drops whole
  are asked about by the same rule, so a polygon valid in degrees whose rings
  touch on the plane is filled as it is counted. `intersects` and `contains`
  read such a polygon's edges straight as well, with the vertices as
  projected, and the three rules still nest. A polygon with a single vertex
  off the lattice, or reaching the border, is read as in 1.2.1, bit for bit.

  **The counts and fills of such a polygon change** wherever 1.2.1 departed
  from its exact count. Measured on one Linux machine:
  - an edge between east and 1:100 north of east, where the shift sent every
    centre on the edge to the other side, or within about 0.05 degrees of the
    shift's own direction, where the rounding of the shifted point did: by 3
    to 10 cells, on south and north edges carrying nine lattice points between
    their ends;
  - a centre within a micrometre of an edge, which the shift moved across it:
    by up to four cells, for edges of 130 to 500 m whose lattice steps have no
    common factor;
  - an edge at least as long as the densification threshold -- 505.1 m at
    resolution 13, one kilometre at the others, measured on the ellipsoid --
    which was read as a geodesic: an edge of 499.99 m on the plane, 523 m on
    the ellipsoid near (-47, -22), moved a count of twenty million cells by
    8 730.

  The circle of 706 758 480 cells drawn through a thousand centroids, and its
  cuts, count what they counted in 1.2.1: none of its edges is of these kinds.
  A polygon whose rings cross on the plane, though not in degrees, is counted
  by the fill rule above. A polygon not valid in degrees is still refused, and
  so is one the vertex move makes invalid.
- `count_internal_cells` counts a polygon on the lattice in the calling
  process, whatever `n_jobs` says: the count is a sweep of the outline.
- The unit tests are no longer a pre-push hook. The hook was written to run in
  under a second and had grown to most of an hour; the CI runs the same tests
  on every combination it tests.

### Fixed

- **The outline of a cell holds its descendants.** `cell_to_polygon` returns
  a cell's corners, which lie on the lattice, and 1.2.1 read the kilometre
  edges of a resolution-3 cell as geodesics: its outline held 39 cells more
  than its ten billion resolution-13 descendants near (-47, -22), and 26 more
  near (10, 45). It now holds them exactly, at every resolution.
- The Quick Start of the README runs as written; its parcel was
  `Polygon([...])`. A test runs it.
- A test of the GeoJSON round trip named the southern cap among the families
  the trip keeps, where the family it tests is the northern cap.

### Known limitations

- **A count, not an area.** The edges are straight between cells: a polygon
  follows a geodesic as closely as the cells written along it do, and its
  count is that polygon's.
- **The ordinary grid.** A polygon whose box reaches a resolution-1 cell of
  the last lattice column of a row, or of the polar row, is refused by the
  counts from cells with a `DomainError`, up to one such cell, about ten
  kilometres, short of them: those cells and their descendants along the
  border have no centre on the lattice. `count_internal_cells` counts such a
  polygon from its outline in degrees, as in 1.2.1.
- **Off the lattice, the machine still decides** what it decided in 1.2.1:
  near the points densification adds to a long edge, and near a vertex the
  vertex move does not reach. Both are stated in `count_internal_cells`.

## [1.2.1] - 2026-11-21

A correction to the rule that keeps a cell by its centre. Since 1.0.0 a centre
lying exactly on the outline was kept by no region, and which centres lay
exactly on it depended on the platform. Counts and fills change where that
happened, which for a polygon drawn through cell centroids is all along its
outline, and the vertices of such a polygon are now read alike on every
platform. No name, parameter or type changes.

### Fixed

- **A centre on the outline is kept by exactly one side of it.** Under
  `center` -- the default of `polyfill` and the rule of
  `count_internal_cells` -- a cell is kept when its centre lies inside the
  geometry, and a centre exactly on the outline is not inside. Such a centre
  was dropped by the polygon and by its neighbour across a shared edge. The
  centre is now tested one micrometre east and ten nanometres north of where
  it lies, on the sinusoidal plane, so that a centre on an edge falls on one
  side of it: west and south edges keep the centres on them, east and north
  edges do not. With it, three defects go:
  - the count depended on the platform. Whether a centre landed exactly on
    the line, or a unit in the last place to either side of it, was decided
    by the C library that computed the projection, and two machines could
    give two counts for one polygon. For a polygon drawn through cell
    centroids the decision is now the lattice's: the count is the exact count
    of lattice points under the same half-open rule, except in the two cases
    under Known limitations that are the same on every machine, and the
    vertices are read alike everywhere (next item);
  - the count was biased low. Of the lattice points on the outline of such a
    polygon, about half were lost: a square of 1 000 by 1 000 resolution-13
    cells counted 998 001, its interior, where it now counts 1 000 000;
  - counts did not add up. A polygon cut in two along a row of centres lost
    every centre on the cut, 29 999 of them for a circle of 706 758 480 cells,
    and the prime-meridian triangles and the polar caps, whose centroids lie
    on the meridian, were dropped by both sides of an outline running along
    it. The parts now add up to the whole, in the count and in the fill.

  **The counts and fills of a polygon with its vertices at cell centres
  change wherever a centre lies on its outline**, and `polyfill` under
  `center` changes with the count, as the two must agree: the index and the
  TreeBlob of such a fill change, and the GeometryBlob of its vertices does
  not. Elsewhere the shift changes the decision only for a centre within about
  a micrometre of the outline, a limitation below. The twenty counts
  frozen from release 1.1.0 are unchanged. Against release 1.2.0, on one Linux
  machine, the count of one of 160 random polygons at resolutions 6 to 10
  moved, by one cell, and none of their fills at resolutions up to 7; at
  resolution 13, where a cell is a centimetre wide, the count of 34 of 39
  random polygons moved, by at most six cells in counts of up to two billion.
- **A vertex drawn on the lattice is read as drawn, on every machine.** The
  vertices reach the plane through the projection, whose last bits differ
  between C libraries by a few nanometres, and the shift puts some centres
  that close to an edge. Under `center`, in the count and in the fill, a
  projected vertex within a micrometre, in each coordinate, of a point of the
  five-millimetre plane grid -- which holds every corner and every centre of
  an ordinary cell, at every resolution -- is now moved onto that point, and
  one within a micrometre of a prime-meridian triangle's centroid onto that
  centroid, before anything is tested. The move uses only division, rounding,
  multiplication and addition, so the moved vertex is the same number on every
  machine. A corner or centroid this package returns in degrees projects back
  at most 7.5 nanometres from its point. The centroids of border-absorbing
  cells and polar caps are not moved, nor is any vertex farther than the
  micrometre, which a lattice vertex written with eleven decimals of a degree
  or fewer can be; twelve keep every one within it. A polygon the move makes
  invalid is refused, as any invalid polygon is; one the projection had
  already made invalid on the plane, such as the union of the cells of the
  paper's Figure 7(a), is not refused, as it was not before. `intersects` and
  `contains` read the vertices as projected, as before.
- Handed the reingested outline of one of the two cells of row 999 that
  absorb the border in the eastern quadrants, `NE(0001/0999)` and
  `SE(0001/0999)`, `polyfill` under `center` now answers the cap of their own
  hemisphere instead of raising: the outline's edge along the meridian runs
  through the cap's centroid, and the shift sends that centroid east, into
  the figure. The other four cells of the row still raise. The `interop`
  module and the page on geographic and grid geometry say so, and the page no
  longer shows a figure of a border screen the package no longer has.

### Known limitations

Stated in `count_internal_cells`, summarised in `polyfill`, and pinned by named
tests: by number where the number is the same on every machine, by existence
where it is not.

Where the rule departs from the exact count of centres, **alike on every
machine** -- given vertices on the lattice and no edge densified:

- **An edge along the shift.** The shift points 1:100 north of east on the
  plane, and a centre on an edge running that way stays on it after the
  shift; its side is settled by the rounding of the shifted point, not by the
  rule. At 22 degrees of latitude, in three quadrants, on edges carrying nine
  lattice points between their ends, the count departed from the exact one by
  up to ten cells for edges within 0.053 degrees of that direction, and by
  none from 0.06 degrees on.
- **A centre nearer an edge than the shift.** A centre not on the outline but
  nearer to it than the shift's component across the edge, at most a
  micrometre, changes side, tie or not; one exactly that far lands on the edge,
  a near tie the arithmetic decides. On a polygon drawn through cell centroids
  that takes an edge whose direction on the lattice has no short step: edges of
  130 to 500 m with no common factor in their steps moved the count by up to
  four cells each, and edges up to 80 m by none. On any other polygon it is all
  the shift changes.

What **still depends on the machine** -- points the vertex move does not reach:

- **An edge the fill or the count densifies.** A polygon arrives in longitude
  and latitude, and an edge at least as long as the densification threshold --
  505.1 m at resolution 13, one kilometre at the others -- is read as a
  geodesic and gains points that are not on the lattice; near them the
  decision is the platform's again. A polygon whose edges are straight on the
  plane is counted as drawn only while every edge stays below the threshold,
  with a margin, because the length is computed with the C library too. On a
  square of 20 km at resolution 13, with the C library's results moved by a
  unit in the last place to stand for four other platforms, a vertex every
  400 m kept the count exact on all four, and the corners alone let it move by
  one cell on three.
- **A vertex not on the lattice.** A vertex the move does not reach is where
  the projection puts it, give or take the last bits, and a centre landing
  within a few nanometres of an edge through it is decided by them. Nothing
  makes that systematic, as a tie does; at resolution 13 a centre lies within
  a nanometre of an edge, on average, once in fifty kilometres of outline, and
  of 39 random polygons of 100 to 400 m, with their coordinates moved by a
  unit in the last place to stand for six other platforms, two moved by one
  cell. The centroids of border-absorbing cells and polar caps are vertices of
  this kind.

## [1.2.0] - 2026-11-17

The count asks a whole level of its descent at a time. The counts are the ones
release 1.1.0 returns; what changes is how long they take, how workers start,
and a dependency the count now imports. With them come corrections to the
documentation and the declaration of a limitation at the poles.

### Changed

- `count_internal_cells` evaluates its descent a level at a time, in arrays.
  The nodes, the squares and the predicates are those of release 1.1.0: every
  square is built with the same floating-point arithmetic in the same order
  and asked the same prepared predicates, with one Shapely call for up to
  50 000 squares instead of one call per square. A leaf is decided by its
  centre, which is the answer the three questions of 1.1.0 give on a valid
  geometry; where the polygon's piece on the lattice is not a valid geometry,
  the leaf is asked those three questions. The counts are identical. They are
  pinned against twenty counts taken with 1.1.0 and against the recursive
  descent of 1.1.0, which stays in the package as the reference: on the public
  cases, and on 600 random polygons in the plane of the lattice, a number the
  release check raised to 15 000 with no divergence. Serially, on one Linux
  machine with two cores, Python 3.12, Shapely 2.2 and GEOS 3.14, a square
  kilometre at resolution 13 went from 34 s to 0.74 s, and a one-degree box at
  resolution 9 from 43 s to 1.25 s. The gain is the ordinary cells'. The walks
  of the last lattice column of a row, the polar row, the caps and the
  prime-meridian column still descend one node at a time, and a patch of the
  polar row that took 34 s at resolution 11 in 1.1.0 still does.
- **`count_internal_cells(..., n_jobs > 1)` spreads a large descent over
  processes instead of threads, started by `spawn` on every system, Linux
  included. A script whose count reaches the processes now needs an
  `if __name__ == "__main__":` guard around its entry point, on every system:
  without it each worker runs the script again as it starts, and the count
  fails with `BrokenProcessPool`.** A notebook needs no guard, and a count too
  small to repay starting the workers stays in the calling process and needs
  none either. `spawn`, and not the platform's default, because a process
  forked from a parent with another thread alive -- a notebook kernel, a
  server -- can deadlock, and Python warns that it may. In 1.1.0 two threads
  made the count 4.1 times slower than one, for the one-degree box at
  resolution 7; on two processes the box at resolution 9 takes 0.73 s against
  1.25 s on one. The count does not depend on `n_jobs`.
- `polyfill` runs in the calling thread whatever `n_jobs` says. In 1.1.0 it
  spread its descent over threads, and two threads made it 3.9 times slower
  than one, for the one-degree box at resolution 5. The parameter is accepted
  and validated as before, and the fill is the same.
- `numpy` is a declared runtime dependency, from 1.14, the floor Shapely 2.0
  already requires, so installing the package installs nothing new. The
  batched count imports it.
- The package summary reads "Mapping — Designed" where it read
  "Mapping-Designed".

### Removed

- The `parallel` extra. It installed `joblib`, which no module of the package
  ever imported. Asked for `itacart[parallel]`, pip still installs the
  package, and warns that it provides no such extra.

### Fixed

- The documentation promised what the package did not do. The installation
  page and the README said the `parallel` extra filled cells across several
  processes, and the page on cell filling that spreading the fill over workers
  paid off for large parcels. In 1.1.0 the fill used threads with or without
  the extra, and was slower on two of them. The pages now say what `n_jobs`
  does.
- The page on the TreeBlob said a blob holds one quadrant. It holds one group
  per quadrant the index names, and the page now encodes an index over three
  quadrants and reads it back whole.
- The docstring of `cell_to_boundary` said a trapezoid could keep three or
  five vertices. A ring has three or four: the trapezoid's outer side is
  carried onto the border rather than cut by it.

### Known limitations

Stated in the modules that own it, `hierarchy` and `cells`, and pinned by named
tests that fail when it is lifted.

- **The cell that holds a pole at resolution 10 is not refined.**
  `get_children` raises `GeometryError` for it as its result is iterated, and
  so do `cell_to_children`, which is the same function, and `get_descendants`,
  `uncompact_cells` and `cells_to_intervals` that go from resolution 10 to 11
  there; `count_internal_cells`, `polyfill`, `from_geojson` and
  `from_geodataframe` raise it for a geometry that reaches the cell, from
  resolution 11. Inside the cell, at resolutions 11 and 12, `geo_to_cell` can
  answer with a spelling that names no cell, and so can `latlng_to_cell`,
  `sinusoidal_to_cell`, `vertex_to_cell`, and `from_geojson` and
  `from_geodataframe` for a point: `is_valid_cell` denies the spelling, and
  the functions that take a cell then refuse it. That is an exception to the
  rule that no function answers with a cell that does not exist. Four
  positions are known to be answered so, at longitude ±155.0390625 and
  latitude ±89.99999962902984.

  Releases 1.0.0 and 1.1.0 behaved the same, in every name they had.

## [1.1.0] - 2026-10-30

Three features: an integer for every cell, a region as ranges of those
integers, and a format for data at every level of the tree. A measure joins
them: how far a position written as a cell can lie from the cell's centre. With
them come the corrections release 1.0.0 needed.

### Added

Numbering

- `integer_index`: one 64-bit integer per cell, in the manner of the NUNIQ
  scheme of the IVOA's coverage maps. `cell_to_int`, `int_to_cell`,
  `int_resolution` and `int_parent`, with `str_to_int` and `int_to_str` as
  aliases under the names H3 gives them. The integer carries the resolution,
  the four quadrants of resolution 0 included, sorts in canonical order within
  a resolution and reaches the lexical parent by arithmetic. The largest is
  8.4335·10¹⁸, below 2⁶³, so it fits a signed 64-bit column. The existence
  contract holds both ways: a spelling that names no cell gets no integer, and
  an integer that names no cell gets no spelling. A NumPy integer is accepted;
  a float and a bool are refused.
- `intervals`: a region as sorted, half-open ranges of those integers at a
  chosen depth, with `cells_to_intervals`, `intervals_to_cells`,
  `intervals_union`, `intervals_intersection`, `intervals_difference`,
  `intervals_contain`, `intervals_overlap` and `intervals_count`. The semantics
  is the region's, so a cell that absorbs the border is expanded through its
  physical children. For an index whose cells do not overlap, the way back is
  what `compact_cells` writes, and its TreeBlob is the region's, byte for byte.

Data on cells

- `serialization.data_tree_blob`: the DataTreeBlob, values on a lexical tree
  of cells, read and updated in place. `encode_data_tree`, `decode_data_tree`,
  `read_data_path`, `read_data_cell`, `slice_data_tree`, `update_data_tree`,
  `data_tree_schema` and the `DataVariable` declaration.
  - Up to 255 fixed-width variables per blob. A *pyramid* variable is observed
    at the leaves and, unless its operator is none, held at every internal
    node as the sum, mean, maximum, minimum or mode of the daughters, computed
    exactly and rounded once. A *level* variable is observed at any node, so a
    parent and its daughter keep values of their own.
  - A mean or a mode is weighted by a declared count, so it is over what was
    observed and not over what could have been.
  - Each variable declares whether a missing value is zero or unknown. An
    unknown value is a cleared bit in a validity bitmap, so every type keeps
    its whole domain.
  - A leaf above the observation resolution stands for its block, and
    `prune=True` folds complete families of leaves that agree on every
    variable, whose parent is a cell that does not absorb the border, at
    levels that carry no level variable.
  - A cell and its ancestors are read in one walk down the tree, on the bytes.
    An update rewrites one slot per level of the path; on a blob encoded
    without pruning, it leaves the bytes that a new encoding of the new data
    would write.
  - The polar caps are in. On the border the tree is lexical, as the index's
    ancestry is, and the aggregate of a border cell covers its own stem; a
    prefix that names no cell is a node of the blob and is never returned.

Metrics

- `cell_max_uncertainty`: how far a position written as a cell can lie from
  the cell's centroid, measured on the WGS84 ellipsoid with `inverse_geodesic`.
  `output="radius"`, the default, is the distance from the centroid to the
  farthest vertex, which is the reach `cells_to_geometry` states for a rebuilt
  vertex; `"diameter"` is the largest distance between two vertices; `"ratio"`
  is the radius over the side of the resolution. Every cell that exists is
  answered, at a cost of six geodesics at most. For a regular parallelogram the
  radius follows `l · max(√(1 + u²)/2, √((1 − u/2)² + 1/4))`, with
  `u = |λ sin φ|`: from `l/√2` where the cell is a square on the ground to
  `1.65 l` at the antimeridian, and a little more past it in Chukotka, so cells
  of one resolution differ by a factor of more than two. The departures from
  that law are measured and stated, by band of latitude. The maxima are taken
  at the vertices, not over the boundary: in the cell that holds a pole, whose
  base is a whole parallel, the diameter is half the boundary's, and under a
  cap a spelling outside the cap's physical refinement can reach further along
  its boundary than at its vertices.

Contracts and instruments

- The half of the existence contract that says "a cell that exists is
  accepted" is measured: every public name that takes a cell, except
  `to_geodataframe`, which needs the optional `geo` extra, is handed every
  valid cell of the corpus, and each refusal is declared, with its exception
  and its reason, in a set pinned by equality, with a control that sees an
  undeclared refusal reported. The readers of a blob are not handed the polar
  caps, which no encoder writes.
- The bytes of release 1.0.0 are pinned by hash over an enumerated corpus, for
  `encode_tree`, `serialize_to_blob`, `encode_geometry` and
  `geometry_to_tree`.
- The installed metadata and `pyproject.toml` are tested against
  `__version__`.
- `cell_base_angle` and `compactness` are tested from resolution 1 to 13, on
  chains in the four quadrants, the meridian triangles and the polar caps, on
  an enumeration of the border slivers, on every cell of the polar caps down
  to resolution 5 and on a sample around the poles below it: the angle
  against the mirrored twin, the closed-form limit and an independent
  integration of the azimuth, and compactness for the cells it refuses and
  for its authalic latitude against a 60-digit reference.

Documentation

- Concept pages for the integer index, the intervals and the DataTreeBlob, and
  the DataTreeBlob's byte-level specification; a section on the positional
  uncertainty of a cell in the page on area, perimeter and compactness.

### Changed

- `inverse_geodesic`: the convergence of the Vincenty iteration is judged
  relative to the line's angular length, up to one radian, with a floor of
  four units in the last place, and the `tol` argument is read the same way.
  A short line now converges to the right azimuth. Over 2 000 random lines per
  length, against GeographicLib, the largest azimuth error falls from
  3.5·10⁻² degree to 1.1·10⁻⁵ at 1 cm, and from 3.0·10⁻⁴ to 1.5·10⁻⁷ at 1 m.
  Results change for lines shorter than a radian, about 6 400 km, and less
  the longer the line: the azimuth by the errors above at a centimetre or a
  metre, by up to 3.5·10⁻⁷ degree at 1 km and by less than a nanodegree from
  1 000 km, the distance by a few micrometres. Lines longer than a radian, the
  near-antipodal ones included, are solved exactly as before, and so is ITA to
  Curitiba.
- `densify_segment` and `densify_orthodromic` inherit that change, and so do
  `polyfill` and `count_internal_cells`, which densify a polygon before
  filling it. Interior points move by micrometres, and an edge whose length
  falls within micrometres of a multiple of the segment length can be cut into
  one piece more or fewer, so a filled index or count, and the TreeBlob of the
  index, can differ from 1.0.0's at fine resolutions.
- `cell_base_angle` and `compactness` hold from resolution 1 to 13. Release
  1.0.0 compared vertices against a micro-degree, about 11 cm, more than a
  cell measures from resolution 11 down: the angle came out 0 for every such
  cell, compactness refused most of them, and thin border trapezoids were
  refused from resolution 3. The angle's frame read the quadrant's letter,
  which answered 0 for half the cells under every meridian triangle and polar
  cap; it now follows the cell's chirality. The angle is 0 for a triangle and
  for nothing else. Compactness refuses the cells whose ring wraps the whole
  parallel, and only those, all of them inside the polar caps: the one that
  holds the pole, at every resolution, and from resolution 4 down many cells
  around it whose rings wrap the parallel once or many times over. Down to
  resolution 10, release 1.0.0 returned a number for those that was not their
  quotient. The authalic latitude is computed without cancellation near the
  pole.
- Their values move as well. Away from the cells that used to answer 0, the
  angle, whose short geodesic now converges, moves by up to 3·10⁻⁸ degree at
  resolution 1 and by up to about 6·10⁻⁴ at resolution 10: the São Paulo cell
  of the getting-started, at resolution 9, measured 55.988883 degrees and
  measures 55.988672. Compactness moves in its last digits for almost every
  cell, by up to about 10⁻¹¹ relatively at resolution 1 and a few 10⁻⁷ at
  resolution 10.
- TreeBlob: in `encode_tree`, `recompose_to_prefix_form`, `encode_node` and
  `serialize_to_blob(compact=False)`, an index that writes a cell and also a
  descendant under the cell's own spelling now encodes the cell, absorbing the
  descendant as `compose` and `normalize` do. Release 1.0.0 kept the
  descendant and lost the rest of the cell. The bytes change for that input
  only; every other input encodes as it did.
- The binary codecs still do not serialize the polar caps in row 1000, and
  their refusal now says that this is a restriction of the codecs, not of the
  grid, in the TreeBlob and the GeometryBlob alike. Rows 1001 and beyond are
  still refused as outside the grid.
- Continuous integration runs the current major versions of its actions, and
  no longer triggers on a `develop` branch that does not exist. The pre-commit
  hooks build their environments with Python 3.12 and run at the commit stage
  unless a hook names another.

### Fixed

- The TreeBlob specification states its density by the parity of the leaf
  resolution, the cost of scattered leaves by resolution, row 1000 as a
  restriction of the codecs, the information a node carries and the fields a
  node blob writes, and the number of behaviours 1.0.0 corrected; every figure
  it quotes is pinned by a named test.
- Four pages said compaction was lexical; it is physical, and they now show
  the border cell `NE(2003/0000)` it folds.
- The documentation of `cells_to_geometry` measured the reach's departure from
  its law, for parallelograms and for the meridian triangles, on a lattice
  that skipped the last rows before the polar row, where the departure is
  largest, and quoted it as a bound. It now quotes departures measured down to
  those rows, by band of latitude.

## [1.0.0] - 2026-10-22

The first functional release. Where `0.1.0a4` defined the public surface in
stubs, this release implements it, holds every published figure to a named
test, and documents it.

### Added

Grid and geodesy

- Ellipsoidal sinusoidal projection and geodesic solutions implemented from
  the paper. PROJ is absent from the runtime and from every extra; the
  solutions are held to a Runge-Kutta integration of the geodesic equations
  and to Clairaut's relation rather than to a second library.
- `resolutions` and `cells`: fourteen levels from 10 km to 1 cm, alternating
  one-to-four and one-to-twenty-five refinement, with whole-number metric
  areas.
- `boundary`: the prime meridian column, the antemeridian trapezoids, the
  polar row and the extension zones, each enumerated rather than sampled.
- `nominal_cell_area` and `effective_cell_area` kept distinct, and
  `cell_to_anchor` (requirement 12) and `cell_to_centroid` kept distinct.

Navigation and geometry

- `hierarchy`: ascent, descent and compaction, with lexical ancestry and
  physical refinement answered by separate functions and the difference
  between them documented in the module.
- `topology`: neighbourhood, with border deflection.
- `geometry`: `polyfill`, densification and canonicalization. Filling
  descends the absorbing and polar families instead of refusing them, so
  the last column and the polar row are covered.
- `metrics`: `compactness`, `cell_base_angle` and `normalized_cell_area`,
  validated against regular hexagon, square and triangle before being
  applied to a cell.

Encoding and interoperability

- `serialization`: TreeBlob and GeometryBlob. Two inputs describing the same
  leaf set produce byte-identical blobs, so a content hash over those bytes
  is a stable key for the region.
- `interop`: GeoJSON and WKT export, GeoDataFrame conversion, and recovery
  of an index from a Feature. Coordinates are never rounded: from resolution
  11 a cell is narrower than one six-decimal rounding step.
- H3 v4 compatible aliases.

Engine, conformance and contracts

- `engine`: `describe`, `crs` and `conformance`.
- OGC DGGS Core / EAERS conformance suite, written against OGC 20-040r3 —
  the edition ISO 19170-1 follows — with every previously expected failure
  closed.
- An existence-and-spelling contract: a public entry point handed an index
  that is well formed but names no cell refuses it rather than computing on
  it.
- A cell answers as a point at its centroid; `from_geojson` quantizes Point
  across the three containment modes; `recover_from_geojson` refuses rather
  than returning an empty list; `LineString` is refused for having no area.

Documentation

- A published documentation site covering getting started, concepts and
  guides, and the API reference. Its examples are versioned MyST and execute
  during the build, so a page that claims a result has produced it.

### Changed

- Licence migrated from MIT to BSD 3-Clause. Both are permissive and neither
  restricts use; the third clause of BSD 3-Clause is the difference, and it
  withholds the right to use the copyright holder's name to endorse derived
  products without written permission.
- `normalize` no longer rewrites a spelling in the one way that would change
  the region it names.
- Cell validity now rejects a ring that is not simple in effective geometry,
  not only one that is malformed as a spelling.
- A polygon or multipolygon that is not a valid geometry is refused before
  anything reads it, with the reason the geometry engine gives, and is never
  repaired: a zero-width buffer or `make_valid` would decide which area was
  meant.

### Fixed

- The parent of a border cell is resolved on two axes. Child enumeration no
  longer assumes a cell keeps its own stem plus one to the east, which had
  made the hierarchy of absorbing cells disagree with the geometry.
- The geodesic walk across the pole no longer loses the polar row.
- `count_internal_cells` counts the last column, the polar row and the caps
  in full. It walked them with the fill's ceiling as its budget and returned
  the running total at the moment of passing it as though it were the count.
- `build-system` required `setuptools>=61`, incompatible with the SPDX form
  of `license` (PEP 639). Raised to `>=77`.
- `LICENSE` was missing, breaking `license-files` in `pyproject.toml`.

### Known limitations

Both are stated in the module that owns them, and the figures in each are
pinned by named tests.

- **An exported GeoJSON polygon is not the cell.** RFC 7946 defines the line
  between two positions as a straight segment in longitude and latitude,
  while a cell is defined by straight edges in the sinusoidal plane. Export
  and recovery are an inverse pair because the index travels with the
  Feature; export and refill are not, and nothing here promises that
  reingesting a rendering returns the cell.
- **Lexical ancestry and physical refinement part company at the domain
  border.** A cell whose outer side has been carried onto the border reaches
  east past its own nominal column, so some of its children are spelled
  under a prefix that names no cell. Those children exist and are addressed
  uniquely; their physical parent is found by refinement, not by slicing the
  string.

## [0.1.0a4] - 2026-08

### Changed
- `requires-python` raised from 3.8 to 3.10.
- Package layout defined under `src/itacart/`.

## [0.1.0a3]

- Placeholder release on PyPI.

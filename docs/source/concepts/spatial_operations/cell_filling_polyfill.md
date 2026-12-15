---
jupytext:
  text_representation:
    extension: .md
    format_name: myst
kernelspec:
  display_name: Python 3
  language: python
  name: python3
---

# Cell Filling / Polyfill

Covering a geometry with cells. This is the operation a cadastral pipeline runs
most, and the one with the most decisions hidden inside it.

```{code-cell} python
import itacart
from itacart import geometry
from shapely.geometry import Polygon

parcel = Polygon([(-46.6329, -23.5509), (-46.6327, -23.5509),
                  (-46.6327, -23.5507), (-46.6329, -23.5507)])
cover = geometry.polyfill(parcel, resolution=9)
itacart.count_cells(cover)
```

The result is a compositional index — one string naming the whole cover, not a
list of identifiers.

## The cost tracks the boundary, not the area

`polyfill` descends the hierarchy over the sinusoidal plane instead of testing
cells one at a time. A coarse cell wholly inside the geometry is accepted whole
and never subdivided; a coarse cell wholly outside is discarded whole. Only
cells straddling the outline are refined further.

```{figure} ../../../_static/f7/f7_02_descent_cost.png
:alt: How the descent cost scales
:width: 100%

`docs/_static/f7/f7_02_descent_cost.png`
```

So the work is proportional to the length of the boundary rather than to the
enclosed area. Doubling a parcel's size does not double the cost of covering
it, which is what makes fine resolutions usable on large parcels at all.

## Densification is applied, not assumed

A straight edge on the plane is not a geodesic. An undensified long edge
therefore fills the wrong cells in the middle — and the failure is silent,
producing a plausible cover with no error raised.

```{figure} ../../../_static/f7/f7_05_chord_versus_geodesic.png
:alt: A chord against the geodesic between the same endpoints
:width: 100%

`docs/_static/f7/f7_05_chord_versus_geodesic.png`
```

`polyfill` densifies areal input first, at a threshold derived from the target
resolution. If you have already densified the geometry yourself, the step is
idempotent and costs you nothing:

```{code-cell} python
dense = geometry.densify_orthodromic(parcel, max_segment_m=5.0)
twice = geometry.densify_orthodromic(dense, max_segment_m=5.0)
len(parcel.exterior.coords), len(dense.exterior.coords), len(twice.exterior.coords)
```

Five positions become twenty-one at a five-metre threshold, and densifying the
result again changes nothing.

A polygon whose every vertex lies on the lattice is the exception, and the
subject of *A centre on the outline* below: its edges are read straight between
its cells, as drawn, whatever their length. Whoever wrote its vertices placed
them along whatever curve was meant, so the cells already carry the
densification.

```{figure} ../../../_static/f7/f7_06_densification_idempotence.png
:alt: Densifying an already densified geometry
:width: 100%

`docs/_static/f7/f7_06_densification_idempotence.png`
```

## Counting without naming

When the answer you want is an area, naming the cells is wasted work:

```{code-cell} python
n = geometry.count_internal_cells(parcel, 9)
n, n * itacart.nominal_cell_area(9)
```

`count_internal_cells` runs the same descent and returns the count. It matches
the default containment mode exactly, which is why the number above and the
cover computed at the top of this page agree.

## A centre on the outline

Under `center` a cell is kept when its centre lies inside the geometry, and a
centre lying exactly on the outline is not inside. That is the common case for
a polygon drawn through cell centroids: every vertex is a centre, and so is
every lattice point along an edge. Such a centre used to be kept by no region
at all — not by the polygon, and not by its neighbour across the edge.

A polygon whose every vertex lies on the lattice — at the centre or a corner of
a cell, or at the centroid of a prime-meridian triangle — is counted
**exactly**. Its vertices are read in whole sixths of a centimetre, its edges
run **straight on the plane** between them, whatever their length, and a centre
on the outline is moved an **infinitesimal** distance east and, on an edge
running exactly east-west, north. Every decision is integer arithmetic, so the
count is the same on every machine. Of two regions sharing an edge exactly
**one** keeps a centre on it: **west and south edges keep** the centres on
them, **east and north edges do not**. A square of 100 by 100 resolution-13
cells, drawn through the centroids of its corner cells, holds 10 000 of them,
and its two halves add up to it:

```{code-cell} python
def walk(cell, direction, steps):
    for _ in range(steps):
        cell = itacart.get_neighbor(cell, direction)
    return cell

def through(*cells):
    return Polygon([itacart.cell_to_centroid(cell) for cell in cells])

sw = itacart.geo_to_cell(-47.0, -22.0, 13)
se, nw = walk(sw, "E", 100), walk(sw, "N", 100)
ne = walk(se, "N", 100)
west, east = walk(sw, "N", 50), walk(se, "N", 50)

whole = geometry.count_internal_cells(through(sw, se, ne, nw), 13)
south = geometry.count_internal_cells(through(sw, se, east, west), 13)
north = geometry.count_internal_cells(through(west, east, ne, nw), 13)
whole, south, north
```

The centres on the shared row went to the northern half. `polyfill` names
exactly the cells the count counts, deciding each the same way.

Any other polygon — one with a single vertex off the lattice — is read as
release 1.2.1 read every polygon: the centre is tested **one micrometre east
and ten nanometres north** of where it lies, on the sinusoidal plane. That
settles a centre exactly on the outline the same way, and a centre nearer the
outline than the shift, about a micrometre, as the shift's direction decides.

### The vertices drawn on the lattice

The shift settles a centre on the outline only if the outline is where it was
drawn. The vertices reach the plane through the projection, whose last bits
differ between C libraries by a few nanometres, and the shift itself puts some
centres that close to an edge: a centre the shift's own size from an edge lands
on it. So, under `center`, before anything is tested, a projected vertex within
**a micrometre**, in each coordinate, of a point of the **five-millimetre plane
grid** is moved onto that point, and one within a micrometre of the centroid of
a prime-meridian triangle — a third of a side above the triangle's base — onto
that centroid.

The grid holds **every corner and every centre of an ordinary cell, at every
resolution**, so a polygon drawn through the centroids or the corners of any
resolution's cells is read as drawn, with the same numbers on every machine: the
move uses only division, rounding to a whole number, multiplication and
addition. A corner or centroid this package returns in degrees projects back at
most 7.5 nanometres from its point, as measured, against the micrometre
allowed. The count and the fill under `center` take the same step; `intersects`
and `contains` read the vertices as projected.

Not moved:

- the centroid of a cell that absorbs the domain border, and of a polar cap,
  which the geometry engine computes from the cell's ring;
- any vertex not drawn on the lattice, which includes a lattice vertex written
  with **too few decimals**: rounding the latitude moves the abscissa too, in
  proportion to the longitude, and eleven decimals of a degree left a vertex
  1.6 micrometres off its point near the antemeridian. Twelve decimals, or a
  float written out in full, keep every lattice vertex within reach.

A polygon the move makes invalid — two vertices a micrometre apart about one
grid point become one — is refused, as any invalid polygon is, and not repaired.

A polygon all of whose vertices the move reaches, and which stays clear of the
cells that absorb the domain border and of the polar row, is the polygon on the
lattice counted exactly above, and none of its edges is densified.

### What changed for a polygon on the lattice

Release 1.2.1 read a polygon on the lattice through the shift as well, and its
count departed from the exact one in three cases, measured on one Linux
machine. A polygon on the lattice meets none of them now:

- **An edge between east and 1:100 north of it.** Every centre on such an edge
  went to the other side of it, and one on an edge within about 0.05 degrees of
  the shift's own direction went where the rounding of the shifted point sent
  it. On south and north edges carrying nine lattice points between their
  ends, near (−47, −22) and near (10, 45), the count departed by **3 to 10
  cells**.
- **A centre nearer an edge than the shift**, at most a micrometre, changed
  side: edges of 130 to 500 m with no common factor in their lattice steps
  moved the count by up to **four cells** each, and edges up to 80 m by none.
- **An edge at least as long as the densification threshold** — 505.1 m at
  resolution 13, one kilometre at the others, measured **on the ellipsoid** —
  was read as a geodesic. An edge of 499.99 m on the plane, 523 m on the
  ellipsoid near (−47, −22), moved a count of twenty million cells by
  **8 730**; the outline of a resolution-3 cell, a kilometre a side, held 39
  cells more than its ten billion descendants there, and 26 more near (10, 45).
  It now holds its descendants exactly, at every resolution.

### What still depends on the machine

Only off the lattice, and only at points the move does not reach:

- **An edge the fill or the count densifies.** A polygon off the lattice
  arrives in longitude and latitude, and an edge at least as long as the
  threshold is read as a geodesic and gains points that are not on the
  lattice. Near them the decision is the platform's again.
- **A vertex not on the lattice.** A vertex the move does not reach is where the
  projection puts it, give or take the last bits, and a centre that lands within
  a few nanometres of an edge through it is decided by them. Nothing makes that
  systematic, as a tie does, but at resolution 13 nothing makes it rare either:
  on average a centre lies within a nanometre of an edge once in fifty
  kilometres of outline. Of 39 random polygons of 100 to 400 m at resolution 13,
  with their coordinates moved by a unit in the last place to stand for six
  other platforms, **two moved by one cell**, on one or two of the six. The
  centroids of the border-absorbing cells and of the polar caps are vertices of
  this kind.

## Counting a polygon of cells

When the polygon is already made of cells — the rings of a GeometryBlob, or
rings of indices or of their integers — it is counted without passing through
degrees at all:

```{code-cell} python
ring = [sw, se, ne, nw]
blob = itacart.encode_geometry([ring])
(itacart.count_cells_in_rings([ring], 13),
 itacart.count_cells_in_rings([[itacart.cell_to_int(c) for c in ring]], 13),
 itacart.count_cells_in_blob(blob, 13),
 itacart.count_cells_in_rings([ring], 11))
```

The same 10 000, from strings, from integers and from the bytes, and the 100
resolution-11 cells of the same square: the vertices may be cells of any
resolution, and the cells counted of another. The blob's header says how its
producer meant the edges; the count reads every edge straight between its two
cells regardless, because the densification a producer declares is in the cells
it wrote. No float, trigonometric function or geometry engine takes part in a
decision, so whoever holds the bytes reaches the same number on any machine.

Rings that cross or touch are counted by their **structure**: for each polygon,
the cells its exterior winds around and none of its holes does; then every cell
some polygon holds. A ring's direction does not matter. A bowtie through the
same four cells holds its two triangles, where `count_internal_cells` refuses
the same polygon in degrees as invalid, as it always has:

```{code-cell} python
itacart.count_cells_in_rings([[sw, ne, se, nw]], 13)
```

That is the area `shapely.make_valid(method="structure")` builds from the same
rings.

The count covers the ordinary grid. A cell of the last lattice column of a row,
which absorbs the strip out to the domain border, and a cell of the polar row
have no centre on the lattice, so a polygon whose box reaches one — up to a
resolution-1 cell, about ten kilometres, short of them — is refused with a
`DomainError`, and `count_internal_cells` counts it from its outline in degrees.

What the count does not give is the **area under a curve**. The edges are
straight between cells: a polygon follows a geodesic as closely as the cells
written along it do, and its count is that polygon's.

## The prime-meridian column

Cells on the prime meridian are triangles straddling the line, so the ordinary
descent cannot test them and a separate walk handles them. They carry the
eastern spelling, which is the only one the grammar admits, and their
containment is decided against the triangle rather than against a parallelogram
that is not there. Nothing about this is visible from the calling side —
it is here because a cover that quietly skipped that column would be wrong
along one meridian.

## Compact the result

A cover at a fine resolution is mostly solid interior, and the interior folds:

```{code-cell} python
compact = itacart.compact_cells(cover)
itacart.count_cells(cover), itacart.count_cells(compact)
```

[Compaction & Normalization](../index_and_hierarchy/compaction_and_normalization.md)
is the general treatment;
[Parcel Representation](../cadastral_workflows/parcel_representation.md) is the
cadastral one.

## Workers

`polyfill` runs in the calling thread whatever `n_jobs` says, and no extra
changes that. The parameter is accepted and validated, so calls that pass it
keep working. Until release 1.2.0 the fill spread its descent over threads, and
two threads made it slower than one: every Shapely call in the descent handed
the interpreter lock to the other thread.

Counting is where workers pay. `count_internal_cells` asks a whole level of the
descent at a time, in arrays, and with `n_jobs` above 1 it deals a large
descent out to processes. They are started by `spawn` on every system, so a
script whose count reaches them needs an `if __name__ == "__main__":` guard
around its entry point. A notebook does not, and neither does this page, which
counts a one-degree box on two workers:

```{code-cell} python
from shapely.geometry import box

region = box(-48.0, -16.0, -47.0, -15.0)
geometry.count_internal_cells(region, 9, n_jobs=2) == geometry.count_internal_cells(region, 9)
```

A count too small to repay starting the processes never leaves the calling
one, so `n_jobs` changes the time a count takes and never the count.

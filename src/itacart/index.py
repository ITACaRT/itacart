"""The compositional hierarchical index: parsing, composition, canonical form.

A single index string may denote one terminal cell or a whole region::

    SE(1400/0374(3(C2(3))))          one cell
    NW(0625/0451(1(E1(3(B2(4(A2,B2))))))) two sibling cells under one parent

Parentheses descend a level, commas separate siblings at the same level.
Every public operation in the package accepts this form; operations that
return one value per cell return a list aligned with
:func:`decompose` order.

Satisfies OGC DGGS Core requirement 13 (unique address): uniqueness holds
only against the canonical form produced by :func:`normalize`, since the
same region admits several spellings (``4(1,2,3,4)`` and ``4`` denote the
same space).

Provenance: ``itacart_core/compositional_index.py``, plus the parser from
the DGGS_Tree notebook.

Grammar accepted by :func:`parse`. The first production is a list rather
than a single root, so that :func:`compose` over cells of several
quadrants produces a string this module can read back::

    index      := root (',' root)*
    root       := QUADRANT subtree?
    subtree    := '(' nodelist ')'
    nodelist   := node (',' node)*
    node       := component subtree?
    component  := base | refinement
    base       := DIGITS '/' DIGITS          (resolution 1 only)
    refinement := a code of refinement_alphabet(resolution)

The even/odd rule is deliberately absent from that last production: it
lives in :func:`itacart.constants.refinement_alphabet` and nowhere else
in one place. Writing it a second time here is exactly how the inverted
happened in the prototype.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Final, Iterable, Iterator, Sequence

from .constants import (
    DESCENT_CLOSE,
    DESCENT_OPEN,
    MAX_RESOLUTION,
    MIN_RESOLUTION,
    QUADRANT_CODE_LENGTH,
    QUADRANTS,
    RES1_DIGITS,
    RES1_MAX_INDEX,
    RES1_SEPARATOR,
    SIBLING_SEPARATOR,
    refinement_alphabet,
)
from .exceptions import (
    InvalidIndexError,
    InvalidQuadrantError,
    InvalidRefinementCodeError,
    NonAtomicIndexError,
)

__all__ = [
    "parse",
    "is_valid_index",
    "is_atomic",
    "decompose",
    "compose",
    "normalize",
    "count_cells",
    "iter_cells",
    "split_components",
    "join_components",
    "quadrant_of",
    "base_cell_of",
]

# --------------------------------------------------------------------------
# Levels
# --------------------------------------------------------------------------

QUADRANT_RESOLUTION: Final[int] = MIN_RESOLUTION
"""Resolution addressed by a quadrant code, namely zero."""

BASE_CELL_RESOLUTION: Final[int] = MIN_RESOLUTION + 1
"""Resolution addressed by an ``X/Y`` pair, namely one."""

GLOBE_RESOLUTION: Final[int] = MIN_RESOLUTION - 1
"""Resolution of the synthetic root of a parsed tree, one level up.

Its value is -1. The four quadrants sit at resolution 0, so their common
parent is the globe, one level coarser. It is not addressable — no code names it — but
having it lets a walker treat every real node uniformly, and lets one tree
carry the several quadrant roots that :func:`compose` may produce.
"""

# --------------------------------------------------------------------------
# Alphabets, derived from constants and never restated here
# --------------------------------------------------------------------------

_REFINEMENT_LEVELS: Final[range] = range(BASE_CELL_RESOLUTION + 1, MAX_RESOLUTION + 1)

_ALPHABET_SET: Final[dict[int, frozenset[str]]] = {
    resolution: frozenset(refinement_alphabet(resolution))
    for resolution in _REFINEMENT_LEVELS
}
"""Membership test per resolution, derived from ``REFINEMENT_ALPHABET``."""

_ALPHABET_RANK: Final[dict[int, dict[str, int]]] = {
    resolution: {
        code: position for position, code in enumerate(refinement_alphabet(resolution))
    }
    for resolution in _REFINEMENT_LEVELS
}
"""Position of each code inside its alphabet, used to order siblings.

Ranking by position rather than by the string itself keeps the ordering
stable if an alphabet ever grows past one digit, where ``"A10" < "A2"``
lexically.
"""

_RES1_MAX_X: Final[int] = int(RES1_MAX_INDEX.split(RES1_SEPARATOR)[0]) + 1
"""Greatest ``X`` the index **grammar** admits at resolution 1.

**Syntactic ceiling, not a limit of existence.** Table 1 caps the column at
2003 and :data:`~itacart.constants.RES1_MAX_INDEX` transcribes that number
faithfully; this constant deliberately stands one above it.

The extra column exists because a trapezoidal cell partitions into a number
of children its own column cannot hold. Refining ``NE(2003/0000)`` yields
five cells, and the fifth is spelled ``NE(2004/0000(3))``: the only place in
ITACaRT where a child's resolution-1 prefix is not its parent. ``2004/Y`` is
admissible **as a prefix of cells finer than resolution 1** and is never
itself a resolution-1 cell. It is reachable only in the rows whose last
valid column is 2003, which is rows 0 to 25, up to 2.3513 degrees of
latitude. No row anywhere needs 2005.

Whether a named cell exists is decided by
:func:`itacart.boundary.is_valid_cell`, which is the sole arbiter, and never
by this bound. Reading 2004 here as a geometric fact is the mistake
recorded: the resolution-1 index space is not a rectangle, and no single
integer describes its eastern edge.
"""

_RES1_MAX_Y: Final[int] = int(RES1_MAX_INDEX.split(RES1_SEPARATOR)[1])

_DELIMITERS: Final[frozenset[str]] = frozenset(
    {DESCENT_OPEN, DESCENT_CLOSE, SIBLING_SEPARATOR}
)


# --------------------------------------------------------------------------
# Internal tree
# --------------------------------------------------------------------------


@dataclass(slots=True)
class _Node:
    """One node of a parsed index tree.

    ``code`` is the empty string on the synthetic globe root and a real
    component everywhere else. A node with no children denotes the whole
    cell at its own resolution.
    """

    code: str
    resolution: int
    children: list[_Node] = field(default_factory=list)


# --------------------------------------------------------------------------
# Component validation
# --------------------------------------------------------------------------


def _validate_base(component: str) -> tuple[int, int]:
    """Validate a resolution-1 ``X/Y`` component and return ``(x, y)``."""
    if RES1_SEPARATOR not in component:
        raise InvalidIndexError(
            f"resolution-1 component must be 'X{RES1_SEPARATOR}Y', "
            f"got {component!r}"
        )
    x_str, _, y_str = component.partition(RES1_SEPARATOR)
    for part in (x_str, y_str):
        # str.isdigit() alone accepts superscripts and other Unicode digits
        # that int() then refuses; the ASCII guard keeps the two agreeing.
        if not part or not part.isascii() or not part.isdigit():
            raise InvalidIndexError(
                f"resolution-1 indices must be decimal integers, got {component!r}"
            )
    x, y = int(x_str), int(y_str)
    if not 0 <= x <= _RES1_MAX_X:
        raise InvalidIndexError(f"X index {x} outside [0, {_RES1_MAX_X}]")
    if not 0 <= y <= _RES1_MAX_Y:
        raise InvalidIndexError(f"Y index {y} outside [0, {_RES1_MAX_Y}]")
    return x, y


def _validate_refinement(component: str, resolution: int) -> None:
    """Validate a refinement code against the alphabet of its resolution."""
    if component not in _ALPHABET_SET[resolution]:
        alphabet = refinement_alphabet(resolution)
        raise InvalidRefinementCodeError(
            f"{component!r} is not a resolution-{resolution} refinement code: "
            f"expected one of {alphabet[0]}..{alphabet[-1]}"
        )


def _validate_component(component: str, resolution: int) -> None:
    if resolution == BASE_CELL_RESOLUTION:
        _validate_base(component)
    else:
        _validate_refinement(component, resolution)


def _canonical_base(component: str) -> str:
    """Zero-pad an ``X/Y`` component to the canonical width."""
    x, y = _validate_base(component)
    return f"{x:0{RES1_DIGITS}d}{RES1_SEPARATOR}{y:0{RES1_DIGITS}d}"


# --------------------------------------------------------------------------
# Recursive-descent parser
# --------------------------------------------------------------------------


class _Parser:
    """Recursive-descent parser over the grammar in the module docstring."""

    __slots__ = ("_i", "_n", "_s")

    def __init__(self, text: str) -> None:
        self._s = text
        self._i = 0
        self._n = len(text)

    def _peek(self) -> str | None:
        return self._s[self._i] if self._i < self._n else None

    def _expect(self, char: str) -> None:
        if self._peek() != char:
            raise InvalidIndexError(
                f"expected {char!r} at position {self._i} in {self._s!r}"
            )
        self._i += 1

    def _read_component(self) -> str:
        start = self._i
        while self._i < self._n and self._s[self._i] not in _DELIMITERS:
            self._i += 1
        end = self._i
        if end == start:
            raise InvalidIndexError(
                f"empty component at position {start} in {self._s!r}"
            )
        return self._s[start:end]

    def _parse_nodelist(self, parent: _Node, resolution: int) -> None:
        if resolution > MAX_RESOLUTION:
            raise InvalidIndexError(
                f"index descends past resolution {MAX_RESOLUTION} "
                f"at position {self._i} in {self._s!r}"
            )
        while True:
            component = self._read_component()
            _validate_component(component, resolution)
            node = _Node(component, resolution)
            parent.children.append(node)
            if self._peek() == DESCENT_OPEN:
                self._i += 1
                self._parse_nodelist(node, resolution + 1)
                self._expect(DESCENT_CLOSE)
            if self._peek() == SIBLING_SEPARATOR:
                self._i += 1
                continue
            break

    def _parse_root(self) -> _Node:
        start = self._i
        end = start + QUADRANT_CODE_LENGTH
        quadrant = self._s[start:end]
        if quadrant not in QUADRANTS:
            raise InvalidQuadrantError(
                f"{quadrant!r} is not a quadrant code: expected one of "
                f"{', '.join(QUADRANTS)}"
            )
        self._i += QUADRANT_CODE_LENGTH
        node = _Node(quadrant, QUADRANT_RESOLUTION)
        if self._peek() == DESCENT_OPEN:
            self._i += 1
            self._parse_nodelist(node, BASE_CELL_RESOLUTION)
            self._expect(DESCENT_CLOSE)
        return node

    def parse(self) -> _Node:
        if self._n == 0:
            raise InvalidIndexError("index string is empty")
        globe = _Node("", GLOBE_RESOLUTION)
        while True:
            globe.children.append(self._parse_root())
            if self._peek() == SIBLING_SEPARATOR:
                self._i += 1
                continue
            break
        if self._i != self._n:
            raise InvalidIndexError(
                f"trailing characters from position {self._i} in {self._s!r}"
            )
        return globe


def _parse_tree(index: str) -> _Node:
    """Parse into the internal tree, the substrate every operation walks."""
    if not isinstance(index, str):
        raise InvalidIndexError(f"index must be a string, got {type(index).__name__}")
    return _Parser(index.strip()).parse()


# --------------------------------------------------------------------------
# Tree walking
# --------------------------------------------------------------------------


def _leaf_paths(node: _Node, prefix: tuple[str, ...] = ()) -> Iterator[tuple[str, ...]]:
    """Yield the component path of every terminal cell, depth first."""
    if node.resolution == GLOBE_RESOLUTION:
        for child in node.children:
            yield from _leaf_paths(child, prefix)
        return
    path = prefix + (node.code,)
    if not node.children:
        yield path
        return
    for child in node.children:
        yield from _leaf_paths(child, path)


def _count_leaves(node: _Node) -> int:
    if node.resolution != GLOBE_RESOLUTION and not node.children:
        return 1
    return sum(_count_leaves(child) for child in node.children)


def join_components(components: Sequence[str]) -> str:
    """Assemble a component path into a fully qualified atomic index.

    Inverse of :func:`split_components`, and the only place in the
    package that writes the descent syntax for a single cell. It stood
    in three modules with three names and one body; a rule spelled three
    times is a rule that can disagree with itself.

    Distinct from :func:`compose`, which folds several *atomic indices*
    into one compositional index. This takes the per-level components of
    a single cell.

    Args:
        components: Quadrant first, then one refinement code per level.

    Returns:
        The atomic index string. A lone quadrant renders as itself.

    Example:
        >>> join_components(["NE", "0625/0451", "3"])
        'NE(0625/0451(3))'
        >>> join_components(split_components("NE(0625/0451(3))"))
        'NE(0625/0451(3))'
    """
    quadrant, *rest = components
    if not rest:
        return quadrant
    body = DESCENT_OPEN.join(rest)
    return f"{quadrant}{DESCENT_OPEN}{body}{DESCENT_CLOSE * len(rest)}"


def _render_node(node: _Node) -> str:
    if not node.children:
        return node.code
    inner = SIBLING_SEPARATOR.join(_render_node(child) for child in node.children)
    return f"{node.code}{DESCENT_OPEN}{inner}{DESCENT_CLOSE}"


def _render_tree(globe: _Node) -> str:
    return SIBLING_SEPARATOR.join(_render_node(child) for child in globe.children)


# --------------------------------------------------------------------------
# Merging: how shared ancestry is factored out
# --------------------------------------------------------------------------


def _merged_copy(node: _Node) -> _Node:
    fresh = _Node(node.code, node.resolution)
    for child in node.children:
        _merge_into(fresh.children, child)
    return fresh


def _merge_into(siblings: list[_Node], node: _Node) -> None:
    """Fold ``node`` into ``siblings``, merging with an equal code if any.

    A childless occurrence wins: a node written without a subtree denotes
    the whole cell, which already contains whatever its other occurrence
    descends into.
    """
    for existing in siblings:
        if existing.code != node.code:
            continue
        if not existing.children or not node.children:
            existing.children = []
            return
        for child in node.children:
            _merge_into(existing.children, child)
        return
    siblings.append(_merged_copy(node))


def _merge_trees(trees: Iterable[_Node]) -> _Node:
    globe = _Node("", GLOBE_RESOLUTION)
    for tree in trees:
        for quadrant_node in tree.children:
            _merge_into(globe.children, quadrant_node)
    return globe


# --------------------------------------------------------------------------
# Canonicalisation
# --------------------------------------------------------------------------


def _pad_base_codes(node: _Node) -> None:
    """Rewrite resolution-1 codes to the canonical zero-padded width."""
    if node.resolution == BASE_CELL_RESOLUTION:
        node.code = _canonical_base(node.code)
    for child in node.children:
        _pad_base_codes(child)


_MERIDIAN_TWIN: Final[dict[str, str]] = {"NW": "NE", "SW": "SE"}
"""The eastern root each western root hands its column 0 to."""


def _base_column(code: str) -> int:
    """The column of a resolution-1 code the parser has already validated."""
    return int(code.partition(RES1_SEPARATOR)[0])


def _fold_meridian_column(globe: _Node) -> None:
    """Move column 0 out of the western roots, into their eastern twins.

    Column 0 holds the meridian triangle, one cell the two sides share and
    only the east may name: :func:`itacart.boundary.is_valid_cell` denies
    ``NW(0000/Y)`` and the tree codec refuses it. So a western root
    carrying column 0 is not a second spelling of a cell, it is a spelling
    of no cell, and the tree is where that has to be settled — it is the
    intermediate the folding operations would otherwise render and hand on.

    A western root left with no base cells is dropped rather than emptied,
    since a childless root denotes its whole quadrant and would silently
    widen the region. The moved cells go to a **fresh** eastern root even
    when one is already there; :func:`_merge_trees` runs afterwards and its
    childless-occurrence rule is what decides containment, in one place.
    """
    folded: list[_Node] = []
    for root in globe.children:
        east_code = _MERIDIAN_TWIN.get(root.code)
        if east_code is None:
            folded.append(root)
            continue
        moving = [c for c in root.children if _base_column(c.code) == 0]
        if not moving:
            folded.append(root)
            continue
        staying = [c for c in root.children if _base_column(c.code) != 0]
        if staying:
            root.children = staying
            folded.append(root)
        east = _Node(east_code, QUADRANT_RESOLUTION)
        east.children = moving
        folded.append(east)
    globe.children = folded


def _collapse(node: _Node, path: tuple[str, ...] = ()) -> None:
    """Replace a fully covered node by itself, deepest level first.

    Only refinement levels collapse. A quadrant holding every base cell is
    left alone: resolution 1 is addressed by the 2 004 x 1 001 product of
    Table 1, not by a refinement alphabet, and materialising it to test
    completeness would cost two million comparisons per node.

    Nor does a node that absorbs the domain border. Such a cell also fathers
    children spelled under the next column's stem, so a complete alphabet
    under it is not all of its children, and replacing the alphabet by the
    node would name cells the index does not hold. Whether a node absorbs
    the border is a fact of how the lattice is built, read from its
    spelling; nothing here measures the region.
    """
    here = (*path, node.code) if node.code else path
    for child in node.children:
        _collapse(child, here)
    if not node.children or node.resolution < BASE_CELL_RESOLUTION:
        return
    # The node has children, so their resolution is addressed by a
    # refinement alphabet: the parser refuses to descend past
    # MAX_RESOLUTION, which is why this lookup needs no guard.
    whole_children = {child.code for child in node.children if not child.children}
    if whole_children == _ALPHABET_SET[node.resolution + 1] and not _absorbs_the_border(
        here
    ):
        node.children = []


def _absorbs_the_border(path: tuple[str, ...]) -> bool:
    """Whether the cell a tree path spells absorbs the domain border."""
    from .boundary import _absorbs_border

    return bool(_absorbs_border(join_components(list(path))))


def _sibling_key(node: _Node) -> tuple[int, int]:
    """Ordering key for siblings, by position in the level's alphabet."""
    if node.resolution == QUADRANT_RESOLUTION:
        return (QUADRANTS.index(node.code), 0)
    if node.resolution == BASE_CELL_RESOLUTION:
        x_str, _, y_str = node.code.partition(RES1_SEPARATOR)
        return (int(x_str), int(y_str))
    return (_ALPHABET_RANK[node.resolution][node.code], 0)


def _sort_siblings(node: _Node) -> None:
    for child in node.children:
        _sort_siblings(child)
    node.children.sort(key=_sibling_key)


# --------------------------------------------------------------------------
# Public API
# --------------------------------------------------------------------------


def parse(index: str) -> dict[str, object]:
    """Parse an index string into a nested structural tree.

    The tree is the shared substrate for hierarchy, topology and
    serialization; most callers want :func:`decompose` instead.

    Every node carries ``code``, ``resolution`` and ``children``. The root
    is the globe — ``resolution`` -1 and ``code`` ``None`` — and carries
    two further keys: ``quadrant`` and ``base_cell``, each holding the one
    code when the index has exactly one and ``None`` when it addresses
    several. ``base_cell`` is the bare ``X/Y`` component, not the qualified
    form that :func:`base_cell_of` returns.

    Args:
        index: Compositional index string.

    Returns:
        A nested mapping with ``quadrant``, ``base_cell`` and ``children``.

    Raises:
        InvalidIndexError: On malformed syntax, unbalanced parentheses, or
            a refinement code outside the alphabet of its resolution.
    """
    return _to_mapping(_parse_tree(index))


def _to_mapping(node: _Node) -> dict[str, object]:
    is_globe = node.resolution == GLOBE_RESOLUTION
    mapping: dict[str, object] = {
        "code": None if is_globe else node.code,
        "resolution": node.resolution,
        "children": [_to_mapping(child) for child in node.children],
    }
    if is_globe:
        roots = node.children
        quadrant = roots[0] if len(roots) == 1 else None
        mapping["quadrant"] = None if quadrant is None else quadrant.code
        base_cell = None
        if quadrant is not None and len(quadrant.children) == 1:
            base_cell = quadrant.children[0].code
        mapping["base_cell"] = base_cell
    return mapping


def is_valid_index(index: str) -> bool:
    """Whether the string parses and every code is legal for its level.

    Structural validity only. It does not check whether the addressed
    cells actually exist in the ITACaRT domain; for that see
    :func:`itacart.boundary.is_valid_cell`, which also applies the
    western-quadrant ``X = 0`` rule.

    Args:
        index: Candidate index string.

    Returns:
        ``True`` if the string is syntactically well formed.
    """
    try:
        _parse_tree(index)
    except InvalidIndexError:
        return False
    return True


def is_atomic(index: str) -> bool:
    """Whether the index denotes exactly one terminal cell.

    Args:
        index: Compositional index string.

    Returns:
        ``True`` when the index has no sibling separators.

    Raises:
        InvalidIndexError: If the index is malformed. A malformed string
            denotes no cell at all, which is a different claim from "more
            than one"; :func:`is_valid_index` is the predicate for that.
    """
    return _count_leaves(_parse_tree(index)) == 1


def decompose(index: str) -> list[str]:
    """Expand a compositional index into a flat list of atomic indices.

    Order is deterministic: depth-first, left to right, matching the order
    siblings appear in the string. Every vectorised operation in the
    package aligns its output to this order.

    Args:
        index: Compositional index string.

    Returns:
        One fully qualified atomic index per terminal cell.

    Example:
        ``"NE(0001/0002(1(A1,A2)))"`` yields
        ``["NE(0001/0002(1(A1)))", "NE(0001/0002(1(A2)))"]``.
    The fold, and how far it reaches. A western zero-column spelling names
    no cell -- column zero is the prime-meridian column and the meridian
    belongs to the eastern quadrants -- and this layer takes it anyway,
    because analysing a spelling is not the same act as answering for a
    cell. Two functions rewrite it onto its eastern twin (``normalize``
    and ``compose``) and two hand it straight back (``decompose`` and
    ``iter_cells``). Anything that answers *about* the cell refuses it
    instead, so the reach of this leniency is exactly the layer that reads
    index strings.
    """
    return list(iter_cells(index))


def compose(cells: Iterable[str]) -> str:
    """Fold a list of atomic indices back into one compositional index.

    Inverse of :func:`decompose`. Factors out shared ancestry so siblings
    collapse under their common parent. Cells may sit at different
    resolutions and in different quadrants; the result then carries
    several roots separated by commas.

    Siblings keep the order in which they first appear, and no completeness
    collapse is applied: rewriting spelling is :func:`normalize`'s job, and
    keeping the two apart is what makes ``compose(decompose(x)) == x`` an
    exact identity rather than an approximate one.

    Args:
        cells: Index strings. Atomic in the usual case, but a compositional
            entry is accepted and merged like any other.

    Returns:
        A single compositional index string.

    Raises:
        InvalidIndexError: If any entry is malformed, or the iterable is
            empty — no index denotes the empty region.
    The fold, and how far it reaches. A western zero-column spelling names
    no cell -- column zero is the prime-meridian column and the meridian
    belongs to the eastern quadrants -- and this layer takes it anyway,
    because analysing a spelling is not the same act as answering for a
    cell. Two functions rewrite it onto its eastern twin (``normalize``
    and ``compose``) and two hand it straight back (``decompose`` and
    ``iter_cells``). Anything that answers *about* the cell refuses it
    instead, so the reach of this leniency is exactly the layer that reads
    index strings.
    """
    trees = [_parse_tree(cell) for cell in cells]
    if not trees:
        raise InvalidIndexError("cannot compose an empty collection of cells")
    for tree in trees:
        _fold_meridian_column(tree)
    return _render_tree(_merge_trees(trees))


def normalize(index: str) -> str:
    """Reduce an index to its canonical form.

    Two reductions are applied to a fixed point:

    1. **Completeness collapse** - a node whose children are all present
       is replaced by the node itself (``4(1,2,3,4)`` becomes ``4``),
       except where the node absorbs the domain border. A complete
       alphabet under such a node is not all of its children -- some are
       spelled under the next column's stem -- so the collapse would name
       cells the index does not hold. The region an index denotes never
       changes here; folding by the children a cell actually has is
       :func:`itacart.hierarchy.compact_cells`.
    2. **Sibling ordering** - siblings are sorted by their refinement
       alphabet so a region has one spelling regardless of input order.

    Two further rewrites are needed for the canonical form to be unique in
    practice: repeated siblings are merged, since ``4(1),4(2)`` and
    ``4(1,2)`` are one region, and resolution-1 components are zero-padded
    to four digits, since ``1400/374`` and ``1400/0374`` are one cell.

    This is what makes OGC requirement 13 hold in practice: two indices
    whose canonical forms are equal denote the same region, and away from
    the border-absorbing family the converse holds as well. At that
    border an absorbing cell and the complete set of its children are one
    region with two canonical spellings, because the fold that would unify
    them is compaction's, not normalization's.

    Provenance: the ASCII analogue of
    ``binary_index.recompose_to_prefix_form``.

    Args:
        index: Compositional index string.

    Returns:
        The canonical index string.
    The fold, and how far it reaches. A western zero-column spelling names
    no cell -- column zero is the prime-meridian column and the meridian
    belongs to the eastern quadrants -- and this layer takes it anyway,
    because analysing a spelling is not the same act as answering for a
    cell. Two functions rewrite it onto its eastern twin (``normalize``
    and ``compose``) and two hand it straight back (``decompose`` and
    ``iter_cells``). Anything that answers *about* the cell refuses it
    instead, so the reach of this leniency is exactly the layer that reads
    index strings.
    """
    tree = _parse_tree(index)
    _pad_base_codes(tree)
    _fold_meridian_column(tree)
    merged = _merge_trees([tree])
    _collapse(merged)
    _sort_siblings(merged)
    return _render_tree(merged)


def count_cells(index: str) -> int:
    """Number of terminal cells addressed, without materialising them.

    Args:
        index: Compositional index string.

    Returns:
        Count of terminal cells.
    """
    return _count_leaves(_parse_tree(index))


def iter_cells(index: str) -> Iterator[str]:
    """Stream atomic indices in :func:`decompose` order.

    Preferable to :func:`decompose` for dense regions, where the flat list
    can be very large.

    Args:
        index: Compositional index string.

    Yields:
        Fully qualified atomic index strings.
    The fold, and how far it reaches. A western zero-column spelling names
    no cell -- column zero is the prime-meridian column and the meridian
    belongs to the eastern quadrants -- and this layer takes it anyway,
    because analysing a spelling is not the same act as answering for a
    cell. Two functions rewrite it onto its eastern twin (``normalize``
    and ``compose``) and two hand it straight back (``decompose`` and
    ``iter_cells``). Anything that answers *about* the cell refuses it
    instead, so the reach of this leniency is exactly the layer that reads
    index strings.
    """
    for path in _leaf_paths(_parse_tree(index)):
        yield join_components(path)


def split_components(cell: str) -> list[str]:
    """Break an atomic index into its per-level components.

    Args:
        cell: Atomic index string.

    Returns:
        Components ordered coarse to fine, starting with the quadrant and
        the base cell, e.g. ``["SE", "1400/0374", "3", "C2", "3"]``.

    Raises:
        NonAtomicIndexError: If the index holds more than one cell.
    """
    paths = list(_leaf_paths(_parse_tree(cell)))
    if len(paths) != 1:
        raise NonAtomicIndexError(f"{cell!r} addresses {len(paths)} cells, not one")
    return list(paths[0])


# --------------------------------------------------------------------------
# One cell, read without the tree
# --------------------------------------------------------------------------


def _has_siblings(index: str) -> bool:
    """Whether an index string writes the sibling separator.

    The comma is what separates the cells of a compositional index, so it
    is the whole difference between an index of one cell and an index of
    several: a well-formed string without it is a single path from a
    quadrant down, and one with it names at least two cells. Nothing else
    is read, on purpose. The functions that take one cell ask this first
    and refuse the index of several before spending anything on its
    spelling.
    """
    return SIBLING_SEPARATOR in index


def _require_one_cell(index: object) -> str:
    """The index, refused unless it is a string naming at most one cell.

    The type is judged first, with the parser's exception, and then the
    comma, with :class:`~itacart.exceptions.NonAtomicIndexError`, before
    any other part of the spelling is read. A malformed string with a
    comma in it is therefore refused for holding several cells rather
    than for its syntax.
    """
    if not isinstance(index, str):
        raise InvalidIndexError(f"index must be a string, got {type(index).__name__}")
    if _has_siblings(index):
        raise NonAtomicIndexError(
            f"{index!r} separates cells with {SIBLING_SEPARATOR!r}; this "
            "operation takes the index of a single cell"
        )
    return index


def _alphabet_pattern(resolution: int) -> str:
    """The codes of one level's alphabet, as a regular-expression group."""
    return "(?:" + "|".join(sorted(_ALPHABET_SET[resolution])) + ")"


_ATOMIC_SPELLING: Final = re.compile(
    "({quadrants}){open}([0-9]+){base}([0-9]+)"
    "((?:{open}{even}{open}{odd})*(?:{open}{even})?)({close}+)".format(
        quadrants="|".join(QUADRANTS),
        open=re.escape(DESCENT_OPEN),
        close=re.escape(DESCENT_CLOSE),
        base=re.escape(RES1_SEPARATOR),
        even=_alphabet_pattern(BASE_CELL_RESOLUTION + 1),
        odd=_alphabet_pattern(BASE_CELL_RESOLUTION + 2),
    )
)
"""One cell below the quadrant, as one pattern: a shape, not yet a cell.

The pattern takes the quadrant, the ``X/Y`` pair in ASCII digits, and
the refinement codes in the order the levels alternate them, each from
its own alphabet, followed by a run of closing parentheses. The two
alphabets are read off :func:`~itacart.constants.refinement_alphabet`
for resolutions 2 and 3 rather than written here, and the levels below
repeat them. What a pattern cannot say -- that there is one closing
parenthesis per opening one, that the pair is in range and that the
index stops at resolution 13 -- :func:`_atomic_components` checks after
the match.
"""


def _atomic_components(index: str) -> list[str]:
    """:func:`split_components` of a string that writes no sibling separator.

    The same list, read by one pattern match instead of a parse tree: the
    cost no longer grows with the tree the parser builds, which is what a
    neighbourhood asked at resolution 13 spends most of its time on
    otherwise. Only spellings the parser accepts are read here, and the
    suite holds the two readers to the same answers on generated
    spellings, well formed and not. Anything the pattern or the checks
    after it do not take is handed to :func:`split_components`, so a
    malformed index is refused by the parser, with the parser's exception
    and message.

    Args:
        index: An index with no sibling separator in it.

    Returns:
        Components ordered coarse to fine, exactly as
        :func:`split_components` gives them.
    """
    match = _ATOMIC_SPELLING.fullmatch(index.strip())
    if match is not None:
        quadrant, column, row, body, closes = match.groups()
        codes = body.split(DESCENT_OPEN)[1:]
        if (
            len(closes) == len(codes) + 1
            and len(codes) < MAX_RESOLUTION
            and int(column) <= _RES1_MAX_X
            and int(row) <= _RES1_MAX_Y
        ):
            return [quadrant, f"{column}{RES1_SEPARATOR}{row}", *codes]
    return split_components(index)


def quadrant_of(index: str) -> str | list[str]:
    """Global quadrant of the addressed cells.

    Args:
        index: Compositional index string.

    Returns:
        A quadrant code for a single cell, or a positionally aligned list.
    """
    return _ancestor_per_cell(index, 0)


def base_cell_of(index: str) -> str | list[str]:
    """Resolution-1 ancestor of the addressed cells.

    Args:
        index: Compositional index string.

    Returns:
        A base cell index for a single cell, or a positionally aligned
        list. Each entry is fully qualified, e.g. ``"SE(1400/0374)"``.

    Raises:
        InvalidIndexError: If any addressed cell is a whole quadrant, which
            has no resolution-1 ancestor.
    """
    return _ancestor_per_cell(index, 1)


def _ancestor_per_cell(index: str, depth: int) -> str | list[str]:
    """Ancestor at ``depth`` components: scalar for one cell, list for many.

    ``depth`` 0 is the quadrant, 1 the base cell. The scalar return follows
    the contract of the two public callers rather than the vectorised
    convention of the package: whoever
    asks the quadrant of one cell wants a code, not a list of one.
    """
    values: list[str] = []
    for path in _leaf_paths(_parse_tree(index)):
        if len(path) <= depth:
            raise InvalidIndexError(
                f"{join_components(path)!r} has no component at depth {depth}"
            )
        values.append(join_components(path[: depth + 1]))
    if len(values) == 1:
        return values[0]
    return values

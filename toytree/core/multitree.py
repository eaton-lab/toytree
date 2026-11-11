#!/usr/bin/env python

"""Utilities for working with ordered collections of ToyTree objects."""

from __future__ import annotations

import re
import sys
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from copy import deepcopy
from math import isfinite
from numbers import Integral, Real
from typing import TYPE_CHECKING, TypeVar

from toytree.utils import ToytreeError

if TYPE_CHECKING:
    from toyplot.canvas import Canvas
    from toyplot.coordinates import Cartesian
    from toyplot.mark import Mark


ToyTree = TypeVar("ToyTree")
Node = TypeVar("Node")
Query = TypeVar("Query", str, int, Node)


def _warn_deprecated_kwargs(name: str, kwargs: dict) -> None:
    """Print a deprecated-kwargs warning for a public method."""
    if kwargs:
        print(
            f"Deprecated args to {name}(): {list(kwargs.values())}. See docs.",
            file=sys.stderr,
        )


def _validate_members(treelist):
    """Catch malformed members, including edits through the public list."""
    from toytree.core.tree import ToyTree

    for idx, tree in enumerate(treelist):
        if not isinstance(tree, ToyTree):
            raise ToytreeError(f"MultiTree member at index {idx} must be a ToyTree.")


def _boolean(value, name):
    """Validate scientific switches without truthiness coercion."""
    from numpy import bool_

    if not isinstance(value, (bool, bool_)):
        raise ToytreeError(f"{name} must be a Boolean.")


def _tolerance(value, name):
    """Require finite nonnegative scalar tolerances."""
    from numpy import bool_

    if isinstance(value, (bool, bool_)) or not isinstance(value, Real):
        raise ToytreeError(f"{name} must be a finite nonnegative number.")
    try:
        valid = isfinite(value) and value >= 0
    except OverflowError:
        valid = False
    if not valid:
        raise ToytreeError(f"{name} must be a finite nonnegative number.")


def _validate_topology_labels(treelist):
    """Topology identifiers require unambiguous taxon identities."""
    _validate_members(treelist)
    for idx, tree in enumerate(treelist):
        labels = tree.get_tip_labels()
        if any(not isinstance(i, str) or not i.strip() for i in labels):
            raise ToytreeError(f"Tree {idx} topology requires nonempty tip names.")
        if len(set(labels)) != len(labels):
            raise ToytreeError(f"Tree {idx} topology requires unique tip names.")


def _require_non_empty_treelist(
    treelist: Sequence[ToyTree],
    action: str,
) -> None:
    """Raise a clear error if a method requires at least one tree."""
    _validate_members(treelist)
    if not treelist:
        raise ToytreeError(f"Cannot {action} on an empty MultiTree.")


def _normalize_tree_indices(
    idxs: int | Sequence[int] | None,
    ntrees: int,
    *,
    caller: str,
    allow_empty: bool = False,
) -> list[int]:
    """Return validated tree indices for selection-based methods."""
    if idxs is None:
        return list(range(ntrees))

    if isinstance(idxs, Integral) and not isinstance(idxs, bool):
        raw_indices = [int(idxs)]
    else:
        if isinstance(idxs, (str, bytes)):
            raise ToytreeError(f"{caller} idxs must be an int or an iterable of ints.")
        try:
            raw_indices = list(idxs)
        except TypeError as exc:
            raise ToytreeError(
                f"{caller} idxs must be an int or an iterable of ints."
            ) from exc

    if not raw_indices and not allow_empty:
        raise ToytreeError(f"{caller} requires at least one selected tree.")

    indices = []
    for raw in raw_indices:
        if isinstance(raw, bool) or not isinstance(raw, Integral):
            raise ToytreeError(f"{caller} idxs must contain only integer values.")
        idx = int(raw)
        if not -ntrees <= idx < ntrees:
            raise ToytreeError(
                f"{caller} idxs contains out-of-range tree index {idx}. "
                f"Valid range is {-ntrees}..{ntrees - 1}."
            )
        indices.append(idx)
    return indices


class MultiTree:
    """Represent an ordered collection of trees.

    MultiTree objects store zero or more ToyTree instances and expose
    convenience methods for collection-level drawing, rooting, writing,
    and consensus inference.

    Notes
    -----
    The constructor copies the outer iterable but shares its ToyTree members.
    Use :func:`toytree.mtree` to parse input or independently copy supplied trees.
    Indexing, iteration, slices, and topology representatives share stored trees.
    ``copy()`` deeply copies members and metadata, preserving repeated references
    within the copy. The public ``treelist`` remains editable; processing methods
    reject invalid members inserted later.

    Examples
    --------
    >>> trees = [toytree.rtree.unittree(10) for _ in range(100)]
    >>> mtree = toytree.mtree(trees)
    >>> mtree.draw()
    """

    def __init__(self, treelist: Iterable[ToyTree]):
        from toytree.core.tree import ToyTree

        if isinstance(treelist, (str, bytes, Mapping, set, frozenset, ToyTree)):
            raise ToytreeError(
                "MultiTree requires an ordered iterable of ToyTree objects."
            )
        try:
            members = list(treelist)
        except TypeError as exc:
            raise ToytreeError(
                "MultiTree requires an ordered iterable of ToyTree objects."
            ) from exc
        _validate_members(members)
        self.treelist: list[ToyTree] = members
        """Owned list of shared trees, stored in the order provided."""
        self._draw_fixed_order_cache: dict[tuple, list[str]] = {}
        """Cached inferred tip orders used by repeated ``draw()`` calls."""

    def __len__(self) -> int:
        """Return the number of trees in the collection."""
        return len(self.treelist)

    def __iter__(self) -> Iterator[ToyTree]:
        """Iterate over ToyTree objects in the collection."""
        return iter(self.treelist)

    def __getitem__(self, idx: int | slice) -> ToyTree | list[ToyTree]:
        """Return one tree or a tree slice from the collection."""
        return self.treelist[idx]

    def __repr__(self) -> str:
        """Return a concise representation of the MultiTree."""
        return f"<toytree.MultiTree ntrees={len(self)}>"

    @property
    def ntips(self) -> int:
        """Return the number of tips in the first tree.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty.
        """
        _require_non_empty_treelist(self.treelist, "get ntips")
        return self.treelist[0].ntips

    @property
    def ntrees(self) -> int:
        """Return the number of trees in the collection."""
        return len(self.treelist)

    def all_tree_tip_labels_same(self) -> bool:
        """Return True if every tree shares the same tip-label multiset.

        Returns
        -------
        bool
            True if all trees contain the same tip labels, regardless of
            order, but including the number of occurrences of each label.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty.
        """
        _require_non_empty_treelist(self.treelist, "compare tip labels")
        first = Counter(self.treelist[0].get_tip_labels())
        return all(
            Counter(tree.get_tip_labels()) == first for tree in self.treelist[1:]
        )

    def all_tree_topologies_same(self, include_root: bool = False) -> bool:
        """Return True if every tree has the same topology.

        Each tree must have unique, nonempty tip names. Different valid tip
        sets compare as different topologies; tips are not intersected.

        Parameters
        ----------
        include_root : bool, default=False
            If True, rooted topology identifiers are compared. Otherwise
            trees are compared by unrooted topology.

        Returns
        -------
        bool
            True if every tree has the same topology under the requested
            root handling.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty, labels are ambiguous, or include_root
            is not a Boolean.
        """
        _boolean(include_root, "include_root")
        _require_non_empty_treelist(self.treelist, "compare topologies")
        _validate_topology_labels(self.treelist)
        first = self.treelist[0].get_topology_id(include_root=include_root)
        return all(
            tree.get_topology_id(include_root=include_root) == first
            for tree in self.treelist[1:]
        )

    def all_tree_tips_aligned(self, rtol: float = 1e-5, atol: float = 1e-5) -> bool:
        """Return True if all tree tips are aligned at height zero.

        Parameters
        ----------
        rtol : float, default=1e-5
            Finite nonnegative relative tolerance. It has no effect against
            the zero reference; use atol to control alignment tolerance.
        atol : float, default=1e-5
            Finite nonnegative absolute tolerance in branch-length units.

        Returns
        -------
        bool
            True if every tip height across all trees is approximately
            zero within the requested tolerances.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty.
        """
        import numpy as np

        _tolerance(rtol, "rtol")
        _tolerance(atol, "atol")
        _require_non_empty_treelist(self.treelist, "check tip alignment")
        heights = [node.height for tree in self.treelist for node in tree[: tree.ntips]]
        return bool(np.allclose(heights, 0.0, rtol=rtol, atol=atol))

    def get_unique_topologies(
        self,
        include_root: bool = False,
    ) -> list[tuple[ToyTree, int]]:
        """Return one representative tree and count for each unique topology.

        Parameters
        ----------
        include_root : bool, default=False
            If True, count rooted topologies separately. Otherwise count
            trees by unrooted topology.

        Returns
        -------
        list[tuple[ToyTree, int]]
            Reference to the first representative tree and occurrence count,
            sorted from most to least frequent. Ties retain first-occurrence
            order. Editing a representative edits the collection member; use
            its copy() method for independence. An empty collection returns [].
            Tip names must be unique and nonempty; differing tip sets form
            distinct groups.

        Examples
        --------
        >>> mtree = toytree.mtree(
        ...     [toytree.rtree.unittree(6, seed=i) for i in range(10)]
        ... )
        >>> mtree.get_unique_topologies()
        """
        _boolean(include_root, "include_root")
        _validate_topology_labels(self.treelist)
        trees_dict: dict[object, tuple[ToyTree, int]] = {}
        for tree in self.treelist:
            hashed = tree.get_topology_id(include_root=include_root)
            if hashed in trees_dict:
                first_tree, count = trees_dict[hashed]
                trees_dict[hashed] = (first_tree, count + 1)
            else:
                trees_dict[hashed] = (tree, 1)
        return sorted(trees_dict.values(), key=lambda item: item[1], reverse=True)

    def copy(self) -> MultiTree:
        """Return a deep copy, retaining repeated-member aliases within the copy.

        Members and mutable metadata are independent of the source collection.
        """
        _validate_members(self.treelist)
        return deepcopy(self)

    def write(
        self,
        path: str | None = None,
        dist_formatter: str | None = "auto",
        internal_labels: str | None = "support",
        internal_labels_formatter: str | None = "auto",
        features: Sequence[str] | None = None,
        features_prefix: str = "&",
        features_delim: str = ",",
        features_assignment: str = "=",
        features_pack: str | None = "|",
        features_formatter: str | None = "auto",
        include_metadata: bool = False,
        nexus: bool = False,
        **kwargs,
    ) -> str | None:
        """Return serialized tree text or write it to a file.

        Parameters
        ----------
        path : str or None, default=None
            Filepath to write the combined tree text. If None, the text is
            returned instead of written.
        dist_formatter : str or None, default="auto"
            Format string for edge lengths. Set to None to suppress edge
            lengths in the serialized output.
        internal_labels : str or None, default="support"
            Node feature to write as internal labels. Set to None to
            suppress internal node labels.
        internal_labels_formatter : str or None, default="auto"
            Format string applied to internal label values before writing.
        features : Sequence[str] or None, default=None
            Additional node features to write inside comment blocks.
        features_prefix : str, default="&"
            Prefix used at the start of serialized feature comment blocks.
        features_delim : str, default=","
            Delimiter used between serialized feature assignments.
        features_assignment : str, default="="
            Separator used between serialized feature keys and values.
        features_pack : str or None, default="|"
            Separator for ordinary packed feature values.
        features_formatter : str or None, default="auto"
            Numeric feature formatting. Auto preserves floats exactly.
        include_metadata : bool, default=False
            Preserve each tree's serialized feature schema in a versioned
            root comment. Notes must contain JSON-compatible values.
        nexus : bool, default=False
            Wrap all records in one NEXUS trees block.
        **kwargs : dict
            Deprecated extra arguments accepted for backward compatibility.
            Any provided values are ignored with a warning to ``stderr``.

        Returns
        -------
        str or None
            Newline-joined serialized tree text if ``path`` is None.
            Otherwise writes to ``path`` and returns None.
        """
        _validate_members(self.treelist)
        _warn_deprecated_kwargs("write", kwargs)
        newicks = [
            tree.write(
                path=None,
                dist_formatter=dist_formatter,
                internal_labels=internal_labels,
                internal_labels_formatter=internal_labels_formatter,
                features=features,
                features_prefix=features_prefix,
                features_delim=features_delim,
                features_assignment=features_assignment,
                features_pack=features_pack,
                features_formatter=features_formatter,
                include_metadata=include_metadata,
            )
            for tree in self.treelist
        ]
        text = "\n".join(newicks)
        if nexus:
            text = (
                "#NEXUS\nbegin trees;\n"
                + "\n".join(
                    f"tree t{idx} = {newick}" for idx, newick in enumerate(newicks)
                )
                + "\nend;"
            )

        if path is None:
            return text
        with open(path, "w", encoding="utf-8") as out:
            out.write(text)
        return None

    def get_consensus_tree(self, min_freq: float = 0.0, **kwargs) -> ToyTree:
        """Return the consensus tree inferred from the collection.

        Parameters
        ----------
        min_freq : float, default=0.0
            Minimum split frequency required for a clade to be retained in
            the consensus tree.
        **kwargs : dict
            Deprecated extra arguments accepted for backward compatibility.
            Any provided values are ignored with a warning to ``stderr``.

        Returns
        -------
        ToyTree
            Consensus tree inferred from the trees in this MultiTree.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty.
        ValueError
            If ``min_freq`` is outside the valid range expected by the
            consensus inference routine.
        """
        from toytree.infer import consensus_tree

        _require_non_empty_treelist(self.treelist, "infer a consensus tree")
        _warn_deprecated_kwargs("get_consensus_tree", kwargs)
        return consensus_tree(self.treelist, min_freq=min_freq)

    def get_consensus_features(
        self,
        tree: ToyTree,
        features: list[str] | str | None = None,
        edge_features: list[str] | str | None = None,
        ultrametric: bool = False,
        conditional: bool = False,
    ) -> ToyTree:
        """Map summary feature data from the collection onto one tree.

        The supplied tree is typically a consensus tree, but any tree
        sharing the same unique tip labels can be used. Without requested
        features, map support alone. See ``toytree.infer.consensus_features``
        for metadata validation and reserved summary output names.

        Parameters
        ----------
        tree : ToyTree
            Tree that will receive the summarized feature annotations.
        features : list[str] or str or None, default=None
            Node features to summarize; declared edge ownership is routed
            automatically, as in the module-level function.
        edge_features : list[str] or str or None, default=None
            Edge features to summarize across matching bipartitions.
        ultrametric : bool, default=False
            Require a rooted target and rooted ultrametric sources; add height
            summaries by rooted clade without replacing target ages.
        conditional : bool, default=False
            In unrooted mapping, require matching local tip attachment for
            terminal edge-feature samples. Internal edges always require a
            matching split. Has no extra effect in rooted mapping. Both this
            wrapper and the module-level function default to False.

        Returns
        -------
        ToyTree
            Copy of ``tree`` with summary statistics mapped onto matching
            nodes and edges.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty.
        ValueError
            If requested feature names are invalid for the supplied trees.
        """
        from toytree.infer import consensus_features

        _require_non_empty_treelist(self.treelist, "map consensus features")
        return consensus_features(
            tree=tree,
            trees=self.treelist,
            features=features,
            edge_features=edge_features,
            ultrametric=ultrametric,
            conditional=conditional,
        )

    def root(
        self,
        *query: Query,
        root_dist: float | None = None,
        edge_features: Sequence[str] | None = None,
        inplace: bool = False,
    ) -> MultiTree:
        """Return a collection with every tree rooted on the same query.

        Parameters
        ----------
        *query : str, int, or Node
            Names, regex queries, and indices resolve independently on each
            original tree. Indices do not imply biological correspondence.
            A Node must belong to every distinct member; otherwise use names.
        root_dist : float or None, default=None
            Distance above the selected edge at which to place the new
            root. If None, each tree roots at the midpoint.
        edge_features : Sequence[str] or None, default=None
            Additional node features that should be treated as edge data
            during rerooting.
        inplace : bool, default=False
            If True, modify this MultiTree in place and return it.
            Otherwise return a rooted deep copy. All members are prepared before
            any original changes. Successful edits preserve ToyTree identities
            but replace Nodes; refresh previously held Node references.

        Returns
        -------
        MultiTree
            Rooted collection.

        Raises
        ------
        ToytreeError
            Propagated if any tree cannot be rooted on the requested
            selection.
        """
        return self._edit_collection(
            "root",
            query,
            inplace=inplace,
            root_dist=root_dist,
            edge_features=edge_features,
        )

    def unroot(self, inplace: bool = False) -> MultiTree:
        """Return a collection with every tree unrooted.

        Parameters
        ----------
        inplace : bool, default=False
            If True, modify this MultiTree in place and return it.
            Otherwise return an unrooted deep copy. Failure leaves every member
            unchanged. Successful edits retain ToyTree identities, replace Nodes,
            and invalidate inferred drawing-order caches. Repeated tree references
            are edited once. Empty collections return unchanged after validation.

        Returns
        -------
        MultiTree
            Unrooted collection.
        """
        return self._edit_collection("unroot", (), inplace=inplace)

    def _edit_collection(self, method, query, *, inplace, **kwargs):
        """Prepare every distinct member and all commit state before publication."""
        from toytree.core.node import Node
        from toytree.data._src.metadata import restore_metadata
        from toytree.mod._src._rooting_validation import edge_features
        from toytree.mod._src._validation import finite_nonnegative, prepare_tree_state

        _boolean(inplace, "inplace")
        _validate_members(self.treelist)
        originals = list({id(tree): tree for tree in self.treelist}.values())
        if method == "root":
            if kwargs["root_dist"] is not None:
                kwargs["root_dist"] = finite_nonnegative(
                    kwargs["root_dist"], "root_dist"
                )
            entered = kwargs["edge_features"]
            if entered is not None:
                # Materialize once so every member receives the same features.
                try:
                    entered = [entered] if isinstance(entered, str) else list(entered)
                except TypeError as exc:
                    raise ToytreeError(
                        "edge_features must contain feature names."
                    ) from exc
                kwargs["edge_features"] = entered
                if not originals:
                    edge_features(None, entered)
            for item in query:
                if not isinstance(item, (str, Integral, Node)) or isinstance(
                    item, bool
                ):
                    raise ToytreeError(
                        "Root selectors must be names, integer indices, or owned Nodes."
                    )
                if isinstance(item, str) and item.startswith("~"):
                    try:
                        re.compile(item[1:])
                    except re.error as exc:
                        raise ToytreeError(
                            f"Invalid root selector {item!r}: {exc}"
                        ) from exc
                if isinstance(item, Node) and (
                    not originals
                    or any(not any(item is n for n in tree) for tree in originals)
                ):
                    raise ToytreeError(
                        "Node selectors must belong to every distinct member; "
                        "use names to select corresponding nodes across trees."
                    )
            for tree in originals:
                edge_features(tree, entered)
                if query:
                    tree.get_nodes(*query)
        work = self.copy()
        pairs = {
            id(original): (original, result)
            for original, result in zip(self.treelist, work.treelist)
        }.values()
        states = []
        for original, result in pairs:
            selected = tuple(result[i.idx] if isinstance(i, Node) else i for i in query)
            getattr(result, method)(*selected, inplace=True, **kwargs)
            # Public rooting methods have already refreshed and checked geometry.
            restore_metadata(result, result.feature_metadata)
            states.append((original, prepare_tree_state(result)))
        work._draw_fixed_order_cache.clear()
        if not inplace:
            return work
        # All fallible work is complete. Keep member identities and list aliases.
        for original, state in states:
            original.__dict__.update(state)
        self._draw_fixed_order_cache.clear()
        return self

    def draw(
        self,
        shape: tuple[int, int] = (1, 4),
        shared_axes: bool = False,
        idxs: int | Sequence[int] | None = None,
        width: float | int | None = None,
        height: float | int | None = None,
        margin: float | tuple[float, float, float, float] | None = None,
        fixed_order: bool | Sequence[str] | None = None,
        label: str | Sequence[str | None] | None = None,
        **kwargs,
    ) -> tuple[Canvas, list[Cartesian], list[Mark]]:
        """Return a grid drawing of trees contained in the ``MultiTree``.

        Parameters
        ----------
        shape : tuple[int, int]
            Requested grid shape as ``(nrows, ncols)``.
        shared_axes : bool
            If True, linear layouts share the same rendered tree-depth span.
            Visible scale bars remain controlled by ``scale_bar``.
        idxs : int or Sequence[int] or None
            Optional integer tree indices; negative and repeated indices retain
            their requested order. All indices are validated before truncation
            to available grid cells. ``idxs=[]`` returns a
            blank grid with no rendered marks.
        width : float or int or None
            Canvas width in px. Must be > 0 when provided. If omitted,
            width is inferred from the rendered tree extents for the
            selected layout and then soft-capped for the full grid.
        height : float or int or None
            Canvas height in px. Must be > 0 when provided. If omitted,
            height is inferred from the rendered tree extents for the
            selected layout and then soft-capped for the full grid. If
            either dimension is provided explicitly, only the missing
            dimension is auto-sized.
        margin : float or tuple[float, float, float, float] or None
            Per-subplot margin in px, either as one scalar or
            ``(top, right, bottom, left)``.
        fixed_order : bool or Sequence[str] or None
            If True, infer a shared tip order from the selected trees and
            reuse cached results on repeated draws of the same selection.
            If a sequence is provided, it is forwarded directly to each
            rendered tree.
        label : str or Sequence[str or None] or None
            Axis label text for rendered trees. A scalar string is
            broadcast to rendered trees; a sequence must match the number
            of rendered trees.
        **kwargs : dict
            Additional ``ToyTree.draw()`` arguments applied to each
            rendered tree. ``padding`` must be a finite number >= 0 when
            provided.

        Returns
        -------
        tuple[Canvas, list[Cartesian], list[Mark]]
            Canvas, full grid axes list, and marks for rendered trees only.
            ``len(axes)`` always equals ``shape[0] * shape[1]`` while
            ``len(marks)`` equals the number of trees actually drawn.

        Raises
        ------
        ToytreeError
            Raised if drawing inputs are invalid or if ``shared_axes=True``
            is requested on a non-linear layout.
        """
        from toytree.drawing.src.draw.draw_multitree import draw_multitree

        _validate_members(self.treelist)
        _boolean(shared_axes, "shared_axes")

        return draw_multitree(
            mtree=self,
            shape=shape,
            shared_axes=shared_axes,
            idxs=idxs,
            width=width,
            height=height,
            margin=margin,
            fixed_order=fixed_order,
            label=label,
            **kwargs,
        )

    def draw_cloud_tree(
        self,
        axes: Cartesian | None = None,
        fixed_order: Sequence[str] | bool | None = None,
        jitter: float = 0.0,
        idxs: int | Sequence[int] | None = None,
        interior_algorithm: int = 1,
        per_tree: Sequence[dict | None] | None = None,
        **kwargs,
    ) -> tuple[Canvas | None, Cartesian, list[Mark]]:
        """Return an overlay drawing of multiple trees on one set of axes.

        Parameters
        ----------
        axes : Cartesian or None, default=None
            Existing toyplot Cartesian axes on which to draw. If None, a
            new canvas and axes are created.
        fixed_order : Sequence[str], bool, or None, default=None
            Tip order to use for linear layouts. If a sequence is not
            provided, a consensus order is inferred from the selected
            trees.
        jitter : float, default=0.0
            Random baseline jitter forwarded to the cloud-tree renderer.
        idxs : int, Sequence[int], or None, default=None
            Integer tree indices to render, in requested order; negative and
            repeated indices are allowed.
            Unlike ``MultiTree.draw()``, an empty selection is invalid.
        interior_algorithm : int, default=1
            Interior-node positioning algorithm forwarded to each tree draw.
        per_tree : Sequence[dict | None] or None, default=None
            Optional per-tree draw kwargs in rendered-tree order after
            ``idxs`` selection. Each mapping overrides shared ``**kwargs``
            for one rendered tree.
        **kwargs : dict
            Additional ``ToyTree.draw()`` styling arguments applied to the
            rendered trees.

        Returns
        -------
        tuple[Canvas | None, Cartesian, list[Mark]]
            Canvas (or None if ``axes`` was supplied), host Cartesian axes,
            and rendered tree marks in draw order.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty or if ``idxs`` is invalid.
        """
        from toytree.drawing.src.axes.setup_canvas import get_canvas_and_axes
        from toytree.drawing.src.draw.draw_cloudtree import draw_cloudtree

        _require_non_empty_treelist(self.treelist, "draw a cloud tree")
        indices = _normalize_tree_indices(
            idxs,
            len(self.treelist),
            caller="draw_cloud_tree()",
        )
        selected = MultiTree([self.treelist[idx] for idx in indices])
        selected._draw_fixed_order_cache = self._draw_fixed_order_cache

        draw_kwargs = dict(kwargs)
        draw_kwargs["jitter"] = jitter
        draw_kwargs["fixed_order"] = fixed_order
        draw_kwargs["interior_algorithm"] = interior_algorithm
        draw_kwargs["per_tree"] = per_tree

        marks = draw_cloudtree(selected, **draw_kwargs)
        canvas, axes = get_canvas_and_axes(
            axes,
            marks[0],
            draw_kwargs.get("width"),
            draw_kwargs.get("height"),
        )

        for mark in marks:
            axes.add_mark(mark)

        if draw_kwargs.get("scale_bar", False):
            from toytree.annotate.src.add_scale_bar import _add_axes_scale_bar_impl
            from toytree.drawing.src.axes.scale_bar import _normalize_draw_scale_factor

            tallest_idx = max(
                range(len(selected)),
                key=lambda idx: selected[idx].treenode.height,
            )
            tree = selected[tallest_idx]
            layout = getattr(marks[tallest_idx], "layout", "r")
            if layout in ("r", "u"):
                srange = (-tree.treenode.height, 0)
            else:
                srange = (0, tree.treenode.height)
            _add_axes_scale_bar_impl(
                tree,
                axes,
                scale=_normalize_draw_scale_factor(draw_kwargs["scale_bar"]),
                domain_override=srange,
            )
        elif canvas is not None:
            axes.x.show = False
            axes.y.show = False

        return canvas, axes, marks

    def get_tip_labels(self) -> Sequence[str]:
        """Return tip labels in the order of the first tree.

        Returns
        -------
        Sequence[str]
            Tip-label order from the first tree in the MultiTree.

        Raises
        ------
        ToytreeError
            If the MultiTree is empty or the trees do not share the same
            multiset of tip labels.
        """
        _require_non_empty_treelist(self.treelist, "get tip labels")
        if not self.all_tree_tip_labels_same():
            raise ToytreeError(
                "All trees in treelist do not share the same set of tip labels."
            )
        return self.treelist[0].get_tip_labels()

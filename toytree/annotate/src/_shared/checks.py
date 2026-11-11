#!/usr/bin/env python

"""Utility functions for annotations."""

from __future__ import annotations

from typing import Any

import numpy as np

from toytree.core import ToyTree
from toytree.drawing import Cartesian, Mark, ToyTreeMark
from toytree.drawing.src.axes.scale_axes import (
    get_toytree_scale_cartesian as _get_scale_axes,
)
from toytree.utils import ToytreeError

CARTESIAN_TYPE_ERROR = """\
'axes' argument to annotation func must be a Cartesian object
containing a ToyTree Mark (drawing). For example:

>>> # get Cartesian axes from a toytree drawing
>>> canvas, axes, mark = tree.draw()
>>> tree.annotate.add_tip_markers(axes, size=9, color='red', xshift=20)
"""


def get_last_toytree_mark(axes: Cartesian) -> ToyTreeMark:
    """Return the last ToyTreeMark rendered on the Cartesian axes."""
    return get_toytree_marks(axes)[-1]


def get_toytree_marks(axes: Cartesian) -> list[ToyTreeMark]:
    """Return all rendered ``ToyTreeMark`` objects on one Cartesian axes."""
    if not isinstance(axes, Cartesian):
        raise TypeError(CARTESIAN_TYPE_ERROR)
    targets = axes._scenegraph.targets(axes, "render")
    tree_marks = [i for i in targets if isinstance(i, ToyTreeMark)]
    if not tree_marks:
        raise ToytreeError(
            "No tree drawings (ToyTreeMark) have been rendered on the "
            "Cartesian axes. First draw a ToyTree."
        )
    return tree_marks


def get_last_toytree_mark_for_tree(axes: Cartesian, tree: ToyTree) -> ToyTreeMark:
    """Return the newest rendered mark associated with one ``ToyTree``."""
    tree_marks = get_toytree_marks(axes)
    matches = [
        mark
        for mark in tree_marks
        if getattr(mark, "_toytree_source_tree", None) is tree
    ]
    if matches:
        assert_tree_matches_mark(tree, matches[-1])
        return matches[-1]

    # Backward-compatible fallback for older marks that do not record their
    # source tree identity. Preserve single-tree behavior but refuse to guess
    # on shared axes where "last rendered" can silently annotate the wrong tree.
    if len(tree_marks) > 1:
        raise ToytreeError(
            "Multiple ToyTreeMarks are rendered on these Cartesian axes, "
            "but none record source-tree identity for the provided tree. "
            "Tree selection is ambiguous."
        )
    mark = tree_marks[0]
    assert_tree_matches_mark(tree, mark)
    return mark


def assert_tree_matches_mark(tree: ToyTree, mark: Mark) -> None:
    """Raise exception if mark does not match up with tree data."""
    if getattr(mark, "_toytree_source_tree", tree) is not tree:
        raise ToytreeError("axes must contain a drawing of the supplied tree.")
    nnodes_in_mark = mark.ntable.shape[0]
    if tree.nnodes != nnodes_in_mark:
        raise ToytreeError(
            f"Cannot annotate a tree drawing containing {nnodes_in_mark} nodes "
            f"with a tree that has {tree.nnodes} nodes. Redraw the tree first."
        )


def get_toytree_scale_cartesian(
    axes: Cartesian,
    mark: ToyTreeMark | None = None,
    create: bool = False,
) -> Cartesian | None:  # noqa: E501
    """Return the hidden companion Cartesian used for tree scale bars."""
    return _get_scale_axes(axes, mark=mark, create=create)


def normalize_tip_mask(tree: ToyTree, mask: Any) -> np.ndarray:
    """Return a boolean tip mask from accepted tip-annotation mask formats.

    Accepted mask values are:
    - ``None``: show all tips.
    - ``bool``: show all tips when True, or none when False.
    - ``tuple`` of len 3: ``(show_tips, show_internal, show_root)``.
    - array-like of size ``ntips``.
    """
    if mask is None:
        return tree.get_tip_mask(show_tips=True)

    if isinstance(mask, (bool, np.bool_)):
        return tree.get_tip_mask(show_tips=bool(mask))

    if isinstance(mask, tuple):
        if len(mask) != 3:
            raise ValueError(
                "mask tuple must be length 3: " "(show_tips, show_internal, show_root)."
            )
        return tree.get_node_mask(
            show_tips=bool(mask[0]),
            show_internal=bool(mask[1]),
            show_root=bool(mask[2]),
        )[: tree.ntips]

    arr = np.asarray(mask)
    if arr.ndim != 1 or arr.size != tree.ntips:
        raise ValueError(
            f"mask array must be one-dimensional with size ntips ({tree.ntips}); "
            f"received shape {arr.shape}."
        )
    return arr.astype(bool)

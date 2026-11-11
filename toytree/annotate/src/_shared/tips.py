"""Placement shared by tip tiles, bars, and paths."""

import numpy as np
from toyplot.mark import Mark

from toytree.core import ToyTree
from toytree.drawing import Cartesian
from toytree.drawing.src.marks.mark_toytree import (
    set_marker_extents,
    set_tip_label_extents,
)


def _insert_mark_below_tree(axes: Cartesian, tree_mark: Mark, mark: Mark) -> None:
    """Move an added annotation mark beneath the tree mark in scenegraph order."""
    for relation, owner in (("render", axes), ("map", axes.x), ("map", axes.y)):
        targets = axes._scenegraph._relationships[relation]._targets[owner]
        if mark in targets and tree_mark in targets:
            targets.remove(mark)
            targets.insert(targets.index(tree_mark), mark)


def _project_bbox_outward(
    left: np.ndarray,
    right: np.ndarray,
    top: np.ndarray,
    bottom: np.ndarray,
    unit_x: np.ndarray,
    unit_y: np.ndarray,
) -> np.ndarray:
    """Return the furthest bbox reach along one outward unit vector."""
    projections = np.column_stack(
        (
            left * unit_x + top * unit_y,
            left * unit_x + bottom * unit_y,
            right * unit_x + top * unit_y,
            right * unit_x + bottom * unit_y,
        )
    )
    return np.max(projections, axis=1)


def _get_tip_outward_unit_vectors(
    tree: ToyTree,
    tmark: Mark,
    show: np.ndarray,
    use_label_angles: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """Return outward unit vectors for shown tips in circular layouts."""
    ntips = tree.ntips
    if use_label_angles and getattr(tmark, "tip_labels_angles", None) is not None:
        angles = np.deg2rad(np.asarray(tmark.tip_labels_angles[:ntips], dtype=float))
        angles = angles[show]
        return np.cos(angles), -np.sin(angles)

    root_xy = np.asarray(
        getattr(tmark, "layout_center", tmark.ntable[tree.treenode.idx]), dtype=float
    )
    tips_xy = np.asarray(tmark.ttable[:ntips], dtype=float)[show]
    vectors = tips_xy - root_xy[None, :]
    norms = np.linalg.norm(vectors, axis=1)
    norms[norms == 0.0] = 1.0
    return vectors[:, 0] / norms, vectors[:, 1] / norms


def _resolve_outward_extent(
    tree: ToyTree,
    tmark: Mark,
    show: np.ndarray,
    left: np.ndarray,
    right: np.ndarray,
    top: np.ndarray,
    bottom: np.ndarray,
    *,
    use_label_angles: bool,
) -> np.ndarray:
    """Return outward extent for shown tips in the current tree layout."""
    layout = str(tmark.layout)
    if layout == "r":
        return right
    if layout == "l":
        return -left
    if layout == "u":
        return -top
    if layout == "d":
        return bottom
    if layout.startswith("c"):
        unit_x, unit_y = _get_tip_outward_unit_vectors(
            tree,
            tmark,
            show,
            use_label_angles,
        )
        return _project_bbox_outward(left, right, top, bottom, unit_x, unit_y)
    return np.zeros(int(np.sum(show)), dtype=float)


def _resolve_tip_overlay_auto_offset(
    tree: ToyTree,
    tmark: Mark,
    show: np.ndarray,
) -> float:
    """Return a default outward gap from the rendered tree tip geometry."""
    if not np.any(show):
        return 10.0

    ntips = tree.ntips
    if tmark.tip_labels is not None:
        extents = [np.zeros(tmark.nnodes, dtype=float) for _ in range(4)]
        left, right, top, bottom = set_tip_label_extents(tmark, extents)
        outward = _resolve_outward_extent(
            tree,
            tmark,
            show,
            left[:ntips][show],
            right[:ntips][show],
            top[:ntips][show],
            bottom[:ntips][show],
            use_label_angles=True,
        )
    else:
        extents = [np.zeros(tmark.nnodes, dtype=float) for _ in range(4)]
        left, right, top, bottom = set_marker_extents(tmark, extents)
        outward = _resolve_outward_extent(
            tree,
            tmark,
            show,
            left[:ntips][show],
            right[:ntips][show],
            top[:ntips][show],
            bottom[:ntips][show],
            use_label_angles=False,
        )

    return float(np.max(np.maximum(outward, 0.0)) + 10.0)

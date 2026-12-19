"""Shared edge-label formatting and selection for drawing and annotation."""

from collections.abc import Sequence

import numpy as np
import pandas as pd

from toytree.data._src.metadata.validation import is_missing_scalar
from toytree.drawing.src.geometry.root_stem import explicit_root_mask
from toytree.drawing.src.validation.validate_data import validate_mask
from toytree.utils import ToytreeError
from toytree.utils.src.label_format import validate_label_format


def coerce_edge_mask(tree, mask, nedges):
    """Return a copied Boolean show-mask in child-node index order."""
    if isinstance(mask, np.bool_):
        mask = bool(mask)
    if isinstance(mask, tuple):
        if len(mask) != 3 or any(v not in (0, 1) for v in mask):
            raise ToytreeError("mask tuple must contain three Boolean show flags.")
    elif mask is not None and not isinstance(mask, bool):
        arr = np.asarray(mask)
        if (
            arr.ndim != 1
            or arr.dtype != np.bool_
            or arr.size not in (tree.nnodes - 1, tree.nnodes)
        ):
            raise ToytreeError(
                "mask must be a one-dimensional Boolean node or edge array."
            )
        return np.pad(arr, (0, tree.nnodes - arr.size))[:nedges].copy()
    return validate_mask(tree, style={"node_mask": mask})[:nedges].copy()


def validate_edge_labels(tree, labels, mask, nedges):
    """Return formatted labels and a show-mask, including support selection.

    Missing values are removed before calling user formatters. Only named
    support inputs with an implicit mask collapse equal root-adjacent values;
    explicit masks and explicit label arrays always retain their selections.
    Geometry consumers must additionally hide the last slot without a stem.
    Explicit brace formats validate even for missing or hidden labels; value
    and callable errors identify the feature and child-node index. Default
    numeric formatting still falls back to text for string labels.
    """
    show = coerce_edge_mask(tree, mask, nedges)
    if nedges == tree.nnodes and not explicit_root_mask(mask, tree.nnodes):
        show[-1] = False
    if labels is None or labels is False:
        return None, show

    feature = None
    formatter = "{:.4g}"
    explicit_format = False
    args = []
    if labels is True:
        labels = "idx"
    if isinstance(labels, str):
        feature = labels
    elif isinstance(labels, tuple) and labels and isinstance(labels[0], str):
        feature, *formats = labels
        if formats:
            formatter, *args = formats
            explicit_format = True
            if isinstance(formatter, str):
                validate_label_format(formatter, "edge_labels")
        if not isinstance(formatter, str) and not callable(formatter):
            raise ToytreeError("Edge label formatter must be a string or callable.")

    if feature is not None:
        raw = tree.get_node_data(feature).to_numpy(copy=True)
    else:
        if not isinstance(labels, (Sequence, np.ndarray, pd.Series)):
            raise ToytreeError("edge_labels requires a feature or label sequence.")
        raw = np.asarray(labels, dtype=object)
        if raw.ndim != 1 or raw.size not in (tree.nnodes - 1, tree.nnodes):
            raise ToytreeError(
                "edge_labels requires a one-dimensional node or edge array."
            )
    if len(raw) == tree.nnodes - 1 and nedges == tree.nnodes:
        raw = np.append(raw, None)
        show[-1] = False
    raw = raw[:nedges]

    if feature == "support" and mask is None and tree.is_rooted():
        children = tree.treenode.children
        if len(children) == 2:
            first, second = sorted(n.idx for n in children)
            if show[first] and show[second]:
                left, right = raw[first], raw[second]
                if np.isfinite(left) and np.isfinite(right) and left == right:
                    show[second] = False

    result = []
    for idx, value in enumerate(raw):
        if is_missing_scalar(value):
            result.append("")
            continue
        try:
            text = (
                formatter(value, *args)
                if callable(formatter)
                else formatter.format(value)
            )
            result.append(str(text))
        except Exception as exc:
            if explicit_format:
                raise ToytreeError(
                    f"edge_labels formatter failed for feature {feature!r} "
                    f"at node {idx}: {exc}"
                ) from exc
            if not isinstance(exc, (ValueError, TypeError)):
                raise
            result.append(str(value))
    result = np.asarray(result, dtype=str)
    show &= result != ""
    return result, show

"""Shared rooting controls and score namespaces."""

import numpy as np

from toytree.utils import ToytreeError


def boolean(value, name):
    if not isinstance(value, (bool, np.bool_)):
        raise ToytreeError(f"{name} must be a Boolean.")
    return bool(value)


def score_names(method, prefix=None):
    if prefix is not None and (
        not isinstance(prefix, str)
        or not prefix.isidentifier()
        or prefix.startswith("_")
    ):
        raise ToytreeError(
            "prefix must be a nonempty identifier without a leading underscore."
        )
    base = f"{prefix}_{method}" if prefix is not None else method
    return base, f"{base}_root_prob"


def score_options(tree, method, store_scores, prefix, overwrite_features):
    boolean(store_scores, "store_scores")
    boolean(overwrite_features, "overwrite_features")
    names = score_names(method, prefix)
    if not store_scores and (prefix is not None or overwrite_features):
        raise ToytreeError("prefix and overwrite_features require store_scores=True.")
    occupied = set(tree.features) | set(tree.feature_metadata)
    collisions = sorted(occupied.intersection(names))
    if store_scores and collisions and not overwrite_features:
        raise ToytreeError(
            f"Score feature collisions: {', '.join(collisions)}; "
            "use prefix or overwrite_features=True (--prefix or --overwrite-features)."
        )
    return names


def edge_features(tree, entered):
    """Validate feature names and, when a tree is supplied, their existence."""
    if entered is None:
        return set()
    if isinstance(entered, str):
        entered = [entered]
    try:
        values = set(entered)
    except TypeError as exc:
        raise ToytreeError("edge_features must contain feature names.") from exc
    known = (
        set(tree.features) | set(tree.feature_metadata) if tree is not None else values
    )
    if any(
        not isinstance(i, str)
        or i.startswith("_")
        or i in {"name", "idx", "height", "up", "children"}
        for i in values
    ):
        raise ToytreeError(
            "edge_features cannot contain structural or private attributes."
        )
    if values - known:
        raise ToytreeError(f"Unknown edge features: {sorted(values - known)}")
    return values


def clock_cv(values, ddof):
    """Scale before moments, preserving the specified CV definition."""
    values = np.asarray(values, dtype=float)
    if not np.isfinite(values).all():
        raise ToytreeError("Root path distances overflowed; rescale branch lengths.")
    scale = values.max()
    if not scale:
        return 0.0
    values = values / scale
    return float(100 * values.std(ddof=ddof) / values.mean())

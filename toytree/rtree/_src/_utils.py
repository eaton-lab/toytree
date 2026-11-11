"""Shared validation and random-number helpers for tree simulation."""

from __future__ import annotations

from collections.abc import Iterable
from functools import wraps
from numbers import Integral, Real
from typing import TypeAlias

import numpy as np

from toytree.core.tree import ToyTree
from toytree.utils import ToytreeError

RNGSeed: TypeAlias = (
    int | np.integer | np.random.Generator | np.random.SeedSequence | None
)


def get_rng(seed: RNGSeed) -> np.random.Generator:
    """Return a NumPy generator while preserving supplied generator state."""
    if isinstance(seed, np.random.Generator):
        return seed
    if isinstance(seed, np.random.SeedSequence) or seed is None:
        return np.random.default_rng(seed)
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, Integral):
        raise ToytreeError(
            "seed must be an integer, numpy.random.Generator, "
            "numpy.random.SeedSequence, or None."
        )
    try:
        return np.random.default_rng(int(seed))
    except ValueError as exc:
        raise ToytreeError("integer seeds must be nonnegative.") from exc


def validate_bool(value: object, name: str) -> bool:
    """Return a bool after rejecting truthy non-boolean values."""
    if not isinstance(value, (bool, np.bool_)):
        raise ToytreeError(f"{name} must be a boolean.")
    return bool(value)


def validate_int(value: object, name: str, minimum: int) -> int:
    """Return an integer after rejecting booleans and out-of-range values."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    result = int(value)
    if result < minimum:
        raise ToytreeError(f"{name} must be an integer >= {minimum}.")
    return result


def validate_real(
    value: object,
    name: str,
    *,
    minimum: float | None = None,
    strict_minimum: bool = False,
) -> float:
    """Return a finite real number subject to an optional lower bound."""
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        qualifier = ">" if strict_minimum else ">="
        suffix = "" if minimum is None else f" {qualifier} {minimum}"
        raise ToytreeError(f"{name} must be a finite numeric value{suffix}.")
    try:
        result = float(value)
    except (ValueError, OverflowError) as exc:
        raise ToytreeError(f"{name} must be a finite numeric value.") from exc
    if not np.isfinite(result):
        raise ToytreeError(f"{name} must be a finite numeric value.")
    if minimum is not None:
        invalid = result <= minimum if strict_minimum else result < minimum
        if invalid:
            qualifier = ">" if strict_minimum else ">="
            raise ToytreeError(
                f"{name} must be a finite numeric value {qualifier} {minimum}."
            )
    return result


def normalize_names(
    names: Iterable[object] | None,
    size: int,
    *,
    size_name: str = "ntips",
) -> list[str] | None:
    """Normalize explicit labels and require one unique label per tip."""
    if names is None:
        return None
    if isinstance(names, (str, bytes)):
        raise ValueError("names must be an iterable of labels, not one string.")
    try:
        labels = [str(item) for item in names]
    except TypeError as exc:
        raise ValueError("names must be an iterable of labels.") from exc
    if len(labels) != size:
        raise ValueError(f"len(names)={len(labels)} does not match {size_name}={size}.")
    if any(not label.strip() for label in labels):
        raise ValueError("names must contain nonempty labels.")
    if len(set(labels)) != len(labels):
        raise ValueError("names must contain unique labels after string conversion.")
    return labels


def assign_tip_names(
    tree: ToyTree,
    names: list[str] | None,
    randomize_labels: bool,
    rng: np.random.Generator,
) -> None:
    """Assign generated or explicit labels to tips in place."""
    labels = [f"r{idx}" for idx in range(tree.ntips)] if names is None else list(names)
    if randomize_labels:
        labels = [labels[int(idx)] for idx in rng.permutation(tree.ntips)]
    for node, label in zip(tree[: tree.ntips], labels):
        node.name = label


def checked_positive(value, name):
    """Reject nonfinite or numerically vanished positive derived quantities."""
    if not np.isfinite(value) or value <= 0:
        raise ToytreeError(
            f"{name} must remain finite and positive; rescale the parameters."
        )
    return float(value)


def validate_generated_tree(tree):
    """Check lengths and root-to-node geometry, including an explicit stem."""
    paths = {id(tree.treenode): 0.0}
    for node in tree.traverse("preorder"):
        if not np.isfinite(node.dist) or node.dist < 0:
            raise ToytreeError(
                "simulated branch lengths must be finite and nonnegative."
            )
        if not node.is_root():
            paths[id(node)] = paths[id(node.up)] + node.dist
        if not np.isfinite(paths[id(node)]) or not np.isfinite(node.height):
            raise ToytreeError(
                "simulated tree geometry overflowed; rescale the parameters."
            )


def checked_simulation(function):
    """Turn numerical failures into actionable errors and validate returned trees."""

    @wraps(function)
    def wrapped(*args, **kwargs):
        try:
            with np.errstate(
                over="raise", invalid="raise", divide="raise", under="ignore"
            ):
                result = function(*args, **kwargs)
                trees = (
                    (result,)
                    if isinstance(result, ToyTree)
                    else (
                        result.complete_tree,
                        result.reconstructed_tree,
                    )
                )
                for tree in trees:
                    if tree is not None:
                        validate_generated_tree(tree)
                return result
        except (FloatingPointError, OverflowError, ZeroDivisionError) as exc:
            raise ToytreeError(
                f"{function.__name__} exceeded numeric precision; "
                "rescale the parameters."
            ) from exc

    return wrapped


def scale_to_root_height(tree: ToyTree, treeheight: float) -> None:
    """Stage proportional lengths before updating the requested root height."""
    current = checked_positive(tree.treenode.height, "current root height")
    lengths = []
    for node in tree[:-1]:
        value = (node.dist / current) * treeheight
        if node.dist > 0:
            checked_positive(value, "scaled branch length")
        lengths.append(value)
    for node, value in zip(tree[:-1], lengths):
        node._dist = value
    tree._update()


def extend_tips_to_present(tree: ToyTree) -> None:
    """Stage terminal extensions before applying them."""
    lengths = [node._dist + node._height for node in tree[: tree.ntips]]
    if not np.isfinite(lengths).all() or any(i < 0 for i in lengths):
        raise ToytreeError("tip extension must remain finite and nonnegative.")
    for node, value in zip(tree[: tree.ntips], lengths):
        node._dist = value
    tree._update()

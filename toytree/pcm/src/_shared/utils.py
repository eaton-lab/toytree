"""Shape validation and ordered summaries of tip metrics across trees."""

from __future__ import annotations

from collections import deque
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack, closing
from pathlib import Path
from typing import TYPE_CHECKING, Callable, Sequence, Union

import numpy as np
import pandas as pd

from toytree.pcm.src._shared.validation import validate_positive_int
from toytree.utils import ToytreeError

if TYPE_CHECKING:
    from toytree.core import MultiTree, ToyTree

feature = Union[str, Sequence[float], pd.Series, pd.DataFrame]


def _validate_features(x: feature, max_dim: int, size: int) -> np.ndarray:
    """Validate data has correct dimensions and size."""
    if isinstance(x, pd.DataFrame) and x.shape[1] == 1:
        x = x.iloc[:, 0]
    x = np.asarray(x)
    if x.ndim == 0 or x.ndim > max_dim:
        raise ValueError(f"feature ndim ({x.ndim}) exceeds allowed ndim ({max_dim}).")
    if x.shape[0] != size:
        raise ValueError(f"feature must contain exactly {size} observations.")
    return x


def _iter_trees(trees):
    """Yield parsed trees, closing a line-oriented Newick file on every exit."""
    import toytree

    if isinstance(trees, toytree.ToyTree):
        yield trees
    elif isinstance(trees, (list, toytree.MultiTree)):
        for tree in trees:
            if not isinstance(tree, toytree.ToyTree):
                tree = toytree.tree(tree)
            yield tree
    elif isinstance(trees, (str, Path)):
        with Path(trees).open() as stream:
            for line in stream:
                if line.strip():
                    yield toytree.tree(line)
    else:
        raise ToytreeError(
            "trees must be a ToyTree, MultiTree, list, or Newick file path."
        )


def _tip_labels(tree):
    labels = tree.get_tip_labels()
    if len(set(labels)) != len(labels):
        raise ToytreeError("Tree tip names must be unique to align metric results.")
    return labels


def calculate_posterior(
    function: Callable,
    trees: Union[str, ToyTree, MultiTree],
    njobs: int = 1,
    **kwargs,
) -> pd.DataFrame:
    """Summarize a tip metric across trees aligned to the first tree's tip order.

    Each tree must have the same uniquely named tips. Newick files contain one
    tree per nonempty line. At most ``njobs`` trees are in flight; results retain
    input order regardless of completion order. Files and workers are closed on
    success or failure. Standard deviation uses the sample convention (ddof=1),
    and the percentile columns are the central 95% interval across trees.
    """
    njobs = validate_positive_int(njobs, "njobs")
    with ExitStack() as stack:
        iterator = stack.enter_context(closing(_iter_trees(trees)))
        try:
            first = next(iterator)
        except StopIteration as exc:
            raise ToytreeError("At least one tree is required.") from exc
        labels = _tip_labels(first)
        expected = set(labels)

        def validated():
            yield first
            for tree in iterator:
                if set(_tip_labels(tree)) != expected:
                    raise ToytreeError("All trees must contain the same tip names.")
                yield tree

        def values(result):
            if not isinstance(result, pd.Series) or not result.index.is_unique:
                raise ToytreeError(
                    "Tip metrics must return a Series with unique tip names."
                )
            if set(result.index) != expected:
                raise ToytreeError(
                    "Tip metric results must match the tree's tip names."
                )
            return result.loc[labels].to_numpy(dtype=float)

        columns = []
        if njobs == 1:
            columns = [values(function(tree, **kwargs)) for tree in validated()]
        else:
            pool = stack.enter_context(ProcessPoolExecutor(max_workers=njobs))
            pending = deque()
            for tree in validated():
                pending.append(pool.submit(function, tree, **kwargs))
                if len(pending) == njobs:
                    columns.append(values(pending.popleft().result()))
            while pending:
                columns.append(values(pending.popleft().result()))
    arr = pd.DataFrame(np.column_stack(columns), index=labels)
    return pd.DataFrame(
        {
            "mean": arr.mean(axis=1),
            "median": arr.median(axis=1),
            "std": arr.std(axis=1),
            "2.5%": np.percentile(arr, 2.5, axis=1),
            "97.5%": np.percentile(arr, 97.5, axis=1),
            "min": arr.min(axis=1),
            "max": arr.max(axis=1),
        }
    )

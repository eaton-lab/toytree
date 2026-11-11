#!/usr/bin/env python

"""Functions for calculating diversification related statistics."""

from typing import TypeVar, Union

import numpy as np
import pandas as pd

from toytree.pcm.src._shared.utils import _tip_labels, calculate_posterior
from toytree.pcm.src._shared.validation import validate_tree

ToyTree = TypeVar("ToyTree")
MultiTree = TypeVar("MultiTree")

__all__ = [
    "get_tip_level_diversification",
    "get_equal_splits",
]


def _get_equal_splits(tree: ToyTree) -> pd.Series:
    """Return equal splits (ES) metric sensu Redding and Mooers 2006.
    See :meth:`.get_equal_splits`
    """
    validate_tree(tree)
    labels = _tip_labels(tree)
    values = []
    for tip in tree[: tree.ntips]:
        node = tip
        weight = 1.0
        value = 0.0
        while node.up is not None:
            value += node.dist / weight
            node = node.up
            weight *= len(node.children)
        values.append(value)
    return pd.Series(values, index=labels, name="ES", dtype=np.float64)


def _get_tip_level_diversification(tree: ToyTree):
    """Return tip-level diversification rates sensu Jetz 2012.
    See :meth:`.get_tip_level_diversification`
    """
    # ensure tree is a tree
    data = 1 / get_equal_splits(tree)
    data.name = "DR"
    return data


def get_equal_splits(
    trees: Union[ToyTree, MultiTree, str],
    njobs: int = 1,
) -> pd.DataFrame:
    """Return equal splits (ES) metric sensu Redding and Mooers 2006.

    Parameters
    ----------
    trees: ToyTree, MultiTree, or newick file of one or more trees.
        One or more input trees.
    njobs: int
        Distribute N jobs in parallel using ProcessPoolExecutor.

    Returns
    -------
    pandas.DataFrame or pandas.Series
        If multiple trees a DataFrame with posterior statistics is
        returned, else a Series with stats for a single tree.

    Notes
    -----
    Each tip receives its pendant edge in full. An ancestral edge is shared
    equally at each downstream branching event, using the actual number of
    children at multifurcations. The root stem is excluded. Tip names must be
    unique and non-root branch lengths finite and nonnegative.
    """
    import toytree

    if isinstance(trees, toytree.ToyTree):
        return _get_equal_splits(trees)
    return calculate_posterior(_get_equal_splits, trees, njobs)


def get_tip_level_diversification(
    trees: Union[ToyTree, MultiTree, str],
    njobs: int = 1,
    **kwargs,
) -> pd.DataFrame:
    """Return tip-level diversification rates sensu Jetz 2012.

    DR is the reciprocal of equal splits. Zero equal splits gives infinite DR.
    Non-root edges must be finite and nonnegative, with uniquely named tips.

    Parameters
    ----------
    trees: ToyTree, MultiTree, or newick file of one or more trees.
        One or more input trees.
    njobs: int
        Distribute N jobs in parallel using ProcessPoolExecutor.
    **kwargs: dict
        A dictionary of arguments to the Callable function.

    Returns
    -------
    pandas.DataFrame or pandas.Series
        If multiple trees a DataFrame with posterior statistics is
        returned, else a Series with stats for a single tree.
    """
    import toytree

    if isinstance(trees, toytree.ToyTree):
        return _get_tip_level_diversification(trees, **kwargs)
    return calculate_posterior(_get_tip_level_diversification, trees, njobs, **kwargs)

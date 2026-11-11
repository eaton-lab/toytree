#!/usr/bin/env python

"""Simulate quantitative responses under a Patsy-specified PGLS model.

The simulator uses a two-part evolutionary data-generating process:
``Y = X @ beta + epsilon``. The fixed-effects component ``X @ beta`` is built
from tip-level predictors using Patsy, while ``epsilon`` is a continuous trait
simulated under Brownian motion on a Pagel-lambda transformed tree.

This setup is useful for benchmarking PGLS implementations because both
regression coefficients and phylogenetic signal are known by construction.

Examples
--------
Store a predictor and response directly on the tree:

>>> import toytree
>>> tree = toytree.rtree.unittree(ntips=40, seed=123)
>>> _ = tree.pcm.simulate_continuous_trait(
...     model="bm", params=0.5, name="size", inplace=True, seed=1,
... )
>>> _ = tree.pcm.simulate_pgls_trait(
...     "response ~ size", betas={"Intercept": 0.5, "size": 1.2},
...     lambda_=0.7, sigma2=0.3, inplace=True, seed=3,
... )
"""

from __future__ import annotations

import keyword
from typing import TYPE_CHECKING, Mapping

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared.validation import (
    RNGSeed,
    get_rng,
    validate_bool,
    validate_tree,
)
from toytree.pcm.src.simulation._regression_sim_shared import (
    build_simulation_design,
    coerce_beta_vector,
    merge_tip_predictor_data,
    simulate_phylogenetic_residual,
)
from toytree.utils import ToytreeError

if TYPE_CHECKING:
    from toytree.core import ToyTree

__all__ = ["simulate_pgls_trait"]


@add_subpackage_method(PhyloCompAPI)
def simulate_pgls_trait(
    tree: ToyTree,
    formula: str,
    betas: Mapping[str, float],
    lambda_: float = 1.0,
    sigma2: float = 1.0,
    data: pd.DataFrame | None = None,
    seed: RNGSeed = None,
    *,
    inplace: bool = False,
) -> pd.Series:
    """Simulate a quantitative response with phylogenetically correlated residuals.

    The regression mean ``X @ beta`` uses tip predictors expanded by Patsy.
    Zero-root Brownian motion on a normalized lambda-transformed tree supplies
    residual covariance. Predictors are held fixed during each call.

    Parameters
    ----------
    tree : ToyTree
        Tree defining residual covariance. A working copy is scaled to root
        height one; the original branch lengths are unchanged. Tip names must
        be unique.
    formula : str
        Formula with a response name and Patsy predictors, e.g. ``y ~ size``
        or ``y ~ size + C(group)``. Missing RHS values exclude the affected tip.
    betas : Mapping[str, float]
        Finite scalar coefficients keyed by exact expanded design-column names,
        e.g. ``Intercept``, ``size``, and ``C(group)[T.B]``.
    lambda_ : float, default=1.0
        Residual Pagel lambda, between zero and ``max_λ(tree)`` on the normalized
        tree. It scales shared covariance while preserving tip variances.
    sigma2 : float, default=1.0
        Finite nonnegative process variance on the normalized tree scale.
        Zero returns the deterministic regression mean. On an ultrametric tree,
        this is the marginal residual variance at every tip.
    data : pandas.DataFrame or None
        Optional predictor table indexed by tip names or node indices. Supplied
        columns override tree features for this call without changing them.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Random-number source. A supplied Generator is consumed in place.
    inplace : bool, default=False
        Also store the response under its formula name. Replace previous values
        of that feature; excluded tips and all internal nodes receive NaN.
        The response name must be a plain nonreserved feature identifier.
        Other features, node names, and branch lengths are unchanged.

    Returns
    -------
    pandas.Series
        Response values indexed by retained tip names in tree order. The Series
        is returned even with inplace=True, and is named after the response.

    Raises
    ------
    ToytreeError
        If inputs are invalid, beta names do not match design columns, fewer
        than two tips remain, or the computed mean or response is nonfinite.

    Examples
    --------
    Store predictors and responses on the tree, ready for fitting:

    >>> import toytree
    >>> tree = toytree.rtree.unittree(ntips=30, seed=10)
    >>> _ = tree.pcm.simulate_continuous_trait(
    ...     model="bm", params=1.0, name="size", inplace=True, seed=11,
    ... )
    >>> response = tree.pcm.simulate_pgls_trait(
    ...     "y ~ size", betas={"Intercept": 0.5, "size": 1.0},
    ...     lambda_=0.6, sigma2=0.4, inplace=True, seed=13,
    ... )
    >>> fit = tree.pcm.pgls("y ~ size", lambda_=0.6)
    """
    inplace = validate_bool(inplace, "inplace")
    validate_tree(tree)
    rng = get_rng(seed)
    tip_data = merge_tip_predictor_data(tree, data)
    ycol, xmat = build_simulation_design(
        formula, tip_data, method_name="simulate_pgls_trait"
    )
    if inplace and (
        not ycol.isidentifier()
        or keyword.iskeyword(ycol)
        or ycol.startswith("_")
        or ycol in {"name", "dist", "height", "support", "idx", "up", "children"}
        or hasattr(type(tree[0]), ycol)
    ):
        raise ToytreeError(
            "inplace response must be a plain feature name, "
            "not a reserved node attribute."
        )
    beta_vec = coerce_beta_vector(xmat, betas)

    with np.errstate(over="ignore", invalid="ignore"):
        mu = xmat.to_numpy(dtype=float) @ beta_vec
    if not np.isfinite(mu).all():
        raise ToytreeError(
            "The regression mean must be finite; check predictor and beta scales."
        )
    residual = simulate_phylogenetic_residual(
        tree,
        lambda_=lambda_,
        sigma2=sigma2,
        retained_tips=xmat.index,
        seed=rng,
    )
    out = pd.Series(mu + residual.to_numpy(dtype=float), index=xmat.index, name=ycol)
    if not np.isfinite(out.to_numpy()).all():
        raise ToytreeError("The simulated response must be finite; check model scales.")
    if inplace:
        # Use tip indices rather than name queries, which can also match ancestors.
        values = {node.idx: out.get(node.name, np.nan) for node in tree[: tree.ntips]}
        tree.set_node_data(ycol, values, default=np.nan, inplace=True)
    return out

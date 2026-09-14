"""Simulate an ordered character by thresholding a continuous BM liability."""

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._inference_utils import validate_tree
from toytree.pcm.src.sim._utils import (
    get_rng,
    validate_bool,
    validate_finite_float,
    validate_nonnegative_float,
)
from toytree.pcm.src.sim.sim_continuous import simulate_continuous_trait
from toytree.pcm.src.traits._threshold_model import (
    category_indices,
    cutpoints,
    ordered_labels,
    simulation_feature_name,
)
from toytree.utils import ToytreeError

__all__ = ["simulate_discrete_threshold_trait"]


@add_subpackage_method(PhyloCompAPI)
def simulate_discrete_threshold_trait(
    tree,
    thresholds,
    *,
    root_state=0.0,
    sigma2=1.0,
    state_names=None,
    name="X",
    tips_only=False,
    inplace=False,
    seed=None,
):
    """Simulate ordered categories and their underlying Brownian liabilities.

    Parameters
    ----------
    tree : ToyTree
        Tree with finite nonnegative branch durations in the supplied time
        units. Zero edges preserve liability exactly; negative lengths raise.
        Non-ultrametric trees and polytomies are supported.
    thresholds : sequence of float
        At least one finite, strictly increasing cutpoint in liability units.
        K-1 cutpoints define K ordered categories. Each interval includes its
        lower endpoint and excludes its upper endpoint; equality at a cutpoint
        therefore enters the higher category. Outer intervals are unbounded.
    root_state : float, default=0.0
        Fixed root liability in the same units as thresholds. To sample a root
        prior, draw this value explicitly before calling the simulator.
    sigma2 : float, default=1.0
        Finite nonnegative diffusion variance per branch-time unit. A branch
        of duration t adds an independent Normal(0, sigma2*t) increment. Zero
        diffusion gives deterministic liabilities equal to the root value.
    state_names : sequence of str or int, or None
        Unique homogeneous labels in the intended category order. None uses
        integers 0..K-1. Order is never inferred alphabetically or from which
        categories happen to appear in a realization.
    name : str, default='X'
        Category column name; continuous truth is named '{name}_liability'.
        Core/private node attributes and method names are reserved.
    tips_only : bool, default=False
        Return and optionally store tips only; otherwise retain all nodes.
    inplace : bool, default=False
        Also store both output columns as node features. Missing internal
        values are set to NaN when tips_only is True.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Simulation RNG contract. A Generator advances in place. An integer
        or SeedSequence initializes a fresh reproducible stream.

    Returns
    -------
    pandas.DataFrame
        Category and liability columns indexed by node idx. Metadata retains
        thresholds, diffusion, root liability and the complete category order,
        including absent categories. Supply only the category column for
        inference; liabilities are simulated truth, not extra observations.

    Notes
    -----
    This is a latent continuous process, not a memoryless finite-state CTMC.
    Observed categories alone do not identify liability location and scale.
    For threshold inference with diffusion fixed to one and first cut at zero,
    transform L, every cut and the root by (value - first_cut)/sqrt(sigma2),
    and transform root-prior means/SDs consistently. This requires sigma2 > 0;
    the zero-diffusion generator has no equivalent nondegenerate standardized
    model. Only node values are generated, not complete paths or crossing times.
    """
    tree = validate_tree(tree)
    cuts = cutpoints(thresholds)
    labels = ordered_labels(len(cuts) + 1, state_names)
    name = simulation_feature_name(name)
    tips_only = validate_bool(tips_only, "tips_only")
    inplace = validate_bool(inplace, "inplace")
    root_state = validate_finite_float(root_state, "root_state")
    sigma2 = validate_nonnegative_float(sigma2, "sigma2")
    rng = get_rng(seed)
    liability_name = f"{name}_liability"
    liabilities = simulate_continuous_trait(
        tree,
        model="bm",
        params=sigma2,
        root_state=root_state,
        name=liability_name,
        seed=rng,
    ).to_numpy()
    if not np.isfinite(liabilities).all():
        raise ToytreeError(
            "Simulated liabilities overflow; rescale branch or liability units."
        )
    states = category_indices(liabilities, cuts)
    frame = pd.DataFrame(
        {name: np.asarray(labels)[states], liability_name: liabilities},
        index=range(tree.nnodes),
    )
    if tips_only:
        frame = frame.iloc[: tree.ntips].copy()
    frame.attrs.update(
        model="BM liability threshold",
        thresholds=tuple(cuts),
        sigma2=sigma2,
        root_state=root_state,
        state_names=labels,
        category_intervals="[lower, upper)",
    )
    if inplace:
        for column in frame:
            tree.set_node_data(column, frame[column], default=np.nan, inplace=True)
    return frame

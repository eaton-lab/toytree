"""Simulate ordered characters by thresholding Brownian or OU liabilities."""

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import validate_tree
from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_bool,
    validate_finite_float,
    validate_nonnegative_float,
)
from toytree.pcm.src.simulation.sim_continuous import simulate_continuous_trait
from toytree.pcm.src.threshold._threshold_model import (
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
    model="bm",
    root_state=0.0,
    sigma2=1.0,
    alpha=None,
    optimum=None,
    regime=None,
    state_labels=None,
    name="X",
    tips_only=False,
    inplace=False,
    seed=None,
):
    """Simulate ordered categories and their Brownian or OU liabilities.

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
    model : {"bm", "ou"}, default="bm"
        Liability evolution. BM accumulates independent increments. OU adds
        attraction toward an optimum; names are case-insensitive. Node values
        are generated, not continuous paths or threshold-crossing times.
    alpha : float, optional
        OU attraction strength in inverse branch-time units; required for OU,
        finite and nonnegative. Zero is the exact BM limit. Half-life is
        log(2)/alpha for positive alpha. Invalid for BM.
    optimum : float, mapping, or None
        OU preferred liability, in threshold units. None uses root_state; a
        scalar applies to every edge. A complete regime-label mapping specifies
        one optimum per incoming-edge regime. Unlike fitting, None does not
        estimate an optimum. Invalid for BM.
    regime : str, pandas.Series, or None
        Feature name or observations indexed by exact node idx/unique name.
        Every nonroot node needs a label for its incoming edge, including zero
        edges; the root label is unused. Duplicate/ambiguous identities and
        missing/extra optimum keys are errors. Alpha and sigma2 remain shared.
        Supplied regimes are fixed, not inferred. Invalid for BM.
    root_state : float, default=0.0
        Fixed root liability in the same units as thresholds. To sample a root
        prior, draw this value explicitly before calling the simulator.
    sigma2 : float, default=1.0
        Finite nonnegative diffusion variance per branch-time unit. A branch
        of duration t adds innovation variance sigma2*t under BM, or
        sigma2*(1-exp(-2*alpha*t))/(2*alpha) under positive-alpha OU. Zero
        diffusion gives deterministic liabilities: BM stays at the root;
        OU moves toward its edge optimum without random innovations.
    state_labels : sequence of str or int, or None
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
        values are set to NaN when tips_only is True. The category feature
        stores state_labels in increasing liability order and type=
        "categorical"; the liability feature has no categorical metadata.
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
    transform OU optima the same way, and transform root-prior means/SDs
    consistently; alpha is unchanged. This requires sigma2 > 0;
    the zero-diffusion generator has no equivalent nondegenerate standardized
    model. Only node values are generated, not complete paths or crossing times.
    """
    tree = validate_tree(tree)
    cuts = cutpoints(thresholds)
    labels = ordered_labels(len(cuts) + 1, state_labels)
    name = simulation_feature_name(name)
    tips_only = validate_bool(tips_only, "tips_only")
    inplace = validate_bool(inplace, "inplace")
    root_state = validate_finite_float(root_state, "root_state")
    sigma2 = validate_nonnegative_float(sigma2, "sigma2")
    rng = get_rng(seed)
    liability_name = f"{name}_liability"
    if not isinstance(model, str) or model.lower() not in ("bm", "ou"):
        raise ToytreeError("model must be 'bm' or 'ou'.")
    model = model.lower()
    settings = dict(model="bm", params=sigma2)
    ou_metadata = {}
    if model == "bm":
        if alpha is not None or optimum is not None or regime is not None:
            raise ToytreeError("alpha, optimum and regime require model='ou'.")
    else:
        from toytree.pcm.src.threshold._threshold_ou_model import (
            regime_values,
            resolve_regimes,
        )

        alpha = validate_nonnegative_float(alpha, "alpha")
        regime_labels, codes, aligned_regime = resolve_regimes(tree, regime)
        optima = regime_values(
            root_state if optimum is None else optimum, regime_labels, "optimum"
        )
        settings = dict(
            model="ou",
            params=(sigma2, alpha),
            optimum=optima[0] if regime is None else dict(zip(regime_labels, optima)),
            regime=aligned_regime,
        )
        ou_metadata = dict(
            alpha=alpha,
            optimum=optima,
            regime_labels=regime_labels,
            regime_codes=tuple(int(x) for x in codes),
        )
    liabilities = simulate_continuous_trait(
        tree,
        root_state=root_state,
        name=liability_name,
        seed=rng,
        **settings,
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
        model="BM liability threshold" if model == "bm" else "OU liability threshold",
        thresholds=tuple(cuts),
        sigma2=sigma2,
        root_state=root_state,
        state_labels=labels,
        category_intervals="[lower, upper)",
    )
    frame.attrs.update(ou_metadata)
    # Keep declarations local to each column: pandas propagates DataFrame attrs
    # to both Series, but continuous liabilities must never inherit state labels.
    frame.attrs["feature_metadata"] = {
        name: {"state_labels": labels, "type": "categorical"},
        liability_name: {},
    }
    if inplace:
        for column in frame:
            tree.set_node_data(column, frame[column], default=np.nan, inplace=True)
    return frame

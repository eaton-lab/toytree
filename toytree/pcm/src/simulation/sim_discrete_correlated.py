"""Generate paired binary characters with independent or dependent CTMC rates."""

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import validate_tree
from toytree.pcm.src._shared.validation import get_rng, validate_bool
from toytree.pcm.src.discrete._ctmc_fit import (
    resolve_root,
    root_specification,
    simulate_states,
)
from toytree.pcm.src.discrete.fit_discrete_correlated_ctmc import (
    _correlated_model,
    _simulation_q,
    _state_orders,
    _trait_names,
)
from toytree.utils import ToytreeError

__all__ = ["simulate_discrete_correlated_trait"]


@add_subpackage_method(PhyloCompAPI)
def simulate_discrete_correlated_trait(
    tree,
    model="dependent",
    params=None,
    *,
    state_labels=None,
    root_prior=None,
    names=("X1", "X2"),
    tips_only=False,
    inplace=False,
    seed=None,
):
    """Simulate two binary characters as a four-state continuous-time process.

    Parameters
    ----------
    tree : ToyTree
        Finite nonnegative branch durations in original time units. Zero
        branches preserve both characters; non-ultrametric trees are supported.
    model : {'independent', 'dependent'}, default='dependent'
        Independent forward/reverse rates per character or eight conditional
        directional rates. Simultaneous changes of both characters are forbidden.
    params : 4-by-4 array
        Required direct off-diagonal rates per branch-time unit in compound
        order. Diagonals are ignored. Entries must be finite/nonnegative and
        respect model ties and structural zeros. No random rate matrix is
        invented. A fitted result's simulation_params supplies this format.
    state_labels : mapping or None
        Each output trait name maps to two ordered unique integer/string labels.
        A component's labels have one homogeneous type. None uses (0, 1) for
        each. Compound order is their Cartesian product in names order.
    root_prior : array-like, 'stationary', or None
        Joint probabilities in compound order; None is uniform. A one-hot
        vector fixes the joint root. 'stationary' requires a unique stationary
        distribution. A correlated joint prior can associate independently
        evolving characters, so the root assumption is separate from Q.
    names : pair of str, default=('X1', 'X2')
        Distinct output feature names; core node attributes are reserved.
    tips_only : bool, default=False
        Return/store tips only when True; otherwise retain all-node truth.
    inplace : bool, default=False
        Also store both returned columns as node features.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Existing simulation RNG contract; a Generator advances in place.
        Integers and SeedSequences initialize fresh streams.

    Returns
    -------
    pandas.DataFrame
        Two named observed-character columns indexed by node idx. Metadata
        records complete state orders, compound states, direct Q, model and
        resolved joint prior. Slice tips for fitting; internal simulation truth
        supplied to the fitter would instead become fixed observed evidence.
        This generates node states, not event times or complete branch histories.
        The generative model does not identify a causal direction between traits.

    Raises
    ------
    ToytreeError
        Invalid trees, rates, controls or labels, conflicting equality groups,
        forbidden simultaneous changes or a nonunique stationary root prior.
    """
    tree, model = validate_tree(tree), _correlated_model(model)
    names = _trait_names(names)
    if any(
        n in {"name", "idx", "dist", "height", "up", "children", "support"}
        for n in names
    ):
        raise ToytreeError("Output names collide with a core node attribute.")
    tips_only, inplace = (
        validate_bool(tips_only, "tips_only"),
        validate_bool(inplace, "inplace"),
    )
    orders = _state_orders(names, state_labels)
    qmatrix = _simulation_q(params, model)
    prior = resolve_root(qmatrix, root_specification(root_prior, 4))
    states = simulate_states(tree, qmatrix, prior, get_rng(seed))
    frame = pd.DataFrame(
        {
            names[0]: np.asarray(orders[names[0]])[states // 2],
            names[1]: np.asarray(orders[names[1]])[states % 2],
        },
        index=range(tree.nnodes),
    )
    if tips_only:
        frame = frame.iloc[: tree.ntips].copy()
    frame.attrs.update(
        model=model,
        qmatrix=qmatrix,
        root_prior=prior,
        state_labels=orders,
        compound_states=tuple(
            (a, b) for a in orders[names[0]] for b in orders[names[1]]
        ),
        simulation_params=np.where(np.eye(4, dtype=bool), 0.0, qmatrix),
    )
    if inplace:
        for column in frame:
            tree.set_node_data(column, frame[column], default=np.nan, inplace=True)
    return frame

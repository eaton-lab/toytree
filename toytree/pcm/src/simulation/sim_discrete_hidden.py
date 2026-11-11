"""Simulate observed characters and their unobserved CTMC rate regimes."""

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import validate_tree
from toytree.pcm.src._shared.validation import (
    get_rng,
    validate_bool,
    validate_feature_name,
)
from toytree.pcm.src.discrete._ctmc_fit import (
    resolve_root,
    root_specification,
    simulate_states,
)
from toytree.pcm.src.discrete.fit_discrete_hidden_ctmc import (
    _components,
    _dimensions,
    _labels,
    _simulation_q,
)
from toytree.utils import ToytreeError

__all__ = ["simulate_discrete_hidden_trait"]


@add_subpackage_method(PhyloCompAPI)
def simulate_discrete_hidden_trait(
    tree,
    nstates,
    model="ER",
    params=None,
    *,
    nhidden=2,
    hidden_model="SYM",
    root_prior=None,
    state_labels=None,
    hidden_names=None,
    name="X",
    tips_only=False,
    inplace=False,
    seed=None,
):
    """Simulate observed character and hidden regime states at tree nodes.

    Parameters
    ----------
    tree : ToyTree
        Supplied tree with finite nonnegative branch durations. Zero branches
        preserve both states. No ultrametricity or root normalization is required.
    nstates : int
        At least two observed character states, including unobserved categories.
    model : {"ER", "SYM", "ARD"}, default="ER"
        Equality constraints within each regime's observed-character rates.
    params : dict
        Required ``observed_rates`` array of shape (nhidden, nstates, nstates)
        and ``hidden_rates`` array of shape (nhidden, nhidden). Entries are
        direct finite nonnegative rates per branch-time unit. Diagonals are
        ignored; constraints must match model/hidden_model. Hidden transition
        rates are shared across observed states. No generating rates are
        randomly invented. ``fit.simulation_params`` supplies this format.
    nhidden : int, default=2
        Positive number of hidden regimes.
    hidden_model : {"ER", "SYM", "ARD"}, default="SYM"
        Equality constraints on hidden switching rates. Simultaneous observed
        and hidden changes have rate zero.
    root_prior : array-like, "stationary", or None
        Joint probabilities in observed-major compound order. None is uniform;
        "stationary" requires a unique distribution. A one-hot vector fixes
        both root states. The prior affects root sampling, not Q.
    state_labels, hidden_names : sequence or None
        Ordered unique homogeneous string/integer labels. Defaults are observed
        integers 0..nstates-1 and hidden H1..Hn. Metadata retains both orders.
    name : str, default="X"
        Observed output feature; the hidden feature is ``{name}_hidden``.
        Core node attribute names are reserved and rejected.
    tips_only : bool, default=False
        Return/store tips only when True; otherwise retain all simulated nodes.
    inplace : bool, default=False
        Also store both returned columns as node features.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Existing simulation RNG contract. A Generator advances in place;
        integers/SeedSequences initialize a fresh stream.

    Returns
    -------
    pandas.DataFrame
        Observed and hidden columns indexed by node idx. Metadata stores Q,
        joint root prior, component matrices and complete label orders. Use
        only the observed column as fitter input: hidden states are simulation
        truth. Each column also carries its own categorical label order in
        feature metadata, including when stored on the tree. This simulates
        node values, not event times or full branch paths.

    Raises
    ------
    ToytreeError
        For invalid trees, rates, dimensions, labels, output or RNG controls,
        or an undefined requested stationary root prior.
    """
    tree = validate_tree(tree)
    nstates, nhidden, model, hidden_model = _dimensions(
        nstates, nhidden, model, hidden_model
    )
    name = validate_feature_name(name)
    if name in {"name", "idx", "dist", "height", "up", "children", "support"}:
        raise ToytreeError("name collides with a core node attribute.")
    tips_only, inplace = (
        validate_bool(tips_only, "tips_only"),
        validate_bool(inplace, "inplace"),
    )
    labels, hidden = (
        _labels(state_labels, nstates, ""),
        _labels(hidden_names, nhidden, "H"),
    )
    qmatrix = _simulation_q(params, nstates, nhidden, model, hidden_model)
    prior = resolve_root(qmatrix, root_specification(root_prior, nstates * nhidden))
    states = simulate_states(tree, qmatrix, prior, get_rng(seed))
    frame = pd.DataFrame(
        {
            name: np.asarray(labels)[states // nhidden],
            f"{name}_hidden": np.asarray(hidden)[states % nhidden],
        },
        index=range(tree.nnodes),
    )
    if tips_only:
        frame = frame.iloc[: tree.ntips].copy()
    frame.attrs.update(
        qmatrix=qmatrix,
        root_prior=prior,
        state_labels=labels,
        hidden_names=hidden,
        compound_states=tuple((s, h) for s in labels for h in hidden),
        simulation_params=_components(qmatrix, nstates, nhidden),
    )
    frame.attrs["feature_metadata"] = {
        name: {"state_labels": labels, "type": "categorical"},
        f"{name}_hidden": {"state_labels": hidden, "type": "categorical"},
    }
    if inplace:
        for column in frame:
            tree.set_node_data(
                column,
                frame[column],
                default=np.nan,
                inplace=True,
                metadata=frame.attrs["feature_metadata"][column],
            )
    return frame

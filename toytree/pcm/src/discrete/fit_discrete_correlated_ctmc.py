"""Pagel-style correlated evolution of two observed binary characters."""

import warnings
from collections.abc import Mapping
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.pcm.src._shared._inference_utils import align_series, validate_tree
from toytree.pcm.src._shared.aic_table import PCMModelResult
from toytree.pcm.src._shared.validation import validate_bool, validate_feature_name
from toytree.pcm.src.discrete._ctmc_fit import (
    RateConstraints,
    fit_rates,
    normalize_observed_states,
    observation_fingerprint,
    root_specification,
)
from toytree.pcm.src.discrete._ctmc_pruning import CTMCPruning
from toytree.pcm.src.discrete.fit_discrete_hidden_ctmc import _labels
from toytree.utils import ToytreeError

__all__ = [
    "PCMDiscreteCorrelatedCTMCFitResult",
    "fit_discrete_correlated_ctmc",
    "infer_ancestral_states_discrete_correlated_ctmc",
]


def _correlated_model(model):
    """Validate the binary independent/dependent rate structure."""
    if not isinstance(model, str) or model.lower() not in {"independent", "dependent"}:
        raise ToytreeError("model must be independent or dependent.")
    return model.lower()


def _trait_names(names):
    """Validate two distinct named trait components without concatenating states."""
    if isinstance(names, str):
        raise ToytreeError("Supply two distinct trait names, not one string.")
    try:
        names = tuple(names)
    except TypeError as exc:
        raise ToytreeError("Supply two distinct trait names.") from exc
    if len(names) != 2:
        raise ToytreeError("Exactly two binary characters are supported.")
    names = tuple(validate_feature_name(n, parameter="trait name") for n in names)
    if names[0] == names[1]:
        raise ToytreeError("Trait names must be distinct.")
    return names


def _correlated_groups(model):
    """Build four or eight directional groups, excluding simultaneous changes."""
    groups = np.full((4, 4), -1, dtype=int)
    keys = {}
    states = [(a, b) for a in range(2) for b in range(2)]
    for i, origin in enumerate(states):
        for j, destination in enumerate(states):
            changed = [k for k in range(2) if origin[k] != destination[k]]
            if len(changed) != 1:
                continue
            k = changed[0]
            key = (k, origin[k], destination[k])
            if model == "dependent":
                key += (origin[1 - k],)
            groups[i, j] = keys.setdefault(key, len(keys))
    return groups


def _state_orders(names, state_labels, frame=None):
    """Preserve an explicit binary order or infer complete observed categories."""
    if state_labels is not None and (
        not isinstance(state_labels, Mapping) or set(state_labels) != set(names)
    ):
        raise ToytreeError(
            "state_labels must map each trait name to two ordered labels."
        )
    result = {}
    for name in names:
        supplied = None if state_labels is None else state_labels[name]
        if frame is not None:
            observed = normalize_observed_states(frame[name].dropna().tolist())
            if observed:
                unique = pd.unique(np.asarray(observed, dtype=object)).tolist()
                _labels(unique, len(unique), "")
            if supplied is None:
                unique = sorted(set(observed))
                if len(unique) > 2:
                    raise ToytreeError(
                        f"Character {name!r} has more than two observed states; "
                        "only binary characters are supported."
                    )
                if len(unique) < 2:
                    raise ToytreeError(
                        f"Provide both state_labels for {name!r} "
                        "when states are absent."
                    )
                supplied = unique
        result[name] = _labels(supplied, 2, "")
    return result


def _paired_observations(tree, data, state_labels, *, warn_internal=True):
    """Align each observed component and construct compatible compound masks."""
    if isinstance(data, pd.DataFrame):
        if not data.columns.is_unique:
            raise ToytreeError("Trait columns must be unique.")
        names = _trait_names(data.columns)
        if state_labels is None:
            state_labels = data.attrs.get("state_labels")
        frame = pd.DataFrame({name: align_series(tree, data[name]) for name in names})
    elif isinstance(data, (list, tuple)):
        names = _trait_names(data)
        frame = pd.DataFrame({name: align_series(tree, name) for name in names})
    else:
        raise ToytreeError("data must be a two-column DataFrame or two feature names.")
    orders = _state_orders(names, state_labels, frame)
    allowed = np.ones((tree.nnodes, 2, 2), dtype=bool)
    for k, name in enumerate(names):
        for idx, value in frame[name].items():
            if pd.isna(value):
                continue
            if value not in orders[name]:
                raise ToytreeError(
                    f"Observed {name} state {value!r} is absent from state_labels."
                )
            rejected = 1 - orders[name].index(value)
            if k == 0:
                allowed[idx, rejected, :] = False
            else:
                allowed[idx, :, rejected] = False
    if warn_internal and frame.iloc[tree.ntips :].notna().any().any():
        warnings.warn(
            "Observed internal character components are fixed evidence.",
            UserWarning,
            stacklevel=3,
        )
    with np.errstate(divide="ignore"):
        evidence = np.log(allowed.reshape(tree.nnodes, 4).astype(float))
    return frame, names, orders, evidence


def _simulation_q(params, model):
    """Validate a complete direct generating matrix against the rate structure."""
    try:
        rates = np.array(params, dtype=float, copy=True)
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "params must be a complete numeric 4-by-4 rate matrix."
        ) from exc
    if rates.shape != (4, 4):
        raise ToytreeError("params must be a complete numeric 4-by-4 rate matrix.")
    np.fill_diagonal(rates, 0)
    if not np.isfinite(rates).all() or (rates < 0).any():
        raise ToytreeError(
            "Generating off-diagonal rates must be finite and nonnegative."
        )
    return RateConstraints(_correlated_groups(model), rates).qmatrix([])


def _rate_table(qmatrix, names, states):
    """Describe each permitted conditional transition in original trait labels."""
    records = []
    for i, origin in enumerate(states):
        for j, destination in enumerate(states):
            changed = [k for k in range(2) if origin[k] != destination[k]]
            if len(changed) == 1:
                k = changed[0]
                records.append(
                    dict(
                        character=names[k],
                        from_state=origin[k],
                        to_state=destination[k],
                        conditioning_character=names[1 - k],
                        conditioning_state=origin[1 - k],
                        rate=qmatrix[i, j],
                    )
                )
    return pd.DataFrame(records)


@dataclass(repr=False)
class PCMDiscreteCorrelatedCTMCFitResult(PCMModelResult):
    """Joint binary CTMC parameters, label orders and optimizer diagnostics.

    ``model`` is independent (four directional rates) or dependent (eight).
    Fixed equality groups reduce ``nparams``. ``trait_names`` fixes component
    order; ``state_labels`` maps each name to its two ordered labels, and
    ``compound_states`` is their Cartesian product. ``qmatrix`` contains direct
    rates per original branch-time unit; ``parameter_table`` describes each
    conditional transition. ``simulation_params`` returns fresh off-diagonal Q.

    ``root_prior`` is the resolved joint prior, separate from Q's stationary
    frequencies. ``nobs`` counts nodes with at least one observed component,
    not individual character entries. ``nobserved_by_trait`` retains those
    individual counts. Inspect ``optimizer_starts``, convergence, boundaries
    and local optima. An impossible fixed fit has -inf log likelihood and
    converged=False. Reconstruction conditions on these estimates; no rate
    standard errors, causal interpretation or parameter integration is implied.
    """

    trait_names: tuple
    state_labels: dict
    compound_states: tuple
    qmatrix: np.ndarray
    parameter_table: pd.DataFrame
    root_prior: np.ndarray
    root_prior_specification: object
    fixed_rates: np.ndarray
    bounds_rates: tuple
    nobs: int
    nobserved_by_trait: dict
    converged: bool
    optimizer_message: str
    optimizer_nit: int
    optimizer_nfev: int
    boundary: bool
    optimizer_starts: pd.DataFrame
    data_fingerprint: str = field(repr=False)

    @property
    def simulation_params(self):
        """Return fresh direct off-diagonal rates for the paired generator."""
        rates = self.qmatrix.copy()
        np.fill_diagonal(rates, 0)
        return rates

    def __repr__(self):
        """Summarize model fit without concealing inspectable diagnostics."""
        return (
            f"PCMDiscreteCorrelatedCTMCFitResult(model={self.model!r}, "
            f"log_likelihood={self.log_likelihood:.6g}, nparams={self.nparams}, "
            f"converged={self.converged}, boundary={self.boundary})"
        )


@add_subpackage_method(PhyloCompAPI)
def fit_discrete_correlated_ctmc(
    tree,
    data,
    model="dependent",
    *,
    state_labels=None,
    fixed_rates=None,
    root_prior=None,
    nstarts=10,
    max_iter=1000,
    bounds_rates=None,
    seed=None,
):
    """Fit independent or dependent evolution of two binary characters.

    Only one character changes in an instantaneous event. The independent
    model has forward/reverse rates for each character; the dependent model
    allows each direction to depend on the other character's current state.
    Dependence is a transition-rate association, not evidence of causality.

    Parameters
    ----------
    tree : ToyTree
        Finite nonnegative branch durations in original time units. Zero
        branches preserve both states. No root-height normalization is applied.
    data : pandas.DataFrame or pair of str
        Two named character columns or two tree feature names, in component
        order. Rows align by exact node identity; duplicate/ambiguous identities
        raise. Missing components are marginalized independently: one observed
        component leaves two compatible joint states. Nonmissing internal
        components are fixed evidence and trigger a warning.
    model : {'independent', 'dependent'}, default='dependent'
        Four or eight directional rates before fixed equality constraints.
        Other numbers of characters or states are not supported in v1.
    state_labels : mapping or None
        Each trait name maps to two unique ordered integer or string labels.
        Each component uses a homogeneous label type. Otherwise use simulator
        DataFrame metadata or infer sorted complete observed categories. Explicit
        orders are required when any modeled category is absent. Compound order
        is the Cartesian product in data-column order, never concatenated text.
    fixed_rates : 4-by-4 array or None
        Direct nonnegative fixed rates, with NaN for free entries. Diagonals are
        ignored. An entered rate fixes its equality group; conflicting tied
        entries raise. Forbidden simultaneous changes must be zero or NaN.
        Exact fixed zeros remain zero and do not count as estimated parameters.
    root_prior : array-like, 'stationary', or None
        Joint probabilities in compound order, summing to one. None is uniform.
        'stationary' requires a unique stationary distribution. An independent
        transition process factors into two likelihoods only with a product
        root prior; a correlated joint prior can itself associate the traits.
    nstarts : int, default=10
        Positive number of optimizer starts. First three are deterministic;
        additional starts use the random source. All candidates are retained.
    max_iter : int, default=1000
        Positive optimizer iteration limit per start.
    bounds_rates : pair or None
        Positive finite bounds on free direct rates in inverse time units.
        None uses [exp(-20), exp(10)] divided by mean positive branch duration,
        with that range retained for fixed-rate evaluation on an all-zero tree.
        Estimating rates requires positive branch duration. Free log rates cannot
        attain zero; use fixed_rates when exact zero is the hypothesis.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Simulation RNG contract. A Generator advances for random starts;
        integers and SeedSequences initialize fresh streams.

    Returns
    -------
    PCMDiscreteCorrelatedCTMCFitResult
        Joint Q, interpretable rate table, label orders, effective constraints,
        resolved prior, observed-node count and optimizer diagnostics. Highest
        finite likelihood is retained even if unconverged. Such failed fits
        receive no normalized AIC weight. Boundary and weak-identification
        diagnostics should precede interpreting rate contrasts.

    Raises
    ------
    ToytreeError
        For invalid labels, evidence, branches, controls, rate constraints or
        a nonunique requested stationary prior. Impossible evidence remains
        impossible; pruning never clips it to a positive likelihood.
    """
    tree, model = validate_tree(tree), _correlated_model(model)
    frame, names, orders, evidence = _paired_observations(tree, data, state_labels)
    constraints = RateConstraints(_correlated_groups(model), fixed_rates)
    if constraints.nparams and not any(n.dist > 0 for n in tree[:-1]):
        raise ToytreeError(
            "Positive branch duration is required to estimate transition rates; "
            "use fixed_rates to evaluate an all-zero tree."
        )
    root = root_specification(root_prior, 4)
    fit = fit_rates(
        CTMCPruning(tree, evidence),
        constraints,
        root,
        nstarts,
        max_iter,
        bounds_rates,
        seed,
    )
    states = tuple((a, b) for a in orders[names[0]] for b in orders[names[1]])
    return PCMDiscreteCorrelatedCTMCFitResult(
        model=model,
        log_likelihood=fit.log_likelihood,
        nparams=constraints.nparams,
        trait_names=names,
        state_labels=orders,
        compound_states=states,
        qmatrix=fit.qmatrix,
        parameter_table=_rate_table(fit.qmatrix, names, states),
        root_prior=fit.root_prior,
        root_prior_specification=root,
        fixed_rates=constraints.fixed_rates,
        bounds_rates=fit.bounds_rates,
        nobs=int(frame.notna().any(axis=1).sum()),
        nobserved_by_trait={name: int(frame[name].notna().sum()) for name in names},
        converged=fit.converged,
        optimizer_message=fit.message,
        optimizer_nit=fit.nit,
        optimizer_nfev=fit.nfev,
        boundary=fit.boundary,
        optimizer_starts=pd.DataFrame(fit.starts),
        data_fingerprint=observation_fingerprint(tree, evidence, [names, orders]),
    )


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_discrete_correlated_ctmc(
    tree,
    data,
    model="dependent",
    *,
    state_labels=None,
    fixed_rates=None,
    root_prior=None,
    nstarts=10,
    max_iter=1000,
    bounds_rates=None,
    seed=None,
    model_fit=None,
    inplace=False,
):
    """Infer joint and component ancestral probabilities for paired binary traits.

    Parameters
    ----------
    tree, data, model :
        As in fit_discrete_correlated_ctmc: original finite nonnegative branch
        durations, two identity-aligned trait columns or feature names, and
        independent/dependent directional rates. Missing components are
        marginalized separately; observed internal components are fixed evidence.
    state_labels, fixed_rates, root_prior : optional
        Fitter label orders, direct 4-by-4 fixed constraints, and uniform-by-
        default joint root prior. Rates use inverse branch-time units. Match
        root priors before comparing independent and dependent reconstructions.
    nstarts, max_iter, bounds_rates, seed : optional
        Fitter restart, iteration, direct-rate bounds and simulation-RNG controls.
        Ignored when model_fit is supplied; see the fitter's full definitions.
    model_fit : PCMDiscreteCorrelatedCTMCFitResult or None
        Reuse without refitting on the identical tree and aligned evidence,
        including component order. Default model options defer to the stored
        fit; explicit nondefault conflicts in model, labels, prior or fixed
        rates raise. Rate and root-prior estimation uncertainty is not integrated.
    inplace : bool, default=False
        Also store the per-character reconstruction columns as node features.
        Joint probabilities remain in the returned separate labeled table.

    Returns
    -------
    dict
        model_fit, node-indexed data with each {trait}_anc (marginal mode) and
        {trait}_anc_posterior (two probabilities), and joint_posterior, a node-
        indexed four-column DataFrame with a trait-named column MultiIndex in
        compound order. Component marginals sum over the other character.
        Their separate modal states need not equal the joint modal combination.
        Probabilities condition on fitted rates, root convention and supplied
        evidence, excluding parameter, tree and model uncertainty.

    Raises
    ------
    ToytreeError
        Invalid or mismatched inputs, or zero posterior mass. A finite
        unconverged fit returns probabilities with a diagnostic warning.
    """
    tree, model = validate_tree(tree), _correlated_model(model)
    inplace = validate_bool(inplace, "inplace")
    reused = model_fit is not None
    if model_fit is None:
        model_fit = fit_discrete_correlated_ctmc(
            tree,
            data,
            model,
            state_labels=state_labels,
            fixed_rates=fixed_rates,
            root_prior=root_prior,
            nstarts=nstarts,
            max_iter=max_iter,
            bounds_rates=bounds_rates,
            seed=seed,
        )
    elif not isinstance(model_fit, PCMDiscreteCorrelatedCTMCFitResult):
        raise ToytreeError("model_fit must be a PCMDiscreteCorrelatedCTMCFitResult.")
    else:
        if model != "dependent" and model != model_fit.model:
            raise ToytreeError("model_fit conflicts with model.")
        if state_labels is not None:
            entered = _state_orders(model_fit.trait_names, state_labels)
            if entered != model_fit.state_labels:
                raise ToytreeError("model_fit conflicts with state_labels.")
        if root_prior is not None:
            entered = root_specification(root_prior, 4)
            expected = model_fit.root_prior_specification
            same = (
                isinstance(entered, str)
                and isinstance(expected, str)
                and entered == expected
                if isinstance(entered, str) or isinstance(expected, str)
                else np.array_equal(entered, expected)
            )
            if not same:
                raise ToytreeError("model_fit conflicts with root_prior.")
        if fixed_rates is not None:
            entered = RateConstraints(
                _correlated_groups(model_fit.model), fixed_rates
            ).fixed_rates
            if not np.array_equal(entered, model_fit.fixed_rates, equal_nan=True):
                raise ToytreeError("model_fit conflicts with fixed_rates.")
    _, names, orders, evidence = _paired_observations(
        tree,
        data,
        model_fit.state_labels,
        warn_internal=reused,
    )
    if (
        observation_fingerprint(tree, evidence, [names, orders])
        != model_fit.data_fingerprint
    ):
        raise ToytreeError(
            "model_fit tree or aligned paired observations do not match."
        )
    joint = CTMCPruning(tree, evidence).posteriors(
        model_fit.qmatrix, model_fit.root_prior
    )
    if not model_fit.converged:
        warnings.warn(
            "Correlated CTMC fit did not converge; inspect model_fit diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    cube = joint.reshape(tree.nnodes, 2, 2)
    frame = pd.DataFrame(index=range(tree.nnodes))
    for name, probabilities in zip(names, [cube.sum(axis=2), cube.sum(axis=1)]):
        frame[f"{name}_anc"] = np.asarray(orders[name], dtype=object)[
            probabilities.argmax(axis=1)
        ]
        frame[f"{name}_anc_posterior"] = list(map(tuple, probabilities))
    joint_frame = pd.DataFrame(
        joint,
        index=frame.index,
        columns=pd.MultiIndex.from_tuples(model_fit.compound_states, names=names),
    )
    frame.attrs.update(state_labels=orders, compound_states=model_fit.compound_states)
    if inplace:
        for column in frame:
            tree.set_node_data(column, frame[column], inplace=True)
    return dict(model_fit=model_fit, data=frame, joint_posterior=joint_frame)

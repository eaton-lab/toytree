"""Hidden-rate character evolution using a compound observed/hidden CTMC.

Observed states change within each regime; hidden regimes change without
changing the observed state. Both are continuous-time processes on the tree.
"""

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from toytree.core.apis import PhyloCompAPI, add_subpackage_method
from toytree.data._src.metadata import metadata_from_data
from toytree.pcm.src._shared._inference_utils import align_series, validate_tree
from toytree.pcm.src._shared.aic_table import PCMModelResult
from toytree.pcm.src._shared.validation import (
    validate_bool,
    validate_feature_name,
    validate_positive_int,
    validate_state_labels,
)
from toytree.pcm.src.discrete._ctmc_fit import (
    RateConstraints,
    fit_rates,
    model_name,
    observation_fingerprint,
    pair_key,
    root_specification,
)
from toytree.pcm.src.discrete._ctmc_pruning import CTMCPruning
from toytree.pcm.src.discrete._ctmc_state_labels import resolve_state_labels
from toytree.utils import ToytreeError

__all__ = [
    "PCMDiscreteHiddenCTMCFitResult",
    "fit_discrete_hidden_ctmc",
    "infer_ancestral_states_discrete_hidden_ctmc",
]


def _hidden_groups(nstates, nhidden, model, hidden_model):
    """Index independent rate groups in observed-major compound state order."""
    groups = np.full((nstates * nhidden, nstates * nhidden), -1, dtype=int)
    keys = {}
    for i in range(nstates):
        for h in range(nhidden):
            for j in range(nstates):
                for g in range(nhidden):
                    if i != j and h == g:
                        key = ("observed", h, *pair_key(i, j, model))
                    elif i == j and h != g:
                        key = ("hidden", *pair_key(h, g, hidden_model))
                    else:
                        continue
                    group = keys.setdefault(key, len(keys))
                    groups[i * nhidden + h, j * nhidden + g] = group
    return groups


def _dimensions(nstates, nhidden, model, hidden_model):
    """Validate dimensions before allocating compound matrices."""
    nstates = validate_positive_int(nstates, "nstates")
    nhidden = validate_positive_int(nhidden, "nhidden")
    if nstates < 2:
        raise ToytreeError("nstates must be at least 2.")
    return nstates, nhidden, model_name(model), model_name(hidden_model, "hidden_model")


def _labels(values, size, prefix):
    """Validate labels, with stable default hidden names or observed integers."""
    if values is None:
        values = (
            [f"{prefix}{i + 1}" for i in range(size)] if prefix else list(range(size))
        )
    try:
        return tuple(validate_state_labels(values, size))
    except (TypeError, ValueError) as exc:
        raise ToytreeError(
            "State labels must be unique homogeneous strings or integers."
        ) from exc


def _observations(tree, data, nstates, nhidden, state_labels, hidden_names):
    """Align observed characters and expand them into hidden-state masks."""
    source = tree.get_node_data(data) if isinstance(data, str) else data
    series = align_series(tree, source)
    # Resolve before alignment casts categoricals to object. Per-feature
    # metadata takes precedence over inherited simulator-wide attributes.
    if metadata_from_data(source) is not None:
        source = source.copy()
        source.attrs.pop("state_labels", None)
    labels = resolve_state_labels(source, nstates, state_labels, None, None)
    hidden = _labels(hidden_names, nhidden, "H")
    allowed = np.ones((tree.nnodes, nstates, nhidden), dtype=bool)
    for idx, value in series.items():
        if pd.isna(value):
            continue
        if value not in labels:
            raise ToytreeError(f"Observed state {value!r} is absent from state_labels.")
        allowed[idx] = False
        allowed[idx, labels.index(value), :] = True
    if series.iloc[tree.ntips :].notna().any():
        warnings.warn(
            "Observed internal states are fixed evidence; "
            "hidden regimes remain unknown.",
            UserWarning,
            stacklevel=3,
        )
    name = validate_feature_name(series.name if series.name is not None else "X")
    with np.errstate(divide="ignore"):
        evidence = np.log(allowed.reshape(tree.nnodes, -1).astype(float))
    return series, name, labels, hidden, evidence


def _components(qmatrix, nstates, nhidden):
    """Extract the direct observed and shared hidden rate matrices from Q."""
    observed = np.zeros((nhidden, nstates, nstates))
    hidden = np.zeros((nhidden, nhidden))
    for i in range(nstates):
        for j in range(nstates):
            if i != j:
                for h in range(nhidden):
                    observed[h, i, j] = qmatrix[i * nhidden + h, j * nhidden + h]
    for h in range(nhidden):
        for g in range(nhidden):
            if h != g:
                hidden[h, g] = qmatrix[h, g]
    return {"observed_rates": observed, "hidden_rates": hidden}


def _simulation_q(params, nstates, nhidden, model, hidden_model):
    """Validate the complete generating parameter specification and its ties."""
    if not isinstance(params, dict) or set(params) != {
        "observed_rates",
        "hidden_rates",
    }:
        raise ToytreeError(
            "params requires observed_rates and hidden_rates direct matrices."
        )
    try:
        observed = np.array(params["observed_rates"], dtype=float, copy=True)
        hidden = np.array(params["hidden_rates"], dtype=float, copy=True)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("params matrices must be numeric.") from exc
    if observed.shape != (nhidden, nstates, nstates) or hidden.shape != (
        nhidden,
        nhidden,
    ):
        raise ToytreeError(
            "params shapes must be (nhidden, nstates, nstates) and (nhidden, nhidden)."
        )
    for matrix in [*observed, hidden]:
        np.fill_diagonal(matrix, 0)
        if not np.isfinite(matrix).all() or (matrix < 0).any():
            raise ToytreeError(
                "Generating off-diagonal rates must be finite and nonnegative."
            )
    rates = np.zeros((nstates * nhidden, nstates * nhidden))
    for i in range(nstates):
        for h in range(nhidden):
            for j in range(nstates):
                if i != j:
                    rates[i * nhidden + h, j * nhidden + h] = observed[h, i, j]
            for g in range(nhidden):
                if h != g:
                    rates[i * nhidden + h, i * nhidden + g] = hidden[h, g]
    groups = _hidden_groups(nstates, nhidden, model, hidden_model)
    return RateConstraints(groups, rates).qmatrix([])


@dataclass(repr=False)
class PCMDiscreteHiddenCTMCFitResult(PCMModelResult):
    """Fitted hidden CTMC, direct rate parameters and optimizer diagnostics.

    ``model`` identifies the hidden dimension and within-component constraints;
    ``rate_model`` is ER/SYM/ARD. ``state_labels``, ``hidden_labels`` and
    ``compound_states`` specify every returned matrix/probability ordering.
    ``qmatrix`` and ``simulation_params`` use inverse branch-time units.
    ``root_prior`` is the resolved joint prior, separate from stationary
    frequencies. ``fixed_rates`` contains the effective equality constraints.

    ``log_likelihood`` is the observed-data likelihood integrating hidden
    states; it does not integrate estimated rate uncertainty. ``nparams``
    counts free equality groups and ``nobs`` counts observed nodes, including
    supplied internal states. ``converged``, ``optimizer_message``,
    ``optimizer_nit``, ``optimizer_nfev`` and ``boundary`` describe the selected
    solution. Returned optimizer parameters are validated and finite objectives
    re-evaluated at those rates. ``optimizer_starts`` retains every start,
    including failures.
    Convergence does not establish identifiability or calibrated ancestral
    probabilities. Hidden labels are retained, not sorted using simulated truth.
    ``data_fingerprint`` permits reconstruction reuse only on the same evidence.
    """

    nstates: int
    nhidden: int
    rate_model: str
    hidden_model: str
    state_labels: tuple
    hidden_labels: tuple
    compound_states: tuple
    qmatrix: np.ndarray
    root_prior: np.ndarray
    root_prior_specification: object
    fixed_rates: np.ndarray
    bounds_rates: tuple
    converged: bool
    optimizer_message: str
    optimizer_nit: int
    optimizer_nfev: int
    boundary: bool
    nobs: int
    optimizer_starts: pd.DataFrame
    data_fingerprint: str = field(repr=False)

    @property
    def simulation_params(self):
        """Return fresh direct matrices accepted by the paired simulator."""
        return _components(self.qmatrix, self.nstates, self.nhidden)

    def __repr__(self):
        """Summarize the fit while keeping matrices and all starts accessible."""
        return (
            f"PCMDiscreteHiddenCTMCFitResult(model={self.model!r}, "
            f"log_likelihood={self.log_likelihood:.6g}, nparams={self.nparams}, "
            f"converged={self.converged}, boundary={self.boundary})"
        )


@add_subpackage_method(PhyloCompAPI)
def fit_discrete_hidden_ctmc(
    tree,
    data,
    nstates,
    model="ER",
    *,
    nhidden=2,
    hidden_model="SYM",
    fixed_rates=None,
    root_prior=None,
    state_labels=None,
    hidden_names=None,
    nstarts=10,
    max_iter=1000,
    bounds_rates=None,
    seed=None,
):
    """Fit a character with unobserved CTMC rate regimes by maximum likelihood.

    Each hidden regime has its own ER/SYM/ARD observed-state rate matrix.
    Hidden transition rates are shared across observed states. Simultaneous
    observed/hidden changes are forbidden. The likelihood integrates hidden
    states by pruning a compound CTMC; it does not integrate rate uncertainty.

    Parameters
    ----------
    tree : ToyTree
        Supplied phylogeny with finite nonnegative branch durations. Zero
        branches allow no change. No root-height normalization is applied.
    data : str or pandas.Series
        Observed character feature or Series aligned by exact node name/index.
        Duplicate/ambiguous identities are errors. Missing states are
        marginalized; entered internal states are fixed observed evidence
        with unknown hidden regime and trigger a warning.
    nstates : int
        Number of observed character states, at least two, including absent ones.
    model : {"ER", "SYM", "ARD"}, default="ER"
        Within-regime rate constraint; each hidden regime has its own rates.
    nhidden : int, default=2
        Number of hidden regimes, at least one. One regime reduces to ordinary
        CTMC fitting when rate constraints and root priors are matched.
    hidden_model : {"ER", "SYM", "ARD"}, default="SYM"
        Constraint on regime switching, shared across observed character states.
    fixed_rates : numpy.ndarray or None
        Compound (nstates*nhidden)-square matrix of direct rates or NaN for free
        entries. Ordering is observed-major, then hidden. Diagonals are ignored.
        A fixed entry fixes its entire equality group; conflicting entries
        raise. Forbidden simultaneous changes must be zero or NaN. Fixed zeros
        remain exact and do not count as fitted parameters.
    root_prior : array-like, "stationary", or None
        Fixed compound-state probabilities summing to one. None means uniform
        joint probabilities, unlike the ordinary CTMC stationary default.
        "stationary" requires a unique distribution for each candidate Q.
    state_labels, hidden_names : sequence or None
        Unique homogeneous integer/string labels in matrix order. Observed
        order is taken from explicit state_labels, per-feature metadata,
        categorical categories, or simulator metadata before falling back
        to sorted observations. Declare categories absent from the data. Hidden labels default
        to H1, H2, ... and are retained without post-fit relabeling.
    nstarts : int, default=10
        Positive number of starts. The first three are deterministic and break
        rate symmetry; further starts use the supplied random stream.
    max_iter : int, default=1000
        Positive maximum optimizer iterations per start.
    bounds_rates : pair of float or None
        Positive ordered bounds on free direct rates, per branch-time unit.
        None uses [exp(-20), exp(10)] / mean(positive branch duration), or that
        range itself on an all-zero tree. Log-space optimization never reaches
        exact free zero rates; use fixed constraints to test those boundaries.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Restart random source, following simulator semantics. A supplied
        Generator advances in place; integer/SeedSequence inputs create one.

    Returns
    -------
    PCMDiscreteHiddenCTMCFitResult
        Compound Q, resolved prior, label order, independent parameter count,
        and all optimizer starts. The best objective is retained even when
        unconverged, so failed fits cannot acquire model weights. Inspect
        convergence, boundary fits and start disagreement before interpretation.
        Impossible fixed evidence has log_likelihood=-inf and converged=False.

    Raises
    ------
    ToytreeError
        For invalid inputs, incompatible rate constraints, or an undefined
        requested stationary root prior. Weak identifiability is not repaired
        by relabeling hidden regimes or clipping likelihoods.
    """
    tree = validate_tree(tree)
    nstates, nhidden, model, hidden_model = _dimensions(
        nstates, nhidden, model, hidden_model
    )
    series, _, labels, hidden, evidence = _observations(
        tree, data, nstates, nhidden, state_labels, hidden_names
    )
    constraints = RateConstraints(
        _hidden_groups(nstates, nhidden, model, hidden_model), fixed_rates
    )
    root = root_specification(root_prior, nstates * nhidden)
    fit = fit_rates(
        CTMCPruning(tree, evidence),
        constraints,
        root,
        nstarts,
        max_iter,
        bounds_rates,
        seed,
    )
    return PCMDiscreteHiddenCTMCFitResult(
        model=f"HRM{nhidden}-{model}/{hidden_model}",
        log_likelihood=fit.log_likelihood,
        nparams=constraints.nparams,
        nstates=nstates,
        nhidden=nhidden,
        rate_model=model,
        hidden_model=hidden_model,
        state_labels=labels,
        hidden_labels=hidden,
        compound_states=tuple((s, h) for s in labels for h in hidden),
        qmatrix=fit.qmatrix,
        root_prior=fit.root_prior,
        root_prior_specification=root,
        fixed_rates=constraints.fixed_rates,
        bounds_rates=fit.bounds_rates,
        converged=fit.converged,
        optimizer_message=fit.message,
        optimizer_nit=fit.nit,
        optimizer_nfev=fit.nfev,
        boundary=fit.boundary,
        nobs=int(series.notna().sum()),
        optimizer_starts=pd.DataFrame(fit.starts),
        data_fingerprint=observation_fingerprint(tree, evidence, [labels, hidden]),
    )


@add_subpackage_method(PhyloCompAPI)
def infer_ancestral_states_discrete_hidden_ctmc(
    tree,
    data,
    nstates,
    model="ER",
    *,
    nhidden=2,
    hidden_model="SYM",
    fixed_rates=None,
    root_prior=None,
    state_labels=None,
    hidden_names=None,
    nstarts=10,
    max_iter=1000,
    bounds_rates=None,
    seed=None,
    model_fit=None,
    inplace=False,
):
    """Infer observed-character and hidden-regime marginal node probabilities.

    Parameters
    ----------
    tree, data, nstates, model, nhidden, hidden_model :
        As in ``fit_discrete_hidden_ctmc``: a tree with finite nonnegative
        durations, one categorical feature or identity-indexed Series, observed
        state count and within-observed/hidden rate constraints. Missing
        observations are integrated out; internal observations are fixed.
    fixed_rates, root_prior, state_labels, hidden_names : optional
        The same compound direct-rate constraints, uniform-by-default joint
        root prior and explicit label orders as the fitter. Q rates have inverse
        branch-time units. Posterior tuples follow these orders.
    nstarts, max_iter, bounds_rates, seed : optional
        Fitting controls as in ``fit_discrete_hidden_ctmc``, used when fitting
        is needed. Check its docstring for bounds, restarts and RNG semantics.
    model_fit : PCMDiscreteHiddenCTMCFitResult or None
        Reuse a fit without optimization. The tree and aligned evidence must
        match its fingerprint. Its labels/configuration override default-valued
        fitting arguments; conflicting nondefault model arguments, explicit
        priors, labels or fixed rates raise. Optimizer controls are ignored on
        this reuse path. No hidden truth is required as input.
    inplace : bool, default=False
        Store returned reconstruction columns on the tree in addition to
        returning them. This never overwrites the input observed trait.

    Returns
    -------
    dict
        ``model_fit`` and node-indexed ``data`` with ``{name}_anc`` (most
        probable observed state), ``{name}_anc_posterior``,
        ``{name}_hidden_posterior`` and ``{name}_joint_posterior``. The joint
        tuple follows observed-major compound order. Observed and hidden
        marginals sum over the other component. Even known observed tips can
        have uncertain hidden states. All probabilities condition on fitted
        rates/root convention and exclude parameter and tree uncertainty.
        Per-feature metadata preserves observed and hidden label orders.
        Joint probability metadata uses integer compound indices alongside
        the corresponding pairs under ``notes["compound_states"]``, as
        JSON-compatible lists in observed-major order. The fitted result and
        DataFrame-level ``compound_states`` retain their tuple representation.

    Raises
    ------
    ToytreeError
        For invalid/mismatched inputs or zero posterior mass. A finite but
        unconverged fit returns inspectable probabilities with a warning;
        optimizer convergence does not establish their statistical accuracy.
    """
    tree = validate_tree(tree)
    inplace = validate_bool(inplace, "inplace")
    nstates, nhidden, model, hidden_model = _dimensions(
        nstates, nhidden, model, hidden_model
    )
    if model_fit is None:
        model_fit = fit_discrete_hidden_ctmc(
            tree,
            data,
            nstates,
            model,
            nhidden=nhidden,
            hidden_model=hidden_model,
            fixed_rates=fixed_rates,
            root_prior=root_prior,
            state_labels=state_labels,
            hidden_names=hidden_names,
            nstarts=nstarts,
            max_iter=max_iter,
            bounds_rates=bounds_rates,
            seed=seed,
        )
    elif not isinstance(model_fit, PCMDiscreteHiddenCTMCFitResult):
        raise ToytreeError("model_fit must be a PCMDiscreteHiddenCTMCFitResult.")
    else:
        if (
            nstates != model_fit.nstates
            or (nhidden != 2 and nhidden != model_fit.nhidden)
            or (model != "ER" and model != model_fit.rate_model)
            or (hidden_model != "SYM" and hidden_model != model_fit.hidden_model)
        ):
            raise ToytreeError(
                "model_fit conflicts with the requested model configuration."
            )
        for entered, expected in [
            (state_labels, model_fit.state_labels),
            (hidden_names, model_fit.hidden_labels),
        ]:
            if entered is not None and tuple(entered) != expected:
                raise ToytreeError(
                    "model_fit conflicts with the requested state labels."
                )
        if root_prior is not None:
            root = root_specification(root_prior, model_fit.nstates * model_fit.nhidden)
            expected = model_fit.root_prior_specification
            if isinstance(root, str) or isinstance(expected, str):
                same = (
                    isinstance(root, str)
                    and isinstance(expected, str)
                    and root == expected
                )
            else:
                same = np.array_equal(root, expected)
            if not same:
                raise ToytreeError("model_fit conflicts with root_prior.")
        if fixed_rates is not None:
            groups = _hidden_groups(
                nstates, model_fit.nhidden, model_fit.rate_model, model_fit.hidden_model
            )
            entered = RateConstraints(groups, fixed_rates).fixed_rates
            if not np.array_equal(entered, model_fit.fixed_rates, equal_nan=True):
                raise ToytreeError("model_fit conflicts with fixed_rates.")
    _, name, labels, hidden, evidence = _observations(
        tree,
        data,
        model_fit.nstates,
        model_fit.nhidden,
        model_fit.state_labels,
        model_fit.hidden_labels,
    )
    if (
        observation_fingerprint(tree, evidence, [labels, hidden])
        != model_fit.data_fingerprint
    ):
        raise ToytreeError(
            "model_fit tree or aligned observations do not match this input."
        )
    joint = CTMCPruning(tree, evidence).posteriors(
        model_fit.qmatrix, model_fit.root_prior
    )
    if not model_fit.converged:
        warnings.warn(
            "Hidden CTMC fit did not converge; inspect model_fit diagnostics.",
            UserWarning,
            stacklevel=2,
        )
    cube = joint.reshape(tree.nnodes, model_fit.nstates, model_fit.nhidden)
    observed_p, hidden_p = cube.sum(axis=2), cube.sum(axis=1)
    frame = pd.DataFrame(
        {
            f"{name}_anc": np.asarray(labels, dtype=object)[observed_p.argmax(axis=1)],
            f"{name}_anc_posterior": list(map(tuple, observed_p)),
            f"{name}_hidden_posterior": list(map(tuple, hidden_p)),
            f"{name}_joint_posterior": list(map(tuple, joint)),
        },
        index=range(tree.nnodes),
    )
    frame.attrs.update(
        state_labels=labels,
        hidden_names=hidden,
        compound_states=model_fit.compound_states,
    )
    frame.attrs["feature_metadata"] = {
        f"{name}_anc": {"state_labels": labels, "type": "categorical"},
        f"{name}_anc_posterior": {
            "state_labels": labels,
            "type": "probabilities",
        },
        f"{name}_hidden_posterior": {
            "state_labels": hidden,
            "type": "probabilities",
        },
        f"{name}_joint_posterior": {
            "state_labels": tuple(range(model_fit.nstates * model_fit.nhidden)),
            "notes": {
                "compound_states": [list(pair) for pair in model_fit.compound_states],
            },
            "type": "probabilities",
        },
    }
    if inplace:
        for column in frame:
            tree.set_node_data(
                column,
                frame[column],
                inplace=True,
                metadata=frame.attrs["feature_metadata"][column],
            )
    return {"model_fit": model_fit, "data": frame}

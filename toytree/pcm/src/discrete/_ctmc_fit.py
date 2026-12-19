"""Shared constrained direct-rate fitting for compound-state CTMC models."""

import hashlib
import json
from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize

from toytree.pcm.src._shared._inference_utils import validate_bounds
from toytree.pcm.src._shared.validation import get_rng, validate_positive_int
from toytree.pcm.src.discrete._ctmc_pruning import transition_matrix
from toytree.pcm.src.discrete.markov_model import get_stationary_frequencies
from toytree.utils import ToytreeError


def normalize_observed_states(values):
    """Undo Pandas float promotion of integer categories with missing values.

    Only exact finite integer-valued observations are normalized. Explicit
    state_labels stay strict, and Booleans/fractional labels remain invalid.
    """
    return [
        int(value)
        if isinstance(value, (float, np.floating))
        and np.isfinite(value)
        and float(value).is_integer()
        else value
        for value in values
    ]


def model_name(value, parameter="model"):
    """Validate the conventional within-component rate constraint."""
    if not isinstance(value, str) or value.upper() not in {"ER", "SYM", "ARD"}:
        raise ToytreeError(f"{parameter} must be ER, SYM, or ARD.")
    return value.upper()


def pair_key(i, j, model):
    """Return the equality-group key for a permitted component transition."""
    if model == "ER":
        return (0,)
    if model == "SYM":
        return tuple(sorted((i, j)))
    return (i, j)


class RateConstraints:
    """Map tied off-diagonal rates and exact fixed values to a direct Q."""

    def __init__(self, groups, fixed_rates=None):
        self.groups = np.asarray(groups, dtype=int)
        self.nstates = self.groups.shape[0]
        shape = (self.nstates, self.nstates)
        try:
            fixed = (
                np.full(shape, np.nan)
                if fixed_rates is None
                else np.array(fixed_rates, dtype=float, copy=True)
            )
        except (ValueError, TypeError) as exc:
            raise ToytreeError(
                "fixed_rates must contain numeric values or NaN."
            ) from exc
        if fixed.shape != shape:
            raise ToytreeError(
                f"fixed_rates must have shape {shape} in compound order."
            )
        np.fill_diagonal(fixed, 0)
        entered = fixed[~np.isnan(fixed)]
        if not np.isfinite(entered).all() or (entered < 0).any():
            raise ToytreeError("fixed_rates must be finite nonnegative rates or NaN.")
        forbidden = self.groups < 0
        if np.any(np.nan_to_num(fixed[forbidden], nan=0) != 0):
            raise ToytreeError("Simultaneous component changes must have rate zero.")
        fixed[forbidden] = 0
        self.template = np.zeros(shape)
        self.free_groups = []
        for group in sorted(set(self.groups[~forbidden])):
            locations = self.groups == group
            values = fixed[locations]
            values = values[~np.isnan(values)]
            if values.size:
                # A known entry fixes its entire equality group; other entered
                # entries must agree, including exact zeros at any rate scale.
                if not np.allclose(values, values[0], rtol=1e-10, atol=0):
                    raise ToytreeError(
                        "Fixed rates conflict within a shared rate group."
                    )
                fixed[locations] = values[0]
                self.template[locations] = values[0]
            else:
                self.free_groups.append(group)
        self.fixed_rates = fixed
        self.nparams = len(self.free_groups)

    def qmatrix(self, log_rates):
        """Build Q from independent log rates, preserving structural zeros."""
        rates = self.template.copy()
        for group, value in zip(self.free_groups, np.exp(log_rates)):
            rates[self.groups == group] = value
        np.fill_diagonal(rates, -rates.sum(axis=1))
        if not np.isfinite(rates).all():
            raise ToytreeError("Rates overflow Q; rescale rates and branch-time units.")
        return rates


def root_specification(root_prior, nstates):
    """Resolve uniform/fixed priors now, leaving stationary resolution to Q."""
    if root_prior is None:
        return np.full(nstates, 1.0 / nstates)
    if isinstance(root_prior, str):
        if root_prior == "stationary":
            return root_prior
        raise ToytreeError("root_prior string must be 'stationary'.")
    try:
        prior = np.array(root_prior, dtype=float, copy=True)
    except (TypeError, ValueError) as exc:
        raise ToytreeError("root_prior must be a probability vector.") from exc
    if (
        prior.shape != (nstates,)
        or not np.isfinite(prior).all()
        or (prior < 0).any()
        or not np.isclose(prior.sum(), 1, rtol=1e-10, atol=1e-12)
    ):
        raise ToytreeError(
            f"root_prior must contain {nstates} probabilities summing to 1."
        )
    return prior / prior.sum()


def resolve_root(qmatrix, specification):
    """Resolve a requested stationary prior only if uniquely defined."""
    if isinstance(specification, str):
        prior = get_stationary_frequencies(qmatrix)
        if prior is None:
            raise ToytreeError(
                "Q has no unique stationary root prior; supply a fixed root_prior."
            )
        return prior
    return specification.copy()


def observation_fingerprint(tree, log_evidence, labels):
    """Fingerprint the actual aligned evidence and tree, not input row order."""
    nodes = [
        (n.idx, n.up.idx if n.up else None, float(n.dist) if n.up else 0.0, str(n.name))
        for n in tree
    ]
    digest = hashlib.sha256(json.dumps([nodes, labels], ensure_ascii=True).encode())
    digest.update(np.asarray(log_evidence, dtype="<f8").tobytes())
    return digest.hexdigest()


@dataclass
class RateFit:
    """Internal optimizer result, with all starts retained for diagnostics."""

    qmatrix: np.ndarray
    root_prior: np.ndarray
    log_likelihood: float
    converged: bool
    message: str
    nit: int
    nfev: int
    boundary: bool
    bounds_rates: tuple
    starts: list


def select_rate_start(starts):
    """Select the best finite objective, or the first failure if none is finite."""
    return max(
        starts,
        key=lambda item: item["log_likelihood"]
        if np.isfinite(item["log_likelihood"])
        else -np.inf,
    )


def fit_rates(engine, constraints, root, nstarts, max_iter, bounds_rates, seed):
    """Optimize direct rates in log space, exposing failures and local optima."""
    nstarts = validate_positive_int(nstarts, "nstarts")
    max_iter = validate_positive_int(max_iter, "max_iter")
    rng = get_rng(seed)
    positive = [n.dist for n in engine.tree[:-1] if n.dist > 0]
    center = -np.log(np.mean(positive)) if positive else 0.0
    if bounds_rates is None:
        low, high = center - 20, center + 10
        bounds_rates = tuple(np.exp([low, high]))
        if not np.isfinite(bounds_rates).all() or bounds_rates[0] <= 0:
            raise ToytreeError("Branch units require explicit finite bounds_rates.")
    else:
        bounds_rates = validate_bounds(bounds_rates, "bounds_rates", nonnegative=True)
        if bounds_rates[0] <= 0:
            raise ToytreeError(
                "Free bounds_rates must be positive; fix exact zeros separately."
            )
        low, high = np.log(bounds_rates)
    nparams = constraints.nparams
    if nparams == 0:
        q = constraints.qmatrix([])
        prior = resolve_root(q, root)
        ll = engine.log_likelihood(q, prior)
        return RateFit(
            q,
            prior,
            ll,
            bool(np.isfinite(ll)),
            "fixed rates" if np.isfinite(ll) else "impossible observations",
            0,
            1,
            False,
            bounds_rates,
            [],
        )
    if not np.isneginf(engine.evidence).any():
        raise ToytreeError("At least one observed state is required to estimate rates.")

    def objective(values):
        q = constraints.qmatrix(values)
        return -engine.log_likelihood(q, resolve_root(q, root))

    # Every multi-parameter start breaks regime symmetry. A purely homogeneous
    # start can be a stationary point even with strong hidden-rate heterogeneity.
    starts = []
    for index in range(nstarts):
        if index < 3:
            offset = (-1, 1, -3)[index]
            initial = center + offset + np.linspace(-0.75, 0.75, nparams)
        else:
            initial = center + rng.normal(-1, 2, nparams)
        initial = np.clip(initial, low, high)
        try:
            start_value = objective(initial)
            if not np.isfinite(start_value):
                starts.append(
                    dict(
                        start=index,
                        initial_log_rates=initial.tolist(),
                        log_rates=initial.tolist(),
                        log_likelihood=-np.inf,
                        converged=False,
                        optimizer_message="impossible observations",
                        nit=0,
                        nfev=1,
                    )
                )
                continue
            opt = minimize(
                objective,
                initial,
                method="L-BFGS-B",
                bounds=[(low, high)] * nparams,
                options={"maxiter": max_iter},
            )
            # An optimizer status/objective is not sufficient evidence of a
            # valid fitted process. Validate the returned vector, then score
            # that exact Q independently before selecting among starts.
            values = np.asarray(opt.x, dtype=float)
            if (
                values.shape != (nparams,)
                or not np.isfinite(values).all()
                or np.any(values < low)
                or np.any(values > high)
            ):
                raise ToytreeError(
                    "Optimizer returned invalid or out-of-bounds log rates."
                )
            value = float(opt.fun)
            extra_evaluation = int(np.isfinite(value))
            if extra_evaluation:
                value = objective(values)
            starts.append(
                dict(
                    start=index,
                    initial_log_rates=initial.tolist(),
                    log_rates=values.tolist(),
                    log_likelihood=float(-value),
                    converged=bool(opt.success and np.isfinite(value)),
                    optimizer_message=str(opt.message),
                    nit=int(opt.nit),
                    nfev=int(opt.nfev) + extra_evaluation,
                )
            )
        except ToytreeError as exc:
            starts.append(
                dict(
                    start=index,
                    initial_log_rates=initial.tolist(),
                    log_rates=initial.tolist(),
                    log_likelihood=-np.inf,
                    converged=False,
                    optimizer_message=str(exc),
                    nit=0,
                    nfev=0,
                )
            )
    # Retain the best finite objective even if its optimizer did not converge.
    # A lower-likelihood converged start must not conceal a better failed one.
    best = select_rate_start(starts)
    values = np.array(best["log_rates"])
    q = constraints.qmatrix(values)
    prior = resolve_root(q, root)
    return RateFit(
        q,
        prior,
        best["log_likelihood"],
        best["converged"],
        best["optimizer_message"],
        best["nit"],
        sum(i["nfev"] for i in starts),
        bool(
            np.any(np.isclose(values, low, rtol=0, atol=1e-5))
            or np.any(np.isclose(values, high, rtol=0, atol=1e-5))
        ),
        bounds_rates,
        starts,
    )


def simulate_states(tree, qmatrix, prior, rng):
    """Simulate node states by exact edge transition matrices from root to tips."""
    states = np.empty(tree.nnodes, dtype=int)
    states[tree.treenode.idx] = rng.choice(qmatrix.shape[0], p=prior)
    transitions = {}
    for node in tree.traverse("preorder"):
        if node.is_root():
            continue
        length = float(node.dist)
        if length not in transitions:
            transitions[length] = transition_matrix(qmatrix, length)
        prob = transitions[length][states[node.up.idx]]
        # Normalize only matrix-exponential rounding for numpy.choice.
        states[node.idx] = rng.choice(qmatrix.shape[0], p=prob / prob.sum())
    return states

"""Simulate molecular-rate variation on an existing time tree."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Literal

import numpy as np

from toytree.core.tree import ToyTree
from toytree.utils import ToytreeError

from ._utils import (
    RNGSeed,
    checked_simulation,
    get_rng,
    validate_bool,
    validate_generated_tree,
    validate_real,
)

RateModel = Literal[
    "strict", "discrete", "uncorrelated_lognormal", "autocorrelated_lognormal"
]

__all__ = ["simulate_branch_rates"]


def _logarithmic_mean(left: float, right: float) -> float:
    """Return the logarithmic mean, with its equal-value limit."""
    if not np.isfinite([left, right]).all() or min(left, right) <= 0:
        raise ToytreeError(
            "endpoint rates must remain finite and positive; rescale the parameters."
        )
    log_left = np.log(left)
    log_right = np.log(right)
    difference = log_right - log_left
    if abs(difference) < 1e-12:
        return float(np.exp(0.5 * (log_left + log_right)))
    return float((right - left) / difference)


RATE_FEATURES = (
    "time",
    "rate",
    "expected_substitutions",
    "start_rate",
    "end_rate",
    "rate_category",
)


def rate_feature_names(prefix=None):
    """Return a safe output namespace, shared by CLI preflight and the API."""
    if prefix is not None and (
        not isinstance(prefix, str)
        or not prefix.isidentifier()
        or prefix.startswith("_")
    ):
        raise ToytreeError(
            "prefix must be a nonempty identifier without a leading underscore."
        )
    return {
        name: f"{prefix}_{name}" if prefix is not None else name
        for name in RATE_FEATURES
    }


def validate_rate_parameters(
    model, mean_rate=1.0, sigma=None, *, category_rates=None, category_weights=None
):
    """Validate deterministic model controls before reading input or sampling."""
    categories = weights = None
    if model not in {
        "strict",
        "discrete",
        "uncorrelated_lognormal",
        "autocorrelated_lognormal",
    }:
        raise ToytreeError(
            "model must be 'strict', 'discrete', 'uncorrelated_lognormal', or "
            "'autocorrelated_lognormal'."
        )
    mean_rate = validate_real(mean_rate, "mean_rate", minimum=0, strict_minimum=True)
    if model != "discrete" and (
        category_rates is not None or category_weights is not None
    ):
        raise ToytreeError(
            "category_rates and category_weights require model='discrete'."
        )
    if model == "discrete":
        if mean_rate != 1.0:
            raise ToytreeError(
                "mean_rate must remain 1.0 for discrete absolute category_rates."
            )
        try:
            # Match scalar parameter rules instead of coercing booleans or strings.
            if category_rates is not None:
                category_rates = [
                    validate_real(v, "category_rates", minimum=0, strict_minimum=True)
                    for v in category_rates
                ]
            if category_weights is not None:
                category_weights = [
                    validate_real(v, "category_weights", minimum=0)
                    for v in category_weights
                ]
            categories = np.asarray(category_rates, dtype=float)
            weights = (
                np.full(categories.size, 1.0 / categories.size)
                if category_weights is None and categories.size
                else np.asarray(category_weights, dtype=float)
            )
        except (TypeError, ValueError) as exc:
            raise ToytreeError(
                "category_rates and category_weights must be numeric vectors."
            ) from exc
        if (
            categories.ndim != 1
            or not categories.size
            or np.any(~np.isfinite(categories))
            or np.any(categories <= 0)
        ):
            raise ToytreeError(
                "category_rates must be a nonempty vector of finite positive rates."
            )
        if (
            weights.shape != categories.shape
            or np.any(~np.isfinite(weights))
            or np.any(weights < 0)
            or np.any(weights > 1 + 1e-8)
            or not np.isclose(weights.sum(), 1.0, atol=1e-8, rtol=0)
        ):
            raise ToytreeError(
                "category_weights must match rates, be finite and nonnegative, "
                "and sum to one."
            )
        weights = weights / weights.sum()
    if model in {"strict", "discrete"}:
        if sigma is not None:
            raise ToytreeError(f"sigma must be None under the {model} model.")
        sigma_value = 0.0
    else:
        if sigma is None:
            raise ToytreeError(f"sigma is required under model={model!r}.")
        sigma_value = validate_real(sigma, "sigma", minimum=0)
    return mean_rate, sigma_value, categories, weights


@checked_simulation
def simulate_branch_rates(
    tree: ToyTree,
    model: RateModel,
    mean_rate: float = 1.0,
    sigma: float | None = None,
    seed: RNGSeed = None,
    *,
    category_rates: Sequence[float] | None = None,
    category_weights: Sequence[float] | None = None,
    prefix: str | None = None,
    overwrite_features: bool = False,
) -> ToyTree:
    """Convert a time tree to a phylogram by simulating branch rates.

    Parameters
    ----------
    tree : ToyTree
        Input tree whose edge lengths are branch durations. Durations may use
        any consistent time unit and must be finite and nonnegative. A
        nonzero root distance is treated as an explicit stem duration. The
        input object is never modified and need not have contemporaneous tips.
    model : {"strict", "discrete", "uncorrelated_lognormal", "autocorrelated_lognormal"}
        Branch-rate process. ``"strict"`` assigns one rate to every edge.
        ``"discrete"`` independently draws from the supplied category rates.
        ``"uncorrelated_lognormal"`` draws rates independently from a
        lognormal distribution with arithmetic mean ``mean_rate``.
        ``"autocorrelated_lognormal"`` evolves endpoint log rates by Brownian
        diffusion along elapsed time and uses the logarithmic mean of the two
        endpoint rates as the effective rate on each edge.
    mean_rate : float, default=1.0
        Positive expected rate in output-distance units per input-time unit.
        For the autocorrelated model this is the fixed rate at the root and
        the conditional arithmetic mean is preserved by the diffusion drift.
    sigma : float or None, optional
        Rate-dispersion parameter. It must be omitted for ``"strict"``. For
        ``"uncorrelated_lognormal"`` it is the dimensionless standard
        deviation of log edge rates. For ``"autocorrelated_lognormal"`` it is
        the log-rate diffusion standard deviation per square-root input-time
        unit. Both variable-rate models require a finite nonnegative value.
    seed : int, numpy.random.Generator, numpy.random.SeedSequence, or None
        Random-number source. A supplied Generator is consumed in place. The
        strict model validates but does not consume random values.

    category_rates : sequence of float, optional
        Required for ``"discrete"``: finite positive absolute rates, in output
        distance units per input time unit. Each branch independently draws a
        category. Rates are not rescaled. ``mean_rate`` must remain 1.0 and
        ``sigma`` must be None. One category and repeated rates are allowed.
    category_weights : sequence of float, optional
        Discrete category probabilities, defaulting to equal probabilities.
        Must match the rates, be finite and nonnegative, and sum to one
        (absolute tolerance 1e-8). Zero-weight categories are allowed. Category
        arguments are rejected for other models.

    prefix : str or None, keyword-only
        Nonempty identifier, without a leading underscore, prepended as PREFIX_
        to all generated feature names.
        It does not rename dist or make repeated conversions independent: each
        call interprets the current lengths as durations.
    overwrite_features : bool, default=False, keyword-only
        Allow replacing the complete six-feature namespace, including metadata
        and inactive model-specific fields. Otherwise any occupied name raises
        before sampling. Unrelated data and the input tree remain unchanged.

    Returns
    -------
    ToyTree
        Independent copy of ``tree`` whose ``dist`` values equal
        ``time * rate``. Every node has ``time`` (the original branch
        duration), ``rate`` (the effective branch rate), and
        ``expected_substitutions`` (the new distance). A zero-duration root
        has zero output distance and rate ``mean_rate`` (the weighted category
        mean for the discrete model). A nonzero root stem
        is simulated and converted like other branches. The autocorrelated
        model additionally stores ``start_rate`` and ``end_rate`` on every
        branch, including an explicit root stem.

    The discrete model additionally stores zero-based ``rate_category`` values
    in input category order. An absent root stem has category None and the
    weighted mean rate, without consuming a category draw. Zero-duration
    nonroot branches still draw categories. Distances are expected values;
    no Poisson observation noise is added.

    Raises
    ------
    ToytreeError
        If the model or its parameters are invalid, or any input branch
        duration is negative or nonfinite, output arithmetic exceeds representable
        precision, or generated feature names collide.

    Examples
    --------
    >>> timetree = toytree.rtree.unittree(20, treeheight=5.0, seed=123)
    >>> phylogram = toytree.rtree.simulate_branch_rates(
    ...     timetree,
    ...     model="uncorrelated_lognormal",
    ...     mean_rate=0.01,
    ...     sigma=0.5,
    ...     seed=123,
    ... )

    Notes
    -----
    Input branch lengths, including an optional root stem, are durations rather
    than expected substitutions per site.
    Output units are determined by ``mean_rate``; for example, a tree in Myr
    and a rate in substitutions/site/Myr produces distances in expected
    substitutions/site.

    Generated features have edge ownership. They record the original simulation;
    rerooting does not recompute durations, aggregate rates, or reverse endpoint
    values. Choose the root before simulation. For independent replicates, call
    this method on the original time tree. Preflight failures do not consume a
    supplied Generator; numerical failures after sampling can consume draws.

    Under the autocorrelated model, if parent and child endpoint rates are
    ``r0`` and ``r1``, the effective rate is ``(r1-r0)/(log(r1)-log(r0))``.
    This equals the exact average when log rate is interpolated linearly along
    the branch and has the continuous limit ``r0`` when endpoints are equal.
    """
    if not isinstance(tree, ToyTree):
        raise ToytreeError("tree must be a ToyTree instance.")
    mean_rate, sigma_value, categories, weights = validate_rate_parameters(
        model,
        mean_rate,
        sigma,
        category_rates=category_rates,
        category_weights=category_weights,
    )
    overwrite_features = validate_bool(overwrite_features, "overwrite_features")
    names = rate_feature_names(prefix)
    occupied = set(tree.features) | set(tree.feature_metadata)
    collisions = sorted(occupied.intersection(names.values()))
    if collisions and not overwrite_features:
        raise ToytreeError(
            f"Rate feature collisions: {', '.join(collisions)}; "
            "use prefix or overwrite_features=True."
        )
    times = np.asarray([node.dist for node in tree], dtype=float)
    if np.any(~np.isfinite(times)) or np.any(times < 0):
        raise ToytreeError("all branch durations must be finite and >= 0.")
    validate_generated_tree(tree)
    rng = get_rng(seed)

    result = (
        tree.remove_features(*names.values()) if overwrite_features else tree.copy()
    )
    branch_nodes = list(result)
    if model == "strict":
        rates = np.full(len(branch_nodes), mean_rate, dtype=float)
    elif model == "discrete":
        count = result.nnodes - 1 + int(result.treenode.dist > 0)
        assignments = rng.choice(categories.size, size=count, p=weights)
        rates = np.full(result.nnodes, float(np.dot(weights, categories)))
        rates[:count] = categories[assignments]
        category_values = [
            int(assignments[node.idx]) if node.idx < count else None
            for node in branch_nodes
        ]
    elif model == "uncorrelated_lognormal":
        log_mean = np.log(mean_rate) - 0.5 * sigma_value**2
        rates = np.empty(len(branch_nodes), dtype=float)
        nonroot_count = len(branch_nodes) - 1
        rates[:nonroot_count] = rng.lognormal(log_mean, sigma_value, size=nonroot_count)
        rates[result.treenode.idx] = (
            mean_rate
            if result.treenode.dist == 0
            else float(rng.lognormal(log_mean, sigma_value))
        )
    else:
        rates = np.empty(len(branch_nodes), dtype=float)
        root = result.treenode
        root_duration = float(root.dist)
        root_start_rate = mean_rate
        if root_duration == 0:
            root_end_rate = mean_rate
        else:
            root_log_end = (
                np.log(root_start_rate)
                - 0.5 * sigma_value**2 * root_duration
                + sigma_value * np.sqrt(root_duration) * float(rng.normal())
            )
            root_end_rate = float(np.exp(root_log_end))
        starts = {root.idx: root_start_rate}
        ends = {root.idx: root_end_rate}
        rates[root.idx] = _logarithmic_mean(root_start_rate, root_end_rate)
        endpoint_rates = {id(root): root_end_rate}
        for node in root.traverse("preorder"):
            if node.is_root():
                continue
            start_rate = endpoint_rates[id(node.up)]
            duration = float(node.dist)
            log_end = (
                np.log(start_rate)
                - 0.5 * sigma_value**2 * duration
                + sigma_value * np.sqrt(duration) * float(rng.normal())
            )
            end_rate = float(np.exp(log_end))
            starts[node.idx] = start_rate
            ends[node.idx] = end_rate
            endpoint_rates[id(node)] = end_rate
            rates[node.idx] = _logarithmic_mean(start_rate, end_rate)

    if not np.isfinite(rates).all() or np.any(rates <= 0):
        raise ToytreeError(
            "simulated rates must remain finite and positive; rescale the parameters."
        )
    expected = times * rates
    if not np.isfinite(expected).all() or np.any((times > 0) & (expected <= 0)):
        raise ToytreeError(
            "converted lengths overflowed or underflowed; rescale the parameters."
        )
    for node, duration, rate, distance in zip(branch_nodes, times, rates, expected):
        node._dist = float(distance)
    result._update()
    values = {
        "time": times.tolist(),
        "rate": rates.tolist(),
        "expected_substitutions": expected.tolist(),
    }
    if model == "autocorrelated_lognormal":
        values.update(
            start_rate=[starts[n.idx] for n in result],
            end_rate=[ends[n.idx] for n in result],
        )
    if model == "discrete":
        values["rate_category"] = category_values
    for feature, data in values.items():
        notes = {"model": model, "record": "simulation-time edge annotation"}
        if feature in {"start_rate", "end_rate"}:
            notes["direction"] = (
                "original simulation root to tips; not reversed by later rooting"
            )
        metadata = {"association": "edge", "notes": notes}
        if feature == "rate_category":
            metadata.update(
                type="categorical", state_labels=list(range(len(categories)))
            )
            notes.update(
                category_rates=categories.tolist(), category_weights=weights.tolist()
            )
        result.set_node_data(names[feature], data, metadata=metadata, inplace=True)
    return result

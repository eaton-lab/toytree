"""Reconstruct an OU model from a fit's immutable scientific configuration."""

import numpy as np
import pandas as pd

from toytree.pcm.src._shared.validation import validate_finite_float
from toytree.pcm.src.threshold._threshold_model import cutpoints, ordered_labels
from toytree.pcm.src.threshold._threshold_ou_model import (
    OU_PRIOR_VERSION,
    OUThresholdTreeModel,
    regime_values,
)
from toytree.utils import ToytreeError


def reuse_ou_model(
    tree,
    data,
    nstates,
    state_labels,
    thresholds,
    root_state,
    priors,
    fit,
    *,
    root_model,
    alpha,
    optimum,
    regime,
):
    """Reject nondefault conflicts and ignore default-valued fitter arguments."""
    if len(ordered_labels(nstates, state_labels)) != len(fit.state_labels):
        raise ToytreeError("model_fit conflicts with nstates.")
    if state_labels is not None and tuple(state_labels) != fit.state_labels:
        raise ToytreeError("model_fit conflicts with state_labels.")
    if thresholds is not None and (
        fit.thresholds_input is None
        or not np.array_equal(
            cutpoints(thresholds, nstates=nstates, standardized=True),
            fit.thresholds_input,
        )
    ):
        raise ToytreeError("model_fit conflicts with thresholds.")
    if (
        root_state is not None
        and validate_finite_float(root_state, "root_state") != fit.root_state
    ):
        raise ToytreeError("model_fit conflicts with root_state.")
    if root_model is not None and root_model != fit.root_model:
        raise ToytreeError("model_fit conflicts with root_model.")
    if alpha is not None and validate_finite_float(alpha, "alpha") != fit.alpha_input:
        raise ToytreeError("model_fit conflicts with fixed alpha.")
    if (
        optimum is not None
        and regime_values(optimum, fit.regime_labels, "optimum", allow_none=True)
        != fit.optimum_input
    ):
        raise ToytreeError("model_fit conflicts with fixed optimum.")
    if fit.prior_version != OU_PRIOR_VERSION:
        raise ToytreeError(
            "model_fit OU prior version differs from this implementation."
        )
    saved_regime = None
    if fit.regime_supplied:
        saved_regime = pd.Series(
            [fit.regime_labels[i] if i >= 0 else np.nan for i in fit.regime_codes],
            dtype=object,
        )
    saved_priors = dict(fit.priors)
    for key in ("optimum_mean", "optimum_sd"):
        saved_priors[key] = dict(zip(fit.regime_labels, saved_priors[key]))
    if saved_priors["log_alpha_mean"] is None:
        saved_priors.pop("log_alpha_mean")
    resolved = OUThresholdTreeModel(
        tree,
        data,
        nstates,
        fit.state_labels,
        fit.thresholds_input,
        fit.root_state,
        saved_priors if priors is None else priors,
        root_model=None if fit.root_model == "fixed" else fit.root_model,
        alpha=fit.alpha_input,
        optimum=dict(zip(fit.regime_labels, fit.optimum_input)),
        regime=saved_regime if regime is None else regime,
    )
    if resolved.fingerprint != fit.data_fingerprint:
        raise ToytreeError("model_fit tree, observations, priors or regimes differ.")
    return resolved

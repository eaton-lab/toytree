"""Resolve complete state identities before interpreting positional rates."""

from numbers import Integral

import numpy as np
import pandas as pd

from toytree.data._src.metadata import metadata_from_data, validate_state_labels
from toytree.utils import ToytreeError


def resolve_state_labels(data, nstates, state_labels, fixed_rates, root_prior):
    """Return one complete order; align labeled parameters at their boundary."""
    declarations = []
    if state_labels is not None:
        declarations.append(validate_state_labels(tuple(state_labels)))
    carried = metadata_from_data(data)
    if carried and "state_labels" in carried:
        declarations.append(carried["state_labels"])
    declared = getattr(data, "attrs", {}).get("state_labels")
    if declared is not None:
        declarations.append(validate_state_labels(declared))
    if isinstance(data.dtype, pd.CategoricalDtype):
        declarations.append(validate_state_labels(data.cat.categories))
    if isinstance(fixed_rates, pd.DataFrame):
        rows = validate_state_labels(fixed_rates.index)
        cols = validate_state_labels(fixed_rates.columns)
        if set(rows) != set(cols):
            raise ToytreeError("fixed_rates row and column state labels must match.")
        declarations.append(rows)
    if isinstance(root_prior, pd.Series):
        declarations.append(validate_state_labels(root_prior.index))

    # Missing values commonly promote integer observations to floating dtype.
    # Accept integral numerical observations, but never fractional states/bools.
    observed = list(data.dropna())
    observed = [
        int(v)
        if isinstance(v, (float, np.floating)) and np.isfinite(v) and v.is_integer()
        else v
        for v in observed
    ]
    # Check every value before deduplication: 0 and False compare equal, and
    # deduplicating first would hide an invalid Boolean observation.
    if any(
        isinstance(value, (bool, np.bool_)) or not isinstance(value, (str, Integral))
        for value in observed
    ):
        raise ToytreeError(
            "observed states must be strings or integers, "
            "not Boolean or compound values."
        )
    if observed:
        observed = validate_state_labels(tuple(dict.fromkeys(observed)))
    if declarations:
        labels = declarations[0]
        if any(set(other) != set(labels) for other in declarations[1:]):
            raise ToytreeError(
                "Conflicting declared state labels in data, state_labels, "
                "rates, or root prior."
            )
        if not set(observed).issubset(labels):
            raise ToytreeError(
                "observed states are absent from the declared state labels."
            )
    else:
        labels = tuple(sorted(observed))
        if fixed_rates is not None or root_prior is not None:
            raise ToytreeError(
                "Positional fixed_rates/root_prior require state_labels or "
                "labeled data/parameters to establish state order."
            )
    if len(labels) != nstates:
        raise ToytreeError(
            "The complete state labels must match nstates; declare unobserved "
            "states using state_labels or labeled metadata/parameters."
        )
    return labels

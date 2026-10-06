"""Feature-level metadata shared by data, PCM, and drawing interfaces."""

from collections.abc import Mapping
from copy import deepcopy
from numbers import Integral

import numpy as np
import pandas as pd

from toytree.utils import ToytreeError


def is_missing_scalar(value):
    """Test missing scalar values without treating tuple cells as scalars."""
    result = pd.isna(value)
    return isinstance(result, (bool, np.bool_)) and bool(result)


def validate_state_labels(labels):
    """Normalize a nonempty, unique sequence of string or integer labels."""
    if isinstance(labels, (str, bytes)):
        raise ToytreeError("state_labels must be a sequence of labels, not a string.")
    try:
        labels = tuple(labels)
    except TypeError as exc:
        raise ToytreeError("state_labels must be a sequence.") from exc
    if not labels or any(is_missing_scalar(v) for v in labels):
        raise ToytreeError(
            "state_labels must be nonempty and cannot contain missing values."
        )
    if all(isinstance(v, str) for v in labels):
        labels = tuple(str(v) for v in labels)
    elif all(
        isinstance(v, Integral) and not isinstance(v, (bool, np.bool_)) for v in labels
    ):
        labels = tuple(int(v) for v in labels)
    else:
        raise ToytreeError(
            "state_labels must be all strings or all integers (not Boolean)."
        )
    if len(set(labels)) != len(labels):
        raise ToytreeError("state_labels must be unique.")
    return labels


def validate_metadata(metadata):
    """Copy descriptive fields and validate reserved state/probability fields."""
    if not isinstance(metadata, Mapping) or not all(
        isinstance(k, str) for k in metadata
    ):
        raise ToytreeError("metadata must be a mapping with string keys.")
    result = deepcopy(dict(metadata))
    if "state_labels" in result:
        result["state_labels"] = validate_state_labels(result["state_labels"])
    if "value_kind" in result:
        if result["value_kind"] not in ("categorical", "probabilities"):
            raise ToytreeError("value_kind must be 'categorical' or 'probabilities'.")
        if "state_labels" not in result:
            raise ToytreeError("value_kind requires state_labels.")
    return result


def metadata_from_data(data, feature=None):
    """Read a Series dictionary or its inherited DataFrame feature mapping.

    Return None when no metadata is carried, distinguishing it from an
    explicitly empty dictionary. Model-wide state attributes are deliberately
    ignored here: DataFrame columns inherit them, including liability columns
    and distinct characters with different state spaces. CTMC fitters read
    model-wide state labels separately when interpreting a complete model.
    """
    attrs = getattr(data, "attrs", {})
    found = attrs.get("metadata")
    if found is None:
        by_feature = attrs.get("feature_metadata", {})
        if not isinstance(by_feature, Mapping):
            raise ToytreeError("feature_metadata must be a mapping.")
        found = by_feature.get(getattr(data, "name", feature))
    if found is not None:
        return validate_metadata(found)
    if isinstance(getattr(data, "dtype", None), pd.CategoricalDtype):
        return validate_metadata({"state_labels": tuple(data.cat.categories)})
    return None


def validate_feature_values(values, metadata):
    """Validate nonmissing categorical states or complete probability rows."""
    labels = metadata.get("state_labels")
    if labels is None:
        return
    probabilities = metadata.get("value_kind") == "probabilities"
    for value in values:
        if is_missing_scalar(value):
            continue
        if probabilities:
            try:
                row = np.asarray(value, dtype=float)
            except (TypeError, ValueError) as exc:
                raise ToytreeError(
                    "probabilities must be numeric tuples in state_labels order."
                ) from exc
            if (
                row.shape != (len(labels),)
                or not np.isfinite(row).all()
                or (row < 0).any()
            ):
                raise ToytreeError(
                    "probabilities must have one finite nonnegative entry "
                    "per state label."
                )
            if not np.isclose(row.sum(), 1.0, rtol=0, atol=1e-8):
                raise ToytreeError("probabilities must sum to one.")
        elif (
            isinstance(value, (bool, np.bool_))
            or not np.isscalar(value)
            or value not in labels
        ):
            raise ToytreeError(f"feature value {value!r} is absent from state_labels.")

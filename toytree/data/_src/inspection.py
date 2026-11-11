"""Structured metadata summaries and ordered probability tables."""


def normalized_type(value):
    """Describe normalized portable types without rejecting other Python data."""
    import numpy as np
    import pandas as pd

    if value is pd.NA or value is pd.NaT:
        return "NoneType"
    if isinstance(value, np.ndarray):
        return "list"
    if isinstance(value, np.generic):
        value = value.item()
    return type(value).__name__


def metadata_rows(tree, nodes, features):
    from toytree.data._src.metadata import is_missing_scalar

    rows = []
    snapshot = tree.feature_metadata
    for feature in features:
        metadata = snapshot.get(feature, {})
        values = [getattr(n, feature) for n in nodes if hasattr(n, feature)]
        rows.append(
            {
                "feature": feature,
                "association": "edge" if feature in tree.edge_features else "node",
                "dtype": ", ".join(sorted({normalized_type(v) for v in values})),
                "type": metadata.get("type", ""),
                "state_labels": metadata.get("state_labels", ()),
                "present": len(values),
                "missing": sum(is_missing_scalar(v) for v in values),
                "absent": len(nodes) - len(values),
                "notes": metadata.get("notes", {}),
            }
        )
    return rows


def long_rows(tree, nodes, features):
    from toytree.data._src.metadata import is_missing_scalar, validate_feature_values
    from toytree.utils import ToytreeError

    rows = []
    snapshot = tree.feature_metadata
    for feature in features:
        metadata = snapshot.get(feature, {})
        if metadata.get("type") != "probabilities":
            raise ToytreeError(
                f"--long requires probability features; {feature!r} is not one"
            )
        for node in nodes:
            value = getattr(node, feature, None)
            validate_feature_values([value], metadata)
            probabilities = (
                [None] * len(metadata["state_labels"])
                if is_missing_scalar(value)
                else value
            )
            for state, probability in zip(metadata["state_labels"], probabilities):
                rows.append(
                    {
                        "idx": node.idx,
                        "name": node.name,
                        "feature": feature,
                        "state": state,
                        "probability": probability,
                    }
                )
    return rows

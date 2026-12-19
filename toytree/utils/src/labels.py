"""Shared taxon-label validation independent of inference imports."""

import numpy as np
import pandas as pd

from toytree.utils import ToytreeError


def validate_labels(labels):
    """Normalize scalar taxon labels without permitting ambiguous names."""
    if any(not np.isscalar(x) or pd.isna(x) for x in labels):
        raise ToytreeError("Taxon labels must be non-missing scalar names.")
    labels = [str(x) for x in labels]
    if any(not x.strip() for x in labels) or len(set(labels)) != len(labels):
        raise ToytreeError("Taxon labels must be non-empty and unique as strings.")
    return labels

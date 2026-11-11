"""Neighbor-joining inference from pairwise distances."""

import numpy as np
import pandas as pd

from toytree import ToyTree
from toytree.infer.src.distance._distance_inference import joining

__all__ = ["matrix_to_nj"]


def matrix_to_nj(
    data: np.ndarray | pd.DataFrame, *, negative_edges: str = "allow"
) -> ToyTree:
    """Return an unrooted NJ ToyTree from a distance matrix.

    Accept a finite, real, nonnegative square ndarray or DataFrame with
    zero diagonal and symmetry (relative tolerance 1e-10, absolute 1e-12
    after scaling by the largest entry). At least three taxa are required.
    DataFrame labels must match in order and be unique nonempty names.
    Array tips are named by row index. Inputs are never modified.

    Ties use the first pair in active matrix order. Exactly zero internal
    edges are contracted. Negative estimates are preserved with one warning
    by default; negative_edges="raise" rejects them. No root or support is
    inferred. Non-additive distances need not be reproduced exactly.
    """
    return joining(data, negative_edges)

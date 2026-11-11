"""BIONJ: Gascuel (1997), doi:10.1093/oxfordjournals.molbev.a025808."""

import numpy as np
import pandas as pd

from toytree import ToyTree
from toytree.infer.src.distance._distance_inference import joining

__all__ = ["matrix_to_bionj"]


def matrix_to_bionj(
    data: np.ndarray | pd.DataFrame, *, negative_edges: str = "allow"
) -> ToyTree:
    """Return an unrooted BIONJ ToyTree using variance-weighted reduction.

    Input validation, labels, ties, and negative_edges follow
    matrix_to_nj. At least three taxa are required. Initial
    variances equal distances; mixing weights are bounded to [0, 1], with
    equal weights for zero variance. This does not infer branch support.
    """
    return joining(data, negative_edges, bionj=True)

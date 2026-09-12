"""Independent references and contracts for Gaussian phylogenetic ANOVA."""

import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError


def test_pgls_singular_lambda_boundary_is_not_a_converged_fit():
    """A singular endpoint must not win ML and produce NaN standard errors."""
    tree = toytree.rtree.unittree(32, seed=123)
    rng = np.random.default_rng(12)
    data = pd.DataFrame(
        {"y": rng.normal(size=32), "group": np.tile(["a", "b", "c", "d"], 8),
         "x": rng.normal(size=32)}, index=tree.get_tip_labels(),
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        fit = tree.pcm.pgls("y ~ C(group) + x", data=data)
    assert fit.converged
    assert np.isfinite(fit.bse).all()
    assert np.linalg.eigvalsh(fit.vcov).min() > 0
    assert fit.lambda_ < fit.lambda_bounds[1]
    with pytest.raises((ToytreeError, np.linalg.LinAlgError), match="[Ss]ingular|[Pp]ositive|pruning variance"):
        tree.pcm.pgls("y ~ C(group) + x", data=data, lambda_=fit.lambda_bounds[1])

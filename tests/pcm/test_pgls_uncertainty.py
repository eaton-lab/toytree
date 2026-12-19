"""Finite-sample inference and metadata contracts for Gaussian PGLS."""

import numpy as np
import pandas as pd
from scipy.stats import t

import toytree


def dataset():
    """Dataset."""
    tree = toytree.rtree.unittree(16, seed=30)
    rng = np.random.default_rng(5)
    data = pd.DataFrame(
        {"x": rng.normal(size=16), "y": rng.normal(size=16)},
        index=tree.get_tip_labels(),
    )
    return tree, data


def test_fixed_lambda_t_and_ml_variance():
    """Test fixed lambda t and ml variance."""
    tree, data = dataset()
    f = tree.pcm.pgls("y~x", data, lambda_=0)
    X = np.column_stack((np.ones(16), data.x))
    b = np.linalg.lstsq(X, data.y, rcond=None)[0]
    rss = np.sum((data.y - X @ b) ** 2)
    np.testing.assert_allclose(f.params, b)
    assert np.isclose(f.sigma2_ml, rss / 16)
    assert np.isclose(f.sigma2, rss / 14)
    assert f.uncertainty == "exact t"
    np.testing.assert_allclose(f.conf_int().upper, f.params + t.ppf(0.975, 14) * f.bse)
    np.testing.assert_allclose(
        f._coef_table()["p"], 2 * t.sf(abs(f.params / f.bse), 14)
    )


def test_metadata_and_bootstrap_replay():
    """Test metadata and bootstrap replay."""
    tree, data = dataset()
    data.iloc[0, 0] = np.nan
    f = tree.pcm.pgls("y~x", data, lambda_=0)
    assert f.dropped_tips == (data.index[0],)
    assert len(f.retained_tips) == 15
    assert f.normalization_height == tree.treenode.height
    a = f.bootstrap(nrep=12, seed=99)
    b = f.bootstrap(nrep=12, seed=99)
    assert a["complete"]
    pd.testing.assert_frame_equal(a["replicates"], b["replicates"])


def test_estimated_covariance_is_not_labeled_exact():
    """Test estimated covariance is not labeled exact."""
    tree, data = dataset()
    assert tree.pcm.pgls("y~x", data).uncertainty == "conditional normal approximation"
    error = pd.Series(0.1, index=data.index)
    f = tree.pcm.pgls("y~x", data, lambda_=0, y_stderr=error)
    assert f.uncertainty == "conditional normal approximation"
    assert f.sigma2 == f.sigma2_ml


def test_dense_whitened_qr_and_unit_invariance():
    """Compare with QR after independent Cholesky whitening and rescaling."""
    from scipy.linalg import cholesky, solve_triangular

    tree, data = dataset()
    from validation.pcm_inference.pgls_study import covariance

    V = covariance(tree)
    C = 0.6 * V + 0.4 * np.diag(np.diag(V))
    L = cholesky(C, lower=True)
    X = np.column_stack((np.ones(len(data)), data.x))
    A = solve_triangular(L, X, lower=True)
    z = solve_triangular(L, data.y, lower=True)
    Q, R = np.linalg.qr(A)
    expected = np.linalg.solve(R, Q.T @ z)
    fitted = tree.pcm.pgls("y~x", data, lambda_=0.6)
    np.testing.assert_allclose(fitted.params, expected, atol=1e-10)
    changed = tree.mod.edges_scale_to_root_height(100)
    other = changed.pcm.pgls("y~x", data.iloc[::-1], lambda_=0.6)
    np.testing.assert_allclose(other.params, fitted.params, atol=1e-10)
    np.testing.assert_allclose(other.bse, fitted.bse, atol=1e-10)


def test_bootstrap_failure_is_not_silently_dropped(monkeypatch):
    """Failure records survive and withhold pooled percentile intervals."""
    from toytree.pcm.src.regression.pgls import PCMPGLSPruningModel

    tree, data = dataset()
    fit = tree.pcm.pgls("y~x", data, lambda_=0.6)

    def broken(self, lambda_=None):
        raise toytree.ToytreeError("deliberate validation failure")

    monkeypatch.setattr(PCMPGLSPruningModel, "fit", broken)
    result = fit.bootstrap(3, seed=3)
    assert not result["complete"]
    assert result["intervals"] is None
    assert len(result["replicates"]) == 3
    assert result["replicates"].error.str.contains("deliberate").all()


def test_failed_local_search_is_not_reported_as_converged(monkeypatch):
    """Retain the best candidate but expose incomplete optimization."""
    import importlib
    from types import SimpleNamespace

    module = importlib.import_module("toytree.pcm.src.regression.pgls")
    monkeypatch.setattr(
        module, "minimize_scalar", lambda *a, **k: SimpleNamespace(success=False)
    )
    tree, data = dataset()
    fit = tree.pcm.pgls("y~x", data)
    assert not fit.converged
    assert fit.diagnostics["failed_local_searches"] > 0
    assert "failed" in fit.optimizer_message
    result = fit.bootstrap(2, seed=3)
    assert not result["complete"]
    assert result["intervals"] is None

"""Independent density, gradient and posterior checks for Bayesian PGLS."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import toytree
from toytree.pcm.src.regression.pgls_bayesian import _make_target


def test_optional_import_and_invalid_backend():
    """Test optional import and invalid backend."""
    tree = toytree.tree("(a:1,b:1,c:1);")
    with pytest.raises(toytree.ToytreeError, match="backend"):
        tree.pcm.pgls_bayesian("y~1", backend="unknown")


def test_density_and_gradient_against_scipy():
    """Test density and gradient against scipy."""
    torch = pytest.importorskip("torch")
    pytest.importorskip("pyro")
    X = np.column_stack((np.ones(4), [-1.0, 0.0, 0.5, 1.0]))
    y = np.array([-0.3, 0.1, 0.6, 0.5])
    V = np.array([[1, 0.4, 0, 0], [0.4, 1, 0, 0], [0, 0, 1, 0.2], [0, 0, 0.2, 1]])
    e = np.array([0.01, 0.04, 0, 0.09])
    target = _make_target(
        X, y, V, e, np.zeros(2), np.ones(2) * 2, 1.2, (0, 1), (2, 3), None, None
    )
    vector = np.array([0.1, 0.4, -0.3, 0.2])

    def reference(v):
        beta = v[:2]
        sd = np.exp(v[2])
        u = 1 / (1 + np.exp(-v[3]))
        C = sd**2 * (u * V + (1 - u) * np.diag(np.diag(V))) + np.diag(e)
        return -(
            stats.multivariate_normal.logpdf(y, X @ beta, C)
            + stats.norm.logpdf(beta, scale=2).sum()
            + stats.halfnorm.logpdf(sd, scale=1.2)
            + v[2]
            + stats.beta.logpdf(u, 2, 3)
            + np.log(u)
            + np.log1p(-u)
        )

    beta = torch.tensor(vector[:2], requires_grad=True)
    logs = torch.tensor(vector[2], requires_grad=True)
    q = torch.tensor(vector[3], requires_grad=True)
    actual = target.potential_fn({"beta": beta, "log_sigma": logs, "lambda_logit": q})
    assert actual.item() == pytest.approx(reference(vector), abs=1e-10)
    grads = torch.autograd.grad(actual, (beta, logs, q))
    actual_grad = np.r_[grads[0].numpy(), grads[1].item(), grads[2].item()]
    h = 1e-5
    numeric = [
        (reference(vector + np.eye(4)[i] * h) - reference(vector - np.eye(4)[i] * h))
        / (2 * h)
        for i in range(4)
    ]
    np.testing.assert_allclose(actual_grad, numeric, atol=1e-7)


def test_fixed_covariance_posterior_matches_analytic_normal():
    """Test fixed covariance posterior matches analytic normal."""
    torch = pytest.importorskip("torch")
    pytest.importorskip("pyro")
    torch.set_num_threads(1)
    tree = toytree.tree("(a:1,b:1,c:1,d:1,e:1,f:1);")
    x = np.linspace(-1, 1, 6)
    y = np.array([-0.8, -0.1, 0.2, 0.1, 0.8, 1.2])
    data = pd.DataFrame({"x": x, "y": y}, index=tree.get_tip_labels())
    fit = tree.pcm.pgls_bayesian(
        "y~x",
        data,
        lambda_=0,
        sigma=0.5,
        beta_scale=2,
        num_chains=2,
        warmup_steps=200,
        num_samples=500,
        seed=902,
    )
    X = np.column_stack((np.ones(6), x))
    cov = np.linalg.inv(X.T @ X / 0.25 + np.eye(2) / 4)
    mean = cov @ X.T @ y / 0.25
    assert fit.complete
    sample = fit.draws["beta"].reshape(-1, 2)
    mcse = fit.diagnostics.mcse_mean.to_numpy()
    np.testing.assert_array_less(abs(sample.mean(0) - mean), 6 * mcse + 0.005)
    np.testing.assert_allclose(np.cov(sample.T), cov, rtol=0.25, atol=0.01)
    assert fit.posterior_predictive(5, seed=3).shape == (5, 6)
    pd.testing.assert_frame_equal(
        fit.posterior_predictive(5, seed=3), fit.posterior_predictive(5, seed=3)
    )


@pytest.mark.parametrize(
    "settings",
    [
        {"beta_scale": 0},
        {"sigma_scale": -1},
        {"lambda_prior": (0, 1)},
        {"lambda_bounds": (0.8, 0.2)},
        {"lambda_": 1.1},
        {"sigma": 0},
    ],
)
def test_invalid_model_settings_before_optional_backend(settings):
    """Reject invalid prior/support settings without importing Pyro."""
    tree = toytree.tree("(a:1,b:1,c:1,d:1);")
    data = pd.DataFrame({"y": [0.1, 0.5, -0.2, 0.8]}, index=tree.get_tip_labels())
    with pytest.raises(toytree.ToytreeError):
        tree.pcm.pgls_bayesian("y~1", data, **settings)

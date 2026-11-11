"""Independent numerical references and regression cases for signal methods."""

import numpy as np
import pytest
from scipy.optimize import minimize_scalar

import toytree
from toytree.utils import ToytreeError


def dense_k(x, cov):
    """Direct solve reference, independent of production inverse calculations."""
    ones = np.ones(len(x))
    precision_ones = np.linalg.solve(cov, ones)
    mean = precision_ones @ x / precision_ones.sum()
    residual = x - mean
    ratio = (residual @ residual) / (residual @ np.linalg.solve(cov, residual))
    expectation = (np.trace(cov) - len(x) / precision_ones.sum()) / (len(x) - 1)
    return ratio / expectation


def dense_nll(x, cov):
    """Evaluate a Gaussian likelihood with an independently solved GLS mean."""
    ones = np.ones(len(x))
    mean = (ones @ np.linalg.solve(cov, x)) / (ones @ np.linalg.solve(cov, ones))
    residual = x - mean
    return 0.5 * (
        len(x) * np.log(2 * np.pi)
        + np.linalg.slogdet(cov)[1]
        + residual @ np.linalg.solve(cov, residual)
    )


@pytest.mark.parametrize("length", [0.1, 3, 1e-9])
def test_star_permutation_ties(length):
    """All assignments on an equal-length star have K equal to one."""
    tree = toytree.tree("(" + ",".join(f"r{i}:{length}" for i in range(8)) + ");")
    result = tree.pcm.phylogenetic_signal_k(
        np.random.default_rng(0).normal(size=8), nsims=99, seed=2
    )
    assert result["K"] == pytest.approx(1)
    assert result["P-value"] == 1


def test_nonultrametric_k_and_permutations_against_dense_reference():
    """Check the statistic and seeded upper tail on a hand-built covariance."""
    tree = toytree.tree("((a:1,b:2):3,(c:2,d:4):1);")
    cov = np.array([[4, 3, 0, 0], [3, 5, 0, 0], [0, 0, 3, 1], [0, 0, 1, 5.0]])
    x = np.array([0.2, -0.7, 1.3, 2.8])
    expected = dense_k(x, cov)
    rng = np.random.default_rng(321)
    stats = np.array(
        [dense_k(rng.choice(x, len(x), replace=False), cov) for _ in range(99)]
    )
    pval = (
        1
        + np.count_nonzero(
            (stats >= expected) | np.isclose(stats, expected, rtol=1e-12, atol=0)
        )
    ) / 100
    result = tree.pcm.phylogenetic_signal_k(x, nsims=99, seed=321)
    assert result["K"] == pytest.approx(expected)
    assert result["P-value"] == pval


def test_heterogeneous_errors_do_not_cap_process_rate():
    """Recover an optimum excluded by the former no-error rate ceiling."""
    tree = toytree.rtree.unittree(6, seed=22)
    x = np.array(
        [
            0.6722394222892928,
            -0.1494619155098561,
            1.2279936173119914,
            -0.3867199585955537,
            2.6211003244080087,
            -0.6495255517579994,
        ]
    )
    se = np.array(
        [
            6.486224274364273,
            4.0396684884548,
            0.05044575667080879,
            0.04667009600998254,
            0.03445148850881459,
            0.05297038285645465,
        ]
    )
    cov = tree.pcm.get_vcv_matrix_from_tree()
    error = np.diag(se**2)
    reference = minimize_scalar(
        lambda rate: dense_nll(x, rate * cov + error),
        bounds=(0.01, 20),
        method="bounded",
    )
    assert reference.success and reference.x > 2.43858  # former search ceiling
    result = tree.pcm.phylogenetic_signal_k(x, error=se, nsims=0)
    corrected = reference.x * 6 / 5
    assert result["sig2"] == pytest.approx(corrected, rel=1e-5)
    assert result["log-likelihood"] == pytest.approx(-reference.fun)
    assert result["K"] == pytest.approx(dense_k(x, corrected * cov + error), rel=1e-5)


@pytest.mark.parametrize(
    "method", ["phylogenetic_signal_k", "phylogenetic_signal_lambda"]
)
def test_units_offsets_and_zero_error(method):
    """Preserve trait-unit invariance and the zero-error limit."""
    tree = toytree.rtree.unittree(8, seed=7)
    x = np.random.default_rng(11).normal(size=8)
    se = np.linspace(0.1, 0.4, 8)
    kwargs = {"nsims": 0} if method.endswith("_k") else {"intervals": 6}
    key = "K" if method.endswith("_k") else "lambda"
    fit = getattr(tree.pcm, method)
    plain = fit(x, **kwargs)
    zero = fit(x, error=np.zeros(8), **kwargs)
    assert zero[key] == pytest.approx(plain[key], abs=1e-5)
    base = fit(x, error=se, **kwargs)
    changed = fit(10 * x + 1000, error=10 * se, **kwargs)
    assert changed[key] == pytest.approx(base[key], abs=1e-4)
    assert changed["sig2"] == pytest.approx(100 * base["sig2"], rel=1e-4, abs=1e-7)


def test_invalid_lambda_covariance_cannot_report_a_pvalue():
    """Reject all-invalid covariance fits rather than returning p equal to one."""
    tree = toytree.tree("(a:0,b:1,c:2);")
    with pytest.raises(ToytreeError, match="No finite lambda likelihood"):
        tree.pcm.phylogenetic_signal_lambda([0.1, 0.5, 2.0], intervals=5)


def test_star_lambda_is_unidentifiable():
    """Report no test when lambda cannot change the covariance."""
    tree = toytree.tree("(a:1,b:1,c:1,d:1);")
    result = tree.pcm.phylogenetic_signal_lambda([0.2, -0.3, 0.5, 1.2], intervals=4)
    assert not result["identifiable"]
    assert result["lambda"] == 0
    assert np.isnan(result["P-value"])
    assert result["lambda_bounds"] == (0, 1)


def test_zero_process_variance_is_unidentifiable():
    """Report no lambda test when known error explains all fitted variation."""
    tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
    result = tree.pcm.phylogenetic_signal_lambda(
        [0, 0.1, 0.2, 0.3], error=[10] * 4, intervals=4
    )
    assert result["sig2"] == 0
    assert not result["identifiable"]
    assert result["lambda"] == 0
    assert np.isnan(result["P-value"])


def test_failed_lambda_optimizer_with_finite_likelihood_has_no_test(monkeypatch):
    """Do not present an unconverged finite candidate as a completed test."""
    from scipy.optimize import OptimizeResult

    from toytree.pcm.src.signal import phylosignal_lambda as module

    tree = toytree.tree("((a:1,b:1):1,(c:1,d:1):1);")
    x = np.array([0.2, -0.3, 0.5, 1.2])
    cov = tree.pcm.get_vcv_matrix_from_tree()
    monkeypatch.setattr(
        module,
        "_estimate_λ",
        lambda *args, **kwargs: OptimizeResult(
            x=0.5,
            fun=module._likelihood_λ(0.5, cov, x),
            success=False,
            message="stopped",
        ),
    )
    result = tree.pcm.phylogenetic_signal_lambda(x, intervals=4)
    assert not result["converged"]
    assert np.isnan(result["P-value"])


def test_failed_error_k_optimization_aborts_permutation_test(monkeypatch):
    """A failed variance fit must not be counted as a valid permutation."""
    from scipy.optimize import OptimizeResult

    from toytree.pcm.src.signal import phylosignal_k as module

    tree = toytree.rtree.unittree(4, seed=1)
    original = module._estimate_sigma2_given_λ
    calls = []

    def fail_after_observed(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            return original(*args, **kwargs)
        return OptimizeResult(x=1, fun=10, success=False)

    monkeypatch.setattr(module, "_estimate_sigma2_given_λ", fail_after_observed)
    with pytest.raises(ToytreeError, match="optimization failed"):
        tree.pcm.phylogenetic_signal_k(
            [0.2, -0.3, 0.5, 1.2], error=[0.1] * 4, nsims=5, seed=7
        )
    assert len(calls) == 2

"""Factored local probes agree with the complete independent NumPy scorer."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache, LocalNNI
from toytree.utils import ToytreeError


def problem(family="JC69", mixture=None):
    """Create heterogeneous, ambiguous observations with fully unknown sites."""
    tree = toytree.tree("(((a:.1,b:.2):.2,c:.1):.3,d:.1,e:.2);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGTARN-\n>b\nACGTGRN-\n>c\nTCGTNCN-\n>d\nTCGTACT-\n>e\nACGTCAN-"
    )
    options = (
        {} if family in ("JC69", "K80") else dict(base_frequencies=[0.1, 0.2, 0.3, 0.4])
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    cache = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=mixture, backend="numba"
    )
    reference = EdgeLikelihoodCache(
        tree, alignment, model, rate_mixture=mixture, backend="numpy"
    )
    return cache, reference


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("rates", [None, "invariant", "gamma"])
def test_probe_values(family, rates):
    """Check all local orders and zero, short and long perturbed edges."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

    mixture = (
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5])
        if rates == "invariant"
        else toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if rates == "gamma"
        else None
    )
    cache, reference = problem(family, mixture)
    original = cache.tree.write(dist_formatter="%.17g")
    for local in cache.neighborhoods():
        complete = LocalNNI(reference, local.u, local.v, local.clades, local.order)
        values = local.start.copy()
        values[4] = 0.0
        baseline = -local.evaluate(values, False)[0] / cache.nsites
        probe = LocalProbeCache(local, values, baseline)
        for index in range(5):
            for length in (0.0, 1e-12, 1e-6, 0.01, 0.5, 10.0):
                trial = values.copy()
                trial[index] = length
                observed = probe.objective(trial)
                expected = -complete.evaluate(trial, False)[0] / cache.nsites
                np.testing.assert_allclose(observed, expected, rtol=1e-12, atol=2e-12)
        trial = values + 0.01
        expected = -complete.evaluate(trial, False)[0] / cache.nsites
        np.testing.assert_allclose(
            probe.objective(trial), expected, rtol=1e-12, atol=2e-12
        )
        actual_value, actual_gradient = probe.objective(trial, True)
        score, gradient = complete.evaluate(trial, True)
        np.testing.assert_allclose(actual_value, -score / cache.nsites, atol=2e-12)
        np.testing.assert_allclose(
            actual_gradient, -gradient / cache.nsites, atol=2e-12
        )
    assert cache.tree.write(dist_formatter="%.17g") == original


def test_wrong_baseline_and_retired_cache():
    """Fail closed for inconsistent baseline scores and retired cache state."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

    cache, _ = problem()
    local = next(cache.neighborhoods())
    value = -local.evaluate(local.start, False)[0] / cache.nsites
    with pytest.raises(ToytreeError, match="baseline disagrees"):
        LocalProbeCache(local, local.start, value + 0.001)
    probe = LocalProbeCache(local, local.start, value)
    cache.invalidate()
    with pytest.raises(ToytreeError, match="Stale"):
        probe.objective(local.start)


@pytest.mark.parametrize("length", [-1.0, np.nan, np.inf])
def test_invalid_trial_lengths(length):
    """Reject invalid single-coordinate trials consistently with full scoring."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

    cache, _ = problem()
    local = next(cache.neighborhoods())
    value = -local.evaluate(local.start, False)[0] / cache.nsites
    probe = LocalProbeCache(local, local.start, value)
    trial = local.start.copy()
    trial[0] = length
    with pytest.raises(ToytreeError, match="finite and nonnegative"):
        probe.objective(trial)


def test_rate_scaled_overflow_rejected():
    """Check scaled-length validation before any unknown-site short circuit."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_nni_probe_numba import probe_value
    from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

    cache, _ = problem()
    local = next(cache.neighborhoods())
    value = -local.evaluate(local.start, False)[0] / cache.nsites
    probe = LocalProbeCache(local, local.start, value)
    data = list(probe.data[0])
    data[4] = np.array([np.finfo(float).max])
    data[12] = np.ones_like(data[12])
    assert np.isnan(probe_value(10.0, tuple(data)))


def test_unresolved_cached_derivatives_use_complete_checks(monkeypatch):
    """Retry unresolved cached probes using the unchanged complete verifier."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_nni as module
    from toytree.infer.src.search._sequence_nni_probes import LocalProbeCache

    cache, _ = problem()
    local = next(cache.neighborhoods())
    original = module.adaptive_derivative
    calls = {"cached": 0, "complete": 0}

    def unresolved(objective, *args, **kwargs):
        result = original(objective, *args, **kwargs)
        if isinstance(getattr(objective, "__self__", None), LocalProbeCache):
            calls["cached"] += 1
            result["converged"] = False
        else:
            calls["complete"] += 1
        return result

    monkeypatch.setattr(module, "adaptive_derivative", unresolved)
    lengths, score = local.fit(10, 500, 1e-6)
    np.testing.assert_allclose(score, local.evaluate(lengths, False)[0], atol=1e-9)
    assert calls == {"cached": 5, "complete": 5}


def test_bad_factor_baseline_uses_complete_scorer(monkeypatch):
    """Discard inconsistent factors while retaining the verified full baseline."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_nni_probes as module

    cache, _ = problem()
    local = next(cache.neighborhoods())
    value = -local.evaluate(local.start, False)[0] / cache.nsites
    monkeypatch.setattr(module, "probe_value", lambda *args: value + 0.001)
    probe = module.LocalProbeCache(local, local.start, value)
    assert probe.data == [None] * 5
    trial = local.start.copy()
    trial[0] += 0.01
    assert probe.objective(trial) == -local.evaluate(trial, False)[0] / cache.nsites

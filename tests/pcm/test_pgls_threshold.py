"""Independent partition enumeration and full-search bootstrap contracts."""

import importlib

import numpy as np
import pandas as pd
import pytest
from scipy.stats import multivariate_normal

import toytree
from toytree.utils import ToytreeError

MODULE = importlib.import_module("toytree.pcm.src.regression.pgls_threshold")


def fixture(n=18, seed=123):
    """Fixture."""
    tree = toytree.rtree.unittree(n, seed=17)
    incidence = np.zeros((n, tree.nnodes - 1))
    for tip in tree[:n]:
        node = tip
        while node.up is not None:
            incidence[tip.idx, node.idx] = np.sqrt(node.dist)
            node = node.up
    kernel = incidence @ incidence.T
    kernel /= np.diag(kernel).max()
    c = 0.7 * kernel + 0.3 * np.diag(np.diag(kernel))
    rng = np.random.default_rng(seed)
    t = rng.normal(size=n)
    y = np.column_stack((1 + t, -t)) + np.linalg.cholesky(c) @ rng.normal(size=(n, 2))
    frame = pd.DataFrame(dict(t=t, a=y[:, 0], b=y[:, 1]), index=tree.get_tip_labels())
    return tree, frame, c


def independent_fit(y, x, c):
    """Independent fit."""
    precision = np.linalg.inv(c)
    beta = np.linalg.solve(x.T @ precision @ x, x.T @ precision @ y)
    residual = y - x @ beta
    sigma = residual.T @ precision @ residual / len(x)
    likelihood = multivariate_normal.logpdf(residual.ravel(), cov=np.kron(c, sigma))
    return beta, sigma, likelihood


def test_every_partition_against_independent_dense_likelihood():
    """Every partition against independent dense likelihood."""
    tree, data, c = fixture()
    data["stage"] = np.arange(len(data)) % 3
    fit = tree.pcm.pgls_threshold(["a", "b"], "t", "~stage", data, lambda_=0.7)
    y = data[["a", "b"]].to_numpy()
    likelihoods = []
    for idx, row in fit.profile.iterrows():
        high = (data.t > row.lower).astype(float)
        x = np.column_stack((np.ones(len(data)), data.stage, high))
        beta, sigma, ll = independent_fit(y, x, c)
        likelihoods.append(ll)
        assert row.log_likelihood == pytest.approx(ll, abs=1e-9)
        if idx == fit.best_partition:
            np.testing.assert_allclose(fit.params, beta, atol=1e-11)
            np.testing.assert_allclose(fit.sigma, sigma, atol=1e-11)
    assert len(likelihoods) == len(data) - 9
    assert fit.best_partition == np.argmax(likelihoods)
    x = np.column_stack((np.ones(len(data)), data.stage, data.t))
    _, _, ll = independent_fit(y, x, c)
    assert fit.statistic == pytest.approx(2 * (max(likelihoods) - ll))


@pytest.mark.parametrize("lam", [0.0, 0.7, 1.0, None])
def test_fixed_partition_equivalence_and_labels(lam):
    """Fixed partition equivalence and labels."""
    tree, data, _ = fixture()
    fit = tree.pcm.pgls_threshold(["a", "b"], "t", data=data, lambda_=lam)
    data["step"] = (data.t > fit.cutoff).astype(float)
    explicit = tree.pcm.pgls_multivariate(["a", "b"], "~step", data, lambda_=lam)
    np.testing.assert_allclose(fit.params, explicit.params, atol=1e-8)
    assert fit.model_comparison.loc["step", "log_likelihood"] == pytest.approx(
        explicit.log_likelihood
    )
    shuffled = tree.pcm.pgls_threshold(
        ["b", "a"], "t", data=data.sample(frac=1, random_state=23), lambda_=lam
    )
    assert shuffled.threshold_interval == fit.threshold_interval
    np.testing.assert_allclose(shuffled.params[["a", "b"]], fit.params, atol=1e-7)


def test_bootstrap_replays_entire_search_independently():
    """Bootstrap replays entire search independently."""
    tree, data, c = fixture()
    fit = tree.pcm.pgls_threshold(["a", "b"], "t", data=data, lambda_=0.7)
    result = fit.compare_linear(nrep=7, seed=91)
    x = np.column_stack((np.ones(len(data)), data.t))
    y = data[["a", "b"]].to_numpy()
    beta, sigma, _ = independent_fit(y, x, c)
    rng = np.random.default_rng(91)
    expected = []
    for rep in range(7):
        ys = (
            x @ beta
            + np.linalg.cholesky(c)
            @ rng.normal(size=y.shape)
            @ np.linalg.cholesky(sigma).T
        )
        _, _, linear_ll = independent_fit(ys, x, c)
        step_ll = []
        for _, row in fit.profile.iterrows():
            xs = np.column_stack((np.ones(len(data)), data.t > row.lower))
            step_ll.append(independent_fit(ys, xs, c)[2])
        expected.append(2 * (max(step_ll) - linear_ll))
    np.testing.assert_allclose(result.replicates.statistic, expected, atol=1e-9)
    assert len(result.partitions) == 7 * len(fit.profile)
    assert (
        result.pvalue == (1 + np.count_nonzero(np.array(expected) >= fit.statistic)) / 8
    )
    assert result.replicates.best_partition.nunique() > 1


def test_free_lambda_is_refitted_in_every_bootstrap_candidate():
    """Free lambda is refitted in every bootstrap candidate."""
    tree, data, _ = fixture()
    fit = tree.pcm.pgls_threshold("a", "t", data=data)
    result = fit.compare_linear(nrep=3, seed=42)
    assert result.complete
    assert len(result.partitions) == 3 * len(fit.profile)
    assert result.partitions.lambda_.nunique() > 3


def test_ties_and_interval_convention():
    """Ties and interval convention."""
    tree, data, _ = fixture(20)
    data.t = np.repeat([0.0, 1.0, 2.0, 3.0], 5)
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0)
    assert list(fit.profile.n_low) == [5, 10, 15]
    lo, hi = fit.threshold_interval
    np.testing.assert_array_equal(fit.groups, data.t > lo)
    np.testing.assert_array_equal(fit.groups, data.t > np.nextafter(hi, lo))
    assert not np.array_equal(fit.groups, data.t > hi)


def test_negative_statistic_is_preserved():
    """Negative statistic is preserved."""
    tree, data, _ = fixture(30)
    data.a = 20 * data.t + np.random.default_rng(12).normal(size=30)
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0)
    assert fit.statistic < 0
    result = fit.compare_linear(nrep=3, seed=456)
    assert (result.replicates.statistic < 0).all()


def test_one_clade_separation_is_not_transition_count():
    """One clade separation is not transition count."""
    tree, data, _ = fixture(30)
    clade = next(n for n in tree if 5 <= len(n.get_leaves()) <= 15)
    high = np.isin(np.arange(30), [n.idx for n in clade.get_leaves()])
    data.t = np.where(high, 2.0, -2.0)
    data.a += 50 * high
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0.7)
    assert fit.diagnostics["one_clade_separation"]
    assert fit.profile.iloc[0].high_clades == (clade.idx,)


def test_failed_candidate_retained_and_observed_inference_blocked():
    """Failed candidate retained and observed inference blocked."""
    tree, data, _ = fixture()
    data["stage"] = (data.t > np.sort(data.t)[7]).astype(float)
    fit = tree.pcm.pgls_threshold("a", "t", "~stage", data, lambda_=0)
    assert not fit.complete
    failed = fit.profile[~fit.profile.success]
    assert len(failed) == 1
    assert "rank deficient" in failed.iloc[0].message
    with pytest.raises(ToytreeError, match="complete observed search"):
        fit.compare_linear(nrep=3)


def test_bootstrap_failure_does_not_reduce_denominator(monkeypatch):
    """Bootstrap failure does not reduce denominator."""
    tree, data, _ = fixture()
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0)
    original = MODULE._fit
    calls = 0

    def fail_once(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == 3:
            raise ToytreeError("injected failed candidate")
        return original(*args, **kwargs)

    monkeypatch.setattr(MODULE, "_fit", fail_once)
    result = fit.compare_linear(nrep=3, seed=43)
    assert not result.complete
    assert result.pvalue is result.mcse is None
    assert len(result.replicates) == 3
    assert len(result.partitions) == 3 * len(fit.profile)
    assert (~result.partitions.success).sum() == 1


@pytest.mark.parametrize(
    "kind",
    [
        "constant",
        "missing",
        "bool",
        "small",
        "intercept",
        "duplicate",
        "transform",
        "response",
        "group",
    ],
)
def test_input_contracts(kind):
    """Input contracts."""
    tree, data, _ = fixture()
    options = dict(responses="a", predictor="t", formula="~1", data=data, lambda_=0)
    if kind == "constant":
        data.t = 1
    if kind == "missing":
        data.loc[data.index[0], "t"] = np.nan
    if kind == "bool":
        data.t = data.t > 0
    if kind == "small":
        options["min_group_size"] = 10
    if kind == "intercept":
        options["formula"] = "~0+t"
    if kind == "duplicate":
        options["formula"] = "~t"
    if kind == "transform":
        options["formula"] = "~I(t**2)"
    if kind == "response":
        options["predictor"] = "a"
    if kind == "group":
        options["min_group_size"] = 4
    with pytest.raises(ToytreeError):
        tree.pcm.pgls_threshold(**options)


def test_adjacent_float_partition_representative():
    """Adjacent float partition representative."""
    a = np.finfo(float).max / 2
    b = np.nextafter(a, np.inf)
    frame = MODULE._partitions(np.repeat([a, b], 5), 5)
    assert a <= frame.cutoff.iloc[0] < b
    np.testing.assert_array_equal(
        np.repeat([a, b], 5) > frame.cutoff.iloc[0], [False] * 5 + [True] * 5
    )


def test_public_tables_and_input_mutations_do_not_change_bootstrap():
    """Public tables and input mutations do not change bootstrap."""
    tree, data, _ = fixture()
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0)
    first = fit.compare_linear(nrep=2, seed=7)
    data.iloc[:, :] = 0
    fit.params.iloc[:, :] = 200
    fit.profile.iloc[:, 0] = 0
    fit.linear_params.iloc[:, :] = 200
    fit.statistic = 200
    fit.diagnostics["observed_statistic"] = 200
    second = fit.compare_linear(nrep=2, seed=7)
    pd.testing.assert_frame_equal(first.replicates, second.replicates)
    assert first.pvalue == second.pvalue


def test_two_level_predictor_has_no_identifiable_shape_comparison():
    """Avoid a spurious shape p-value for equivalent two-level designs."""
    tree, data, _ = fixture(20)
    data.t = np.repeat([0.0, 1.0], 10)
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0)
    assert fit.complete
    assert abs(fit.statistic) < 1e-10
    with pytest.raises(ToytreeError, match="identical continuous and step"):
        fit.compare_linear(nrep=3)


def test_all_bootstrap_candidates_failed_profiles_are_retained(monkeypatch):
    """Retain complete attempted partition profiles even without any winner."""
    tree, data, _ = fixture()
    fit = tree.pcm.pgls_threshold("a", "t", data=data, lambda_=0)
    original = MODULE._fit

    def fail_steps(prepared, **kwargs):
        if prepared.columns[-1] == "step":
            raise ToytreeError("all step candidates failed")
        return original(prepared, **kwargs)

    monkeypatch.setattr(MODULE, "_fit", fail_steps)
    result = fit.compare_linear(nrep=2, seed=66)
    assert not result.complete and result.pvalue is None
    assert len(result.partitions) == 2 * len(fit.profile)
    assert not result.partitions.success.any()
    assert (result.replicates.candidates_attempted == len(fit.profile)).all()


def test_nonultrametric_scale_and_tree_preservation():
    """Respect original branch depths and leave the supplied tree unchanged."""
    tree, data, _ = fixture()
    tree[0]._dist *= 0.6
    before = tree.write()
    fit = tree.pcm.pgls_threshold(["a", "b"], "t", data=data, lambda_=0.7)
    scaled = tree.copy()
    for node in scaled:
        node._dist *= 8
    other = scaled.pcm.pgls_threshold(["a", "b"], "t", data=data, lambda_=0.7)
    assert tree.write() == before
    assert fit.statistic == pytest.approx(other.statistic, abs=1e-8)
    assert fit.threshold_interval == other.threshold_interval


def test_ordinary_import_keeps_optional_bayesian_backends_unloaded():
    """Resolve the public export to its owner without loading torch or Pyro."""
    import subprocess
    import sys

    source = (
        "import sys, toytree; "
        "from toytree.pcm.src.regression.pgls_threshold import pgls_threshold; "
        "assert toytree.pcm.pgls_threshold is pgls_threshold; "
        'assert "torch" not in sys.modules and "pyro" not in sys.modules'
    )
    subprocess.run([sys.executable, "-c", source], check=True)

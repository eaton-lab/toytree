"""Component equivalence and independent likelihood-bootstrap support checks."""

import warnings

import numpy as np
import pytest

import toytree
from toytree.infer.src.workflows import sequence_ml_workflow as module
from toytree.utils import ToytreeError


@pytest.fixture
def data():
    """Return a short named alignment with reproducible signal."""
    tree = toytree.tree("((a:.08,b:.15):.12,c:.2,d:.1);")
    return tree.pcm.simulate_sequence_alignment(300, seed=221, return_type="alignment")


@pytest.mark.parametrize("estimate", [False, True])
def test_explicit_components_and_rescore(data, estimate):
    """The wrapper preserves the exact component endpoint and fitted model."""
    model = toytree.infer.NucleotideModel("K80", kappa=2)
    options = {"fit_parameters": ("kappa",)} if estimate else {}
    before = data.to_numpy()
    result = toytree.infer.infer_likelihood_tree(
        data, model=model, fixed_parameters=() if estimate else "all", full=True
    )
    start = toytree.infer.infer_distance_tree(data)
    explicit = toytree.infer.search_sequence_tree_joint(
        start, data, model=model, full=True, **options
    )
    assert result["tree"].write() == explicit["tree"].write()
    assert result["summary"]["log_likelihood"] == explicit["log_likelihood"]
    score = toytree.infer.sequence_tree_loglikelihood(
        result["tree"],
        data,
        model=result["fitted_model"],
        rate_mixture=result["rate_mixture"],
    )
    assert score == pytest.approx(explicit["log_likelihood"], abs=1e-8)
    assert not result["summary"]["global_optimum_certified"]
    np.testing.assert_array_equal(before, data.to_numpy())


def test_bootstrap_explicit_resampling_and_primary_support(data):
    """Rebuild each seeded replicate and independently count its splits."""
    result = toytree.infer.infer_likelihood_tree(
        data, nreplicates=3, seed=19, full=True
    )
    boot = result["bootstrap"]
    rng = np.random.default_rng(19)
    for tree in boot["trees"]:
        columns = rng.integers(0, data.nsites, size=data.nsites)
        explicit = toytree.infer.infer_likelihood_tree(data.select_sites(columns))
        assert tree.write() == explicit.write()
    assert boot["n_successful"] == boot["support_denominator"] == 3
    assert not boot["support_conditional_on_success"]
    primary = result["search"]["tree"]
    assert result["tree"].get_topology_id() == primary.get_topology_id()
    assert [n.dist for n in result["tree"]] == [n.dist for n in primary]
    splits = [set(t.iter_bipartitions(type=tuple, sort=True)) for t in boot["trees"]]
    for node in result["tree"][result["tree"].ntips : -1]:
        below = tuple(sorted(node.get_leaf_names()))
        above = tuple(sorted(set(data.names) - set(below)))
        pair = (
            (below, above)
            if (len(below), below) < (len(above), above)
            else (above, below)
        )
        assert node.support == sum(pair in ss for ss in splits) / 3


@pytest.mark.parametrize("policy", ["exclude", "include"])
def test_incomplete_policy_and_undefined_support(data, policy):
    """Budget exhaustion never masquerades as a completed search."""
    with pytest.warns(UserWarning):
        report = toytree.infer.bootstrap_likelihood_tree(
            data,
            nreplicates=2,
            seed=19,
            search_kwargs={"max_cycles": 0},
            on_incomplete=policy,
            on_failure="report",
        )
    assert not report["replicates"].search_complete.any()
    assert report["support_denominator"] == (2 if policy == "include" else 0)
    assert (report["consensus"] is None) == (policy == "exclude")
    assert report["includes_incomplete"] == (policy == "include")
    if policy == "exclude":
        with pytest.raises(ToytreeError) as caught:
            toytree.infer.bootstrap_likelihood_tree(
                data, nreplicates=1, search_kwargs={"max_cycles": 0}
            )
        assert caught.value.diagnostics["n_failed"] == 1


def test_failure_keeps_draws_and_original_parameter_settings(data, monkeypatch):
    """A failing draw is not redrawn and fitted parameters never seed later draws."""
    calls = []
    real = module._run
    model = toytree.infer.NucleotideModel("K80", kappa=2)

    def fail(source, supplied, options):
        calls.append((source.to_numpy(), supplied.q_matrix.copy()))
        if len(calls) == 2:
            raise ToytreeError("injected failure")
        return real(source, supplied, options)

    monkeypatch.setattr(module, "_run", fail)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = module.bootstrap_likelihood_tree(
            data,
            model=model,

            seed=19,
            nreplicates=3,
            on_failure="report",
        )
    assert result["replicates"].success.tolist() == [True, False, True]
    assert result["support_denominator"] == 2
    rng = np.random.default_rng(19)
    for array, qmatrix in calls:
        columns = rng.integers(0, data.nsites, size=data.nsites)
        np.testing.assert_array_equal(array, data.to_numpy()[:, columns])
        np.testing.assert_array_equal(qmatrix, model.q_matrix)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"nreplicates": True},
        {"on_failure": "ignore"},
        {"on_incomplete": "ignore"},
        {"search_kwargs": {"tree": None}},
        {"search_kwargs": {"max_refits": 0}},
        {"search_kwargs": {"fit_parameters": ("kappa",)}},
        {"search_kwargs": {"fit_alpha": True}},
        {"search_kwargs": {"max_evaluations": -1}},
    ],
)
def test_bad_options_raise_before_bootstrapping(data, kwargs, monkeypatch):
    """Configuration mistakes must not be mistaken for failed data replicates."""

    def unexpected(*args, **options):
        pytest.fail("Numerical work began before validating options")

    monkeypatch.setattr(module, "_run", unexpected)
    with pytest.raises(ToytreeError):
        module.bootstrap_likelihood_tree(data, **kwargs)


def test_all_zero_start_is_explicitly_resolved():
    """A star from identical sequences gets a recorded binary starting resolution."""
    data = toytree.Alignment.from_string(
        ">a\nACGT\n>b\nACGT\n>c\nACGT\n>d\nACGT\n", format="fasta"
    )
    # The zero-length binary start is explicitly recorded, not hidden.
    with pytest.warns(UserWarning, match="resolved"):
        result = module.infer_likelihood_tree(data, full=True)
    assert result["resolved_start"]
    assert result["tree"].ntips == 4
    assert all(node.dist == 0 for node in result["tree"])


def test_numerical_failure_is_never_included(data, monkeypatch):
    """The include policy covers budget limits, not numerical-failure endpoints."""
    real = module._run

    def failed(*args):
        start, search, resolved = real(*args)
        search["stop_reason"] = "numerical_failure"
        search["complete"] = False
        search["errors"] = ["injected numerical failure"]
        return start, search, resolved

    monkeypatch.setattr(module, "_run", failed)
    with pytest.warns(UserWarning):
        result = module.bootstrap_likelihood_tree(
            data, nreplicates=2, on_incomplete="include", on_failure="report"
        )
    assert result["support_denominator"] == 0
    assert result["consensus"] is None
    assert not result["includes_incomplete"]
    assert result["replicates"].error.tolist() == ["injected numerical failure"] * 2


def test_primary_failure_is_not_suppressed(data, monkeypatch):
    """Bootstrap reporting cannot turn a failed primary fit into a result."""

    def failed(*args):
        raise ToytreeError("primary failed")

    monkeypatch.setattr(module, "_run", failed)
    with pytest.raises(ToytreeError, match="primary failed"):
        module.infer_likelihood_tree(
            data, nreplicates=2, on_failure="report", full=True
        )
    with pytest.raises(ToytreeError, match="full=True"):
        module.infer_likelihood_tree(data, nreplicates=2, on_failure="report")

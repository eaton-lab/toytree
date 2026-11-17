"""Private persistent search returns only independently verified checkpoints."""

import warnings

import numpy as np
import pytest

import toytree
from toytree.infer.src._shared._sequence_search_config import (
    SearchConfig,
    search_configuration,
)
from toytree.utils import ToytreeError

CONFIG = SearchConfig(
    pruning_backend="numba",
    nni_backend="numba",
    branch_backend="coordinate",
    nni_strategy="screen",
    nni_batching="compatible",
)


def dataset():
    """Use a reproducible perturbed start with strongly supported observations."""
    truth = toytree.rtree.unittree(8, seed=19).unroot()
    for node in truth[:-1]:
        node._dist *= 0.1
    alignment = truth.pcm.simulate_sequence_alignment(400, seed=44)
    return truth.mod.move_nni_n(n=2, seed=19, mode="walk"), alignment


def run(tree, alignment, **kwargs):
    """Run the private driver under an explicit accelerator policy."""
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_search import fast_search

    with search_configuration(CONFIG), warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return fast_search(tree, alignment, full=True, **kwargs)


def test_fast_search_certified_and_unchanged():
    """Check actual final likelihood, branch stationarity, and independent ownership."""
    tree, alignment = dataset()
    original = tree.write()
    result = run(tree, alignment)
    assert result["accepted_moves"] > 0
    assert result["full_refits"] == 2
    assert result["log_likelihood"] >= result["initial_log_likelihood"]
    assert result["fast_diagnostics"]["final_certification_passed"]
    assert not result["fast_diagnostics"]["returned_checkpoint"]
    actual = toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment)
    np.testing.assert_allclose(actual, result["log_likelihood"], atol=1e-8, rtol=0)
    solver = result["best_fit"]["solver"]
    assert solver["projected_gradient"] <= solver["optimality_tolerance"]
    assert tree.write() == original
    assert result["tree"] is not result["initial_fit"]["tree"]


def test_final_failure_returns_checkpoint(monkeypatch):
    """An uncertified exploratory endpoint never escapes as the search result."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_fast_search as module

    original = module.fit_sequence_tree
    calls = []

    def fail_final(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise ToytreeError("injected final fit failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "fit_sequence_tree", fail_final)
    tree, alignment = dataset()
    result = run(tree, alignment)
    assert len(calls) == result["full_refits"] == 2
    assert result["fast_diagnostics"]["returned_checkpoint"]
    assert result["log_likelihood"] == result["initial_log_likelihood"]
    assert result["tree"] is result["initial_fit"]["tree"]
    assert not result["search_complete"]
    assert result["accepted_moves"] == 0
    assert result["fast_diagnostics"]["intermediate_moves"] > 0
    assert not result["history"]["accepted"].any()


@pytest.mark.parametrize("budget", [1, 2])
def test_refit_budget_reserved(budget):
    """No exploratory work is started without room for final certification."""
    tree, alignment = dataset()
    result = run(tree, alignment, max_refits=budget)
    assert result["full_refits"] <= budget
    if budget == 1:
        assert result["proposals"] == 0
        assert result["stop_reason"] == "max_refits"
    else:
        assert result["accepted_moves"] > 0
        assert result["fast_diagnostics"]["final_certification_passed"]


def test_public_fixed_and_joint_routing():
    """Public fast calls retain certified return types and scoped configuration."""
    pytest.importorskip("numba")
    tree, alignment = dataset()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fixed = toytree.infer.search_sequence_tree(
            tree,
            alignment,
            search_mode="fast",
            full=True,
        )
        joint = toytree.infer.search_sequence_tree_joint(
            tree,
            alignment,
            search_mode="fast",
            full=True,
            max_cycles=2,
            max_refits=10,
        )
    for result in (fixed, joint):
        assert result["search_configuration"]["effective_mode"] == "fast"
        assert np.isfinite(result["log_likelihood"])
    assert any(s and "fast_diagnostics" in s for s in joint["searches"])


def test_audit_falls_back_explicitly():
    """An explicit audit is never silently replaced by a fast local screen."""
    tree, alignment = dataset()
    with pytest.warns(RuntimeWarning, match="audits"):
        result = toytree.infer.search_sequence_tree(
            tree,
            alignment,
            search_mode="fast",
            verify_neighbors=True,
            max_rounds=0,
            full=True,
        )
    assert result["search_configuration"]["effective_mode"] == "standard"
    assert result["search_configuration"]["fallback_reason"]


def test_workflow_options_forward_mode():
    """Workflow and bootstrap options retain the mode and reject misspellings."""
    from toytree.infer.src.workflows.sequence_ml_workflow import _options

    _, options, _ = _options("JC69", dict(search_mode="fast"))
    assert options["search_mode"] == "fast"
    with pytest.raises(ToytreeError, match="search_mode"):
        _options("JC69", dict(search_mode="faster"))


def test_driver_forwards_batch_compatibility(monkeypatch):
    """The driver's scheduler and transaction must use the same compatibility rule."""
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

    original = EdgeLikelihoodCache.trial_moves
    seen = []

    def checked(self, moves, **kwargs):
        assert kwargs.get("shared_flanks") is True
        seen.append(len(moves))
        return original(self, moves, **kwargs)

    monkeypatch.setattr(EdgeLikelihoodCache, "trial_moves", checked)
    tree, alignment = dataset()
    result = run(tree, alignment)
    assert seen
    assert not result["errors"]
    assert result["accepted_moves"] > 0


def test_outer_workflows_forward_mode():
    """Multi-start, perturbation, workflow, and bootstrap retain requested policy."""
    pytest.importorskip("numba")
    tree, alignment = dataset()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        multi = toytree.infer.search_sequence_tree_multistart(
            [tree],
            alignment,
            search_mode="fast",
            max_rounds=0,
            full=True,
        )
        perturb = toytree.infer.search_sequence_tree_perturb(
            tree,
            alignment,
            search_mode="fast",
            verify_neighbors=False,
            n_perturbations=0,
            max_rounds=0,
            full=True,
        )
        workflow = toytree.infer.infer_likelihood_tree(
            alignment,
            search_kwargs=dict(search_mode="fast", max_cycles=0),
            full=True,
        )
        bootstrap = toytree.infer.bootstrap_likelihood_tree(
            alignment,
            search_kwargs=dict(search_mode="fast", max_cycles=0),
            nreplicates=1,
            seed=19,
            on_failure="report",
            on_incomplete="include",
        )
    reports = [
        multi["results"][0],
        perturb["results"][0],
        workflow["search"],
        bootstrap["searches"][0],
    ]
    for result in reports:
        assert result["search_configuration"]["effective_mode"] == "fast"
    assert bootstrap["support_denominator"] == 1


def test_adaptive_allocation_explicit_fallback():
    """The separate resumable engine reports that it keeps its standard policy."""
    tree, alignment = dataset()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = toytree.infer.search_sequence_tree_perturb(
            tree,
            alignment,
            search_mode="fast",
            allocation="adaptive",
            n_perturbations=0,
            max_evaluations=0,
            full=True,
        )
    assert result["search_configuration"]["effective_mode"] == "standard"
    assert any("standard resumable" in str(w.message) for w in caught)


def test_exploration_buffers_released_before_final_fit(monkeypatch):
    """Final certification owns a tree, not the previous large likelihood caches."""
    import weakref

    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_fast_search as module

    contexts, caches, sweeps = [], [], []

    def tracked(factory, references):
        def create(*args, **kwargs):
            result = factory(*args, **kwargs)
            references.append(weakref.ref(result))
            return result

        return create

    monkeypatch.setattr(
        module, "_SequencePruning", tracked(module._SequencePruning, contexts)
    )
    monkeypatch.setattr(
        module, "EdgeLikelihoodCache", tracked(module.EdgeLikelihoodCache, caches)
    )
    monkeypatch.setattr(module, "CacheSweep", tracked(module.CacheSweep, sweeps))
    original_fit = module.fit_sequence_tree
    fits = []

    def check_lifetime(*args, **kwargs):
        fits.append(1)
        assert contexts and all(ref() is None for ref in contexts)
        if len(fits) > 1:
            assert caches and sweeps
            assert all(ref() is None for ref in caches + sweeps)
        return original_fit(*args, **kwargs)

    monkeypatch.setattr(module, "fit_sequence_tree", check_lifetime)
    tree, alignment = dataset()
    result = run(tree, alignment)
    assert len(fits) == 2
    assert result["accepted_moves"] > 0
    assert result["fast_diagnostics"]["final_certification_passed"]


def test_no_sweep_workspace_without_accepted_move(monkeypatch):
    """An empty improving-neighbor set does not allocate global sweep buffers."""
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_fast_search as module

    def unchanged(local, upper, incumbent):
        return local.start.copy(), incumbent, 1

    def forbidden(*args, **kwargs):
        raise AssertionError("No accepted move needs a sweep workspace")

    monkeypatch.setattr(module, "refine_local", unchanged)
    monkeypatch.setattr(module, "CacheSweep", forbidden)
    tree, alignment = dataset()
    result = run(tree, alignment)
    assert result["accepted_moves"] == 0
    assert result["full_refits"] == 1
    assert result["search_complete"]

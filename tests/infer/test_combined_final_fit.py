"""A combined final fit must never expose an uncertified exploratory tree."""

import warnings

import numpy as np
import pytest

import toytree
from toytree.utils import ToytreeError


def dataset():
    tree = toytree.rtree.unittree(8, seed=19).unroot()
    for node in tree[:-1]:
        node._dist *= 0.1
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    alignment = tree.pcm.simulate_sequence_alignment(400, model=model, seed=44)
    return tree.mod.move_nni_n(n=2, seed=19, mode="walk"), alignment, model


def run(tree, alignment, model, **kwargs):
    pytest.importorskip("numba")
    from toytree.infer.src.search.sequence_joint_search import (
        search_sequence_tree_joint,
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return search_sequence_tree_joint(
            tree,
            alignment,
            model=model,
            fit_parameters=("kappa", "base_frequencies"),
            search_mode="fast",
            full=True,
            max_cycles=4,
            **kwargs,
        )


def checked(result, alignment):
    fit = result["best_fit"]
    assert fit["solver"]["verification"]["passed"]
    actual = toytree.infer.sequence_tree_loglikelihood(
        fit["tree"],
        alignment,
        model=fit["fitted_model"],
        rate_mixture=fit["rate_mixture"],
    )
    np.testing.assert_allclose(actual, result["log_likelihood"], atol=1e-8, rtol=0)


def test_combined_fit_avoids_fixed_refit_and_preserves_inputs(monkeypatch):
    pytest.importorskip("numba")
    from toytree.infer.src.search import _sequence_fast_search as fast
    from toytree.infer.src.search import sequence_joint_search as joint

    original = joint.fit_sequence_tree
    calls = []

    def counted(*args, **kwargs):
        assert kwargs.get("fit_parameters") == ("kappa", "base_frequencies")
        calls.append(1)
        return original(*args, **kwargs)

    def forbidden(*args, **kwargs):
        pytest.fail("Combined path performed a redundant fixed-model fit.")

    monkeypatch.setattr(joint, "fit_sequence_tree", counted)
    monkeypatch.setattr(fast, "fit_sequence_tree", forbidden)
    tree, alignment, model = dataset()
    before = tree.write()
    result = run(tree, alignment, model)
    assert result["full_refits"] == len(calls)
    assert len(calls) >= 2
    assert result["log_likelihood"] >= result["initial_fit"]["log_likelihood"]
    checked(result, alignment)
    assert tree.write() == before
    for search in result["searches"]:
        if search is not None:
            assert search["best_fit"]["solver"]["verification"]["passed"]


@pytest.mark.parametrize("budget", [1, 2])
def test_combined_fit_respects_refit_budget(budget):
    tree, alignment, model = dataset()
    result = run(tree, alignment, model, max_refits=budget)
    assert result["full_refits"] <= budget
    checked(result, alignment)
    if budget == 1:
        assert result["proposals"] == 0


@pytest.mark.parametrize("failure", ["exception", "score_disagreement", "uncertified"])
def test_combined_fit_failure_returns_verified_checkpoint(monkeypatch, failure):
    from toytree.infer.src.search import sequence_joint_search as joint

    original = joint.fit_sequence_tree
    calls = []

    def fail_final(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2 and failure == "exception":
            raise ToytreeError("injected combined final fit failure")
        result = original(*args, **kwargs)
        if len(calls) == 2:
            if failure == "uncertified":
                result["solver"]["verification"]["passed"] = False
            else:
                result["log_likelihood"] += 1
        return result

    monkeypatch.setattr(joint, "fit_sequence_tree", fail_final)
    tree, alignment, model = dataset()
    result = run(tree, alignment, model)
    assert len(calls) == result["full_refits"] == 2
    assert result["errors"]
    assert not result["complete"]
    assert result["log_likelihood"] == result["initial_fit"]["log_likelihood"]
    assert result["searches"][0]["fast_diagnostics"]["returned_checkpoint"]
    checked(result, alignment)


def test_combined_fit_restores_missing_sites_once():
    tree, alignment, model = dataset()
    alignment = {
        name: "N" + sequence + "--" for name, sequence in alignment.to_dict().items()
    }
    result = run(tree, alignment, model)
    assert result["nsites"] == 403
    assert result["nsites_used"] == 400
    checked(result, alignment)
    for fit in result["parameter_fits"]:
        if fit is not None:
            values = np.asarray(fit["site_log_likelihoods"])
            assert len(values) == 403
            np.testing.assert_array_equal(values[[0, -2, -1]], 0)


def test_final_refitter_requires_verified_initial_fit():
    pytest.importorskip("numba")
    from toytree.infer.src.search._sequence_fast_search import fast_search

    tree, alignment, _ = dataset()
    with pytest.raises(ToytreeError, match="verified initial fit"):
        fast_search(tree, alignment, _final_refit=lambda *a, **k: {})

"""Best fully refitted NNI selection, partial work, and unchanged defaults."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from test_sequence_perturb import quiet

import toytree
from toytree.infer.src.search import sequence_search as production
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

# The unsuccessful strategy remains a tested experiment, not a public option.
spec = importlib.util.spec_from_file_location(
    "toytree.infer.src._experimental_search_test",
    Path(__file__).parents[2]
    / "validation/search_recovery/experimental_sequence_search.py",
)
module = importlib.util.module_from_spec(spec)
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, module)


@pytest.fixture(scope="module")
def example():
    """Provide a strongly resolved quartet with a deliberately wrong start."""
    truth = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = truth.pcm.simulate_sequence_alignment(
        500, seed=21, return_type="alignment"
    )
    wrong = toytree.tree("((a:.1,c:.15):.08,b:.2,d:.18);")
    return truth, wrong, alignment


def test_round_selects_best_full_refit(example):
    """Compare one round with independently materialized and fitted neighbors."""
    _, tree, alignment = example
    original = tree.write()
    initial = toytree.infer.fit_sequence_tree(tree, alignment, full=True)
    cache = EdgeLikelihoodCache(initial["tree"], alignment)
    candidates = [initial]
    for local in cache.neighborhoods():
        lengths, _ = local.fit(10, 500, 1e-6)
        candidates.append(
            toytree.infer.fit_sequence_tree(
                cache.materialize(local, lengths), alignment, full=True
            )
        )
    expected = max(candidates, key=lambda r: r["log_likelihood"])
    result = quiet(
        module.search_sequence_tree,
        tree,
        alignment,
        refit_all=True,
        max_rounds=1,
        full=True,
    )
    assert result["log_likelihood"] == pytest.approx(
        expected["log_likelihood"], abs=1e-7
    )
    assert result["tree"].get_topology_id() == expected["tree"].get_topology_id()
    assert result["full_refits"] == 3
    assert result["history"].refitted_log_likelihood.notna().all()
    assert result["accepted_moves"] <= 1
    assert tree.write() == original


@pytest.mark.parametrize("proposals", [0, 1, 2])
@pytest.mark.parametrize("refits", [1, 2, 3])
def test_partial_limits_do_not_certify(example, proposals, refits):
    """Only a complete nonimproving neighborhood certifies an endpoint."""
    tree, _, alignment = example
    result = quiet(
        module.search_sequence_tree,
        tree,
        alignment,
        refit_all=True,
        max_evaluations=proposals,
        max_refits=refits,
        full=True,
    )
    assert result["proposals"] <= proposals
    assert result["full_refits"] <= refits
    assert result["neighborhood_verified"] == (proposals == 2 and refits == 3)
    actual = toytree.infer.sequence_tree_loglikelihood(result["tree"], alignment)
    assert actual == pytest.approx(result["log_likelihood"], abs=1e-7)


def test_later_failure_keeps_best_refit(example, monkeypatch):
    """Retain an improving first candidate if the next full fit fails."""
    _, tree, alignment = example
    original = module.fit_sequence_tree
    calls = []

    def fail(*args, **kwargs):
        calls.append(1)
        if len(calls) == 3:
            raise toytree.utils.ToytreeError("injected later refit failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "fit_sequence_tree", fail)
    result = quiet(
        module.search_sequence_tree, tree, alignment, refit_all=True, full=True
    )
    assert result["stop_reason"] == "numerical_failure"
    assert not result["neighborhood_verified"]
    assert result["full_refits"] == 3
    assert result["log_likelihood"] > result["initial_log_likelihood"] + 1
    assert result["history"].accepted.sum() == 1


@pytest.mark.parametrize("value", [1, None, "yes", np.bool_(True)])
def test_invalid_refit_all(example, value):
    """Reject ambiguous flags rather than silently selecting a strategy."""
    with pytest.raises(toytree.utils.ToytreeError, match="refit_all"):
        module.search_sequence_tree(example[0], example[2], refit_all=value)


def test_default_matches_frozen_search(example):
    """Preserve the default algorithm and its ordered work history exactly."""
    path = (
        Path(__file__).parents[2]
        / "validation/search_recovery/reference_sequence_search.py"
    )
    spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._search_reference", path
    )
    ref = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, ref)
    _, tree, alignment = example
    before = quiet(ref.search_sequence_tree, tree, alignment, full=True)
    after = quiet(production.search_sequence_tree, tree, alignment, full=True)
    for key in [
        "log_likelihood",
        "proposals",
        "full_refits",
        "stop_reason",
        "accepted_moves",
    ]:
        assert before[key] == after[key]
    pd.testing.assert_frame_equal(before["history"], after["history"])

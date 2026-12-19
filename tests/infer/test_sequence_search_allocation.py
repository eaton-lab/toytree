"""Per-attempt work allocation without changing fixed-model search semantics."""

import warnings

import numpy as np
import pytest

import toytree
from toytree.infer.src.search import sequence_perturb as module
from toytree.utils import ToytreeError


@pytest.fixture(scope="module")
def example():
    """Simulate informative quartet observations."""
    tree = toytree.tree("((a:.1,b:.15):.18,c:.2,d:.18);")
    alignment = tree.pcm.simulate_sequence_alignment(
        300, seed=21, return_type="alignment"
    )
    return tree, alignment


def run(example, **kwargs):
    """Retain warnings in returned reports rather than pytest output."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return module.search_sequence_tree_perturb(
            *example, seed=12, full=True, **kwargs
        )


@pytest.mark.parametrize("kind", ["evaluations", "refits"])
def test_reserves_work_and_matches_independent_runs(example, kind):
    """Capped searches reach every requested restart with exact accounting."""
    controls = {f"max_{kind}_per_attempt": 1}
    result = run(
        example, n_perturbations=2, max_evaluations=6, max_refits=6, **controls
    )
    assert len(result["results"]) == 3
    assert not result["complete"]
    assert result["stop_reason"] == "attempts_finished"
    column = "proposals" if kind == "evaluations" else "full_refits"
    assert (result["attempts"][column] == 1).all()
    assert (result["attempts"].budget_scope == "attempt").all()
    assert result[column] == 3
    # Reproduce each adaptive walk from the accepted best, then compare exact
    # standalone searches under the allocated limits.
    best = None
    rng = np.random.default_rng(12)
    for index, observed in enumerate(result["results"]):
        candidate = example[0]
        if index:
            candidate = best["tree"].copy()
            for _ in range(3):
                neighbors = list(toytree.mod.iter_nni_n(candidate, order="sorted"))
                candidate = neighbors[int(rng.integers(len(neighbors)))]
        row = result["attempts"].loc[index]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            direct = toytree.infer.search_sequence_tree(
                candidate,
                example[1],
                verify_neighbors=True,
                max_rounds=20,
                max_evaluations=int(row.proposal_limit),
                max_refits=int(row.refit_limit),
                full=True,
            )
        assert observed["tree"].write() == direct["tree"].write()
        assert observed["log_likelihood"] == direct["log_likelihood"]
        if row.accepted:
            best = observed


def test_total_limit_overrides_cap(example):
    """A remaining total smaller than a per-run cap prevents overspending."""
    result = run(
        example,
        n_perturbations=5,
        max_evaluations=10,
        max_refits=3,
        max_refits_per_attempt=2,
    )
    assert result["full_refits"] == 3
    assert result["attempts"].refit_limit.tolist() == [2, 1]
    assert result["attempts"].budget_scope.tolist() == ["attempt", "total"]
    assert result["stop_reason"] == "max_refits"


def test_none_and_large_caps_preserve_previous_search(example):
    """Optional limits do not alter the old seeded behavior when not binding."""
    a = run(example, n_perturbations=1)
    b = run(
        example,
        n_perturbations=1,
        max_evaluations_per_attempt=1000,
        max_refits_per_attempt=200,
    )
    assert a["attempts"].equals(b["attempts"])
    assert a["tree"].write() == b["tree"].write()
    assert a["complete"] == b["complete"]


@pytest.mark.parametrize(
    "name", ["max_evaluations_per_attempt", "max_refits_per_attempt"]
)
@pytest.mark.parametrize("value", [0, -1, True, 1.5, np.nan, "2"])
def test_invalid_caps_before_work(example, monkeypatch, name, value):
    """Reject malformed caps before fitting or drawing random moves."""

    def unexpected(*args, **kwargs):
        pytest.fail("search ran before cap validation")

    monkeypatch.setattr(module, "search_sequence_tree", unexpected)
    with pytest.raises(ToytreeError, match=name):
        run(example, **{name: value})


def test_failed_attempt_consumes_one_reserved_fit(example, monkeypatch):
    """A failed restart leaves the remaining allocations available."""
    original = module.search_sequence_tree
    calls = []

    def fail(*args, **kwargs):
        calls.append(1)
        if len(calls) == 2:
            raise ToytreeError("injected fit failure")
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "search_sequence_tree", fail)
    result = run(example, n_perturbations=2, max_refits=3, max_refits_per_attempt=1)
    assert result["full_refits"] == 3
    assert len(result["results"]) == 3
    assert result["results"][1] is None
    assert result["attempts"].loc[1, "error"] == "injected fit failure"
    assert not result["attempts"].loc[1, "accepted"]
    assert (np.diff(result["attempts"].best_log_likelihood) >= 0).all()

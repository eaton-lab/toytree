"""Certified initial branch fits can be reused only by the private search path."""

# ruff: noqa: F811
import copy

import numpy as np
import pytest
from test_sequence_joint_search import example, run  # noqa: F401

from toytree.infer.src.search import sequence_joint_search as joint
from toytree.infer.src.search import sequence_search as search
from toytree.utils import ToytreeError


def test_private_initial_fit_ownership_and_zero_budget(example, monkeypatch):
    """A complete scan without improvement requires no new initial refit."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "first_verified")
    fitted = run(example)["best_fit"]
    kwargs = dict(
        model=fitted["fitted_model"],
        rate_mixture=fitted["rate_mixture"],
        max_refits=0,
        max_rounds=0,
        full=True,
        _initial_fit=fitted,
    )
    original = copy.deepcopy(fitted["tree"].write())
    with pytest.warns(RuntimeWarning):
        result = search._search_sequence_tree(fitted["tree"], example[1], **kwargs)
    assert result["full_refits"] == 0
    assert result["initial_fit"] is not fitted
    assert result["tree"] is not fitted["tree"]
    assert fitted["tree"].write() == original
    assert result["log_likelihood"] == fitted["log_likelihood"]
    with pytest.raises(ToytreeError, match="positive integer"):
        search.search_sequence_tree(fitted["tree"], example[1], max_refits=0)


@pytest.mark.parametrize("corruption", ["score", "nan", "certificate"])
def test_private_initial_fit_rejects_corruption(example, corruption):
    """Retain fresh scoring and require the original certificate."""
    fitted = run(example)["best_fit"]
    if corruption in ("score", "nan"):
        fitted["log_likelihood"] += 1 if corruption == "score" else np.nan
    else:
        fitted["solver"]["verification"]["passed"] = False
    with pytest.raises(ToytreeError):
        search._search_sequence_tree(
            fitted["tree"],
            example[1],
            model=fitted["fitted_model"],
            full=True,
            _initial_fit=fitted,
        )


def test_joint_avoids_initial_branch_calls(example, monkeypatch):
    """Charge actual fits and retain the verified endpoint after reuse."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "first_verified")
    original = joint._search_sequence_tree
    seeds = []

    def tracked(*args, **kwargs):
        seeds.append(kwargs["_initial_fit"])
        return original(*args, **kwargs)

    monkeypatch.setattr(joint, "_search_sequence_tree", tracked)
    result = run(example)
    assert seeds
    assert result["full_refits"] == result["history"].full_refits.sum()
    for seed, scan in zip(seeds, result["searches"]):
        assert scan["initial_fit"] is not seed
        np.testing.assert_allclose(
            scan["initial_log_likelihood"], seed["log_likelihood"], atol=1e-7, rtol=0
        )

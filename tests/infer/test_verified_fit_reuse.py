"""Reuse only unchanged certified first-start fits after complete searches."""

# Imported pytest fixtures are intentionally injected by parameter name.
# ruff: noqa: F811

import numpy as np
import pytest
from test_sequence_joint_search import example, run  # noqa: F401, F811

from toytree.infer.src.search import sequence_joint_search as module
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.verified_fit_reuse.reference').search_sequence_tree_joint


def test_reuse_and_work_accounting(example, monkeypatch):
    """Retain the endpoint and ownership while counting only actual refits."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "first_verified")
    tree, aln, model = example
    calls = []
    original = module.fit_sequence_tree

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(module, "fit_sequence_tree", counted)
    result = run(example, max_cycles=5, max_rounds=5)
    reused = result["history"].query("status == 'reused_verified'")
    assert len(reused) == 1
    assert reused.full_refits.sum() == 0
    assert result["full_refits"] == len(calls) + sum(
        s["full_refits"] for s in result["searches"] if s
    )
    assert len(result["parameter_fits"]) == len(calls) + 1
    a, b = result["parameter_fits"][-2:]
    assert a is not b and a["tree"] is not b["tree"]
    assert a["solver"] == b["solver"]
    expected = reference(
        tree,
        aln,
        model=model,
        fit_parameters=("kappa",),
        max_cycles=5,
        max_rounds=5,
        full=True,
    )
    assert expected["tree"].get_topology_id() == result["tree"].get_topology_id()
    np.testing.assert_allclose(
        expected["log_likelihood"], result["log_likelihood"], atol=1e-7, rtol=0
    )
    assert expected["full_refits"] == result["full_refits"] + 1 + len(
        result["searches"]
    )


@pytest.mark.parametrize("reason", ["all_starts", "incomplete", "uncertified"])
def test_ineligible_fit_is_not_reused(example, monkeypatch, reason):
    """Do not reuse across a different scheduling policy or missing certificate."""
    monkeypatch.setenv(
        "TOYTREE_JOINT_STARTS", "all" if reason == "all_starts" else "first_verified"
    )
    if reason == "uncertified":
        original = module.fit_sequence_tree

        def uncertified(*args, **kwargs):
            result = original(*args, **kwargs)
            result["solver"]["verification"]["passed"] = False
            return result

        monkeypatch.setattr(module, "fit_sequence_tree", uncertified)
    kwargs = dict(max_cycles=5, max_rounds=5)
    if reason == "incomplete":
        kwargs["max_evaluations"] = 1
    result = run(example, **kwargs)
    assert not (result["history"].status == "reused_verified").any()


def test_reused_fit_is_freshly_scored(example, monkeypatch):
    """A bad reused score must fail without damaging the verified incumbent."""
    monkeypatch.setenv("TOYTREE_JOINT_STARTS", "first_verified")
    original = module.copy.deepcopy
    original_search = module._search_sequence_tree
    in_search = False

    def scan(*args, **kwargs):
        nonlocal in_search
        in_search = True
        try:
            return original_search(*args, **kwargs)
        finally:
            in_search = False

    monkeypatch.setattr(module, "_search_sequence_tree", scan)

    def corrupt(value, *args, **kwargs):
        result = original(value, *args, **kwargs)
        if (
            not in_search
            and isinstance(value, dict)
            and {"tree", "fitted_model", "solver"} <= value.keys()
        ):
            result["log_likelihood"] += 1
        return result

    monkeypatch.setattr(module.copy, "deepcopy", corrupt)
    result = run(example, max_cycles=5, max_rounds=5)
    assert result["stop_reason"] == "numerical_failure"
    last = result["history"].iloc[-1]
    assert last.stage == "parameters" and last.full_refits == 0
    assert result["failure_diagnostics"][-1]["stage"] == "parameters"
    assert result["errors"]

"""Coordinate-domain and transition-band refinement for rare threshold proposals."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.research.threshold import _threshold_adaptive as adaptive
from validation.pcm_inference.threshold_adaptive_audit import star_reference

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research

AUDIT = json.loads(
    (
        Path(__file__).parents[2]
        / "validation/pcm_inference/results-pruning-posterior-stop-audit.json"
    ).read_text()
)


def stopped_model(index, units=1.0):
    """Reconstruct a recorded failed proposal without rerunning its sampler."""
    case = AUDIT["case"]
    tree = toytree.tree(case["newick"])
    for node in tree[:-1]:
        node._dist *= units
    tree._update()
    scale = np.sqrt(units)
    return ThresholdTreeModel(
        tree,
        pd.Series(case["observed"], dtype=float),
        3,
        thresholds=[0, np.exp(AUDIT["failures"][index]["logs"][0]) * scale],
        priors={
            "root_mean": case["priors"]["root_mean"] * scale,
            "root_sd": case["priors"]["root_sd"] * scale,
        },
    )


@pytest.mark.parametrize("index", [0, 1])
def test_recorded_proposal_expands_instead_of_stopping_at_order_limit(index):
    """Default work limits resolve proposals that exhausted the previous policy."""
    model = stopped_model(index)
    result = adaptive.adaptive_prune_threshold(model, max_seconds=10, max_memory_mb=256)
    assert result["stable"], result["reason"]
    expected = AUDIT["failures"][index]["refinements"][-1]["evaluations"][-1]
    assert result["result"].log_likelihood == pytest.approx(
        expected["log_likelihood"], abs=1e-6
    )
    assert (result["evaluations"].refinement == "expand_tail_after_order_limit").any()
    assert result["evaluations"].domain_resolved.sum() >= 2
    assert result["domain_change"]["passed"]


@pytest.mark.parametrize("gap", [20.0, 64.0])
def test_rare_star_matches_independent_likelihood_and_ancestral_target(gap):
    """Preliminary likelihoods guide expansion but never become accepted targets."""
    times = [0.6, 1.1, 1.8]
    model = ThresholdTreeModel(
        toytree.tree("(a:.6,b:1.1,c:1.8);"),
        pd.Series([0, 1, 2]),
        3,
        thresholds=[0, gap],
        priors={"root_mean": 0.3, "root_sd": 1.2},
    )
    result = adaptive.adaptive_prune_threshold(model, max_seconds=10)
    expected = star_reference(times, [0, 1, 2], [0, gap], mean=0.3, sd=1.2)
    assert result["stable"], result["reason"]
    assert result["result"].log_likelihood == pytest.approx(
        expected["log_likelihood"], abs=1e-6
    )
    row = result["result"].ancestral.iloc[0]
    assert row["mean"] == pytest.approx(expected["mean"], abs=1e-5)
    assert row["sd"] == pytest.approx(expected["sd"], abs=1e-5)
    np.testing.assert_allclose(
        row.probabilities, expected["probabilities"], atol=1e-6, rtol=0
    )


@pytest.mark.parametrize("units", [1e-4, 1e4])
def test_failed_proposal_refinement_is_equivariant_under_branch_units(units):
    """Use dimensionless tail controls without changing Brownian units."""
    original = adaptive.adaptive_prune_threshold(stopped_model(0), max_seconds=10)
    scaled = adaptive.adaptive_prune_threshold(stopped_model(0, units), max_seconds=10)
    assert original["stable"] and scaled["stable"]
    assert scaled["result"].log_likelihood == pytest.approx(
        original["result"].log_likelihood, abs=1e-8
    )
    np.testing.assert_allclose(
        scaled["result"].ancestral[["mean", "sd"]] / np.sqrt(units),
        original["result"].ancestral[["mean", "sd"]],
        atol=1e-8,
        rtol=0,
    )


def test_fallback_expansion_cannot_report_success_without_resolved_domains():
    """A finite wider-domain result cannot bypass the resolution or work gates."""
    model = stopped_model(0)
    for controls in ({"max_evaluations": 6}, {"max_tail_sd": 10.0}):
        result = adaptive.adaptive_prune_threshold(model, **controls)
        assert not result["stable"]
        assert result["status"] == "budget_exhausted"
        assert result["result"] is not None
        assert not result["result"].diagnostics["stable"]
        assert (
            result["evaluations"].refinement == "expand_tail_after_order_limit"
        ).any()


def test_saved_proposal_audit_uses_current_source_without_replaying_chains(
    tmp_path, monkeypatch
):
    """Reevaluate frozen proposals while retaining their original source record."""
    import sys

    from validation.pcm_inference import audit_threshold_pruning_posterior as audit

    source, output = tmp_path / "original.json", tmp_path / "revised.json"
    source.write_text(json.dumps(AUDIT))
    before = source.read_bytes()

    def forbidden(*args, **kwargs):
        raise AssertionError("Saved-proposal audit must not replay a chain")

    monkeypatch.setattr(audit.sampler, "sample_pruning_chains", forbidden)
    # This test checks saved-proposal correctness and provenance, not speed.
    # Keep the numerical work limits but allow CPU contention in a full suite.
    # Dedicated budget tests separately verify wall-clock stopping behavior.
    evaluate = audit.sampler.adaptive_prune_threshold

    def allow_shared_cpu(model, **controls):
        controls["max_seconds"] = 120
        return evaluate(model, **controls)

    monkeypatch.setattr(audit.sampler, "adaptive_prune_threshold", allow_shared_cpu)
    monkeypatch.setattr(
        sys,
        "argv",
        ["audit", "--saved-proposals", str(source), "--output", str(output)],
    )
    audit.main()
    report = json.loads(output.read_text())
    assert report["mode"] == "saved_proposals"
    assert report["previous_provenance"] == AUDIT["provenance"]
    assert report["replay_chain_diagnostics"] is None
    assert source.read_bytes() == before
    assert all(
        p["matches_wider_run"] for f in report["failures"] for p in f["refinements"]
    )

    monkeypatch.setattr(
        sys,
        "argv",
        ["audit", "--saved-proposals", str(source), "--output", str(source)],
    )
    with pytest.raises(ValueError, match="distinct output"):
        audit.main()


def test_resolvable_narrow_domain_is_retained_for_comparison():
    """Avoid forcing two expensive wide domains when the narrow one resolves."""
    times = [0.6, 1.1, 1.8] * 20
    states = [0, 1, 2] * 20
    tree = toytree.tree("(" + ",".join(f"t{i}:{t}" for i, t in enumerate(times)) + ");")
    model = ThresholdTreeModel(
        tree,
        pd.Series(states),
        3,
        thresholds=[0, 0.8],
        priors={"root_mean": 0.3, "root_sd": 1.2},
    )
    result = adaptive.adaptive_prune_threshold(model)
    assert result["stable"]
    rows = result["evaluations"]
    first = rows.loc[rows.domain_resolved].iloc[0]
    assert first.tail_sd == 8.0 and not first.tail_ok
    assert first.order < 32
    assert not (rows.refinement == "expand_tail_after_order_limit").any()
    expected = star_reference(times, states, [0, 0.8], mean=0.3, sd=1.2)
    assert result["result"].log_likelihood == pytest.approx(
        expected["log_likelihood"], abs=1e-6
    )

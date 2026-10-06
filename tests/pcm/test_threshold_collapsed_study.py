"""The research gate retains failures and compares precision, not raw estimator ESS."""

import copy

import pytest

from validation.pcm_inference.threshold_collapsed_study import (
    probability_ratio,
    summarize,
)

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def record(variant, ess, mcse):
    """Minimal fixed-order score records with one uncertain ancestral category."""
    estimator = dict(
        cpu_seconds=1,
        undefined=0,
        records=[dict(group=2, state=0, fixed=False, mcse_mean=mcse)],
    )
    return dict(
        task=dict(case=dict(id="case"), variant=variant),
        complete=True,
        converged=True,
        cpu_seconds=10,
        min_bulk_ess=ess,
        estimators={m: copy.deepcopy(estimator) for m in ("indicator", "conditional")},
    )


def test_efficiency_includes_estimation_cost_and_estimator_variance():
    """Half the MCSE at the same total CPU gives four times the efficiency."""
    a, b = record("gibbs", 400, 0.04), record("collapsed", 800, 0.02)
    assert probability_ratio(a, "conditional", b, "conditional")[
        "ratio"
    ] == pytest.approx(4)
    b["estimators"]["conditional"]["cpu_seconds"] = 34
    assert probability_ratio(a, "conditional", b, "conditional")[
        "ratio"
    ] == pytest.approx(1)


def test_gate_requires_coordinate_and_probability_improvement():
    """No promotion based on selected quantities or successful fits alone."""
    rows = [record("gibbs", 400, 0.02), record("collapsed", 800, 0.01)]
    assert summarize(rows)["qualifies_for_fresh_cohort"]
    for field, value in [
        ("complete", False),
        ("converged", False),
        ("min_bulk_ess", 200),
    ]:
        failed = copy.deepcopy(rows)
        failed[1][field] = value
        assert not summarize(failed)["qualifies_for_fresh_cohort"]
    failed = copy.deepcopy(rows)
    failed[1]["estimators"]["conditional"]["undefined"] = 1
    assert not summarize(failed)["qualifies_for_fresh_cohort"]
    failed[1]["estimators"]["conditional"]["undefined"] = 0
    failed[1]["estimators"]["conditional"]["records"][0]["mcse_mean"] = None
    assert not summarize(failed)["qualifies_for_fresh_cohort"]


def test_unavailable_probabilities_remain_unavailable():
    """An incomplete fit is retained rather than assigned an efficient zero error."""
    rows = [record("gibbs", 400, 0.02), record("collapsed", None, None)]
    rows[1]["complete"] = rows[1]["converged"] = False
    del rows[1]["estimators"]
    report = summarize(rows)
    assert len(report["fits"]) == 2
    assert report["pairs"][0]["collapsed_probability_efficiency"]["ratio"] is None
    assert not report["qualifies_for_fresh_cohort"]

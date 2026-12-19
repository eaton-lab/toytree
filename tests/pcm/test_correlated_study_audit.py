"""Independent checks for postprocessing failure counts and recovery weighting."""

import hashlib
import json
from copy import deepcopy

import numpy as np
import pytest

from validation.pcm_inference.analysis import audit_correlated as audit


def attempt(model, loglik, converged=True):
    """Build an inspectable candidate record with one unambiguous optimum."""
    best = dict(
        log_likelihood=loglik,
        converged=converged,
        log_rates=[0.0] * (4 if model == "independent" else 8),
    )
    return dict(
        model=model, log_likelihood=loglik, converged=converged, optimizer_starts=[best]
    )


def test_audit_rejects_a_false_success_label_for_the_best_start():
    """A lower successful candidate must not conceal a higher failed optimum."""
    independent = attempt("independent", -5)
    dependent = attempt("dependent", -4, False)
    dependent["optimizer_starts"].append(
        dict(log_likelihood=-4.1, converged=True, log_rates=[0.0] * 8)
    )
    assert audit.statistic_from_attempts([independent, dependent]) is None
    dependent["converged"] = True
    with pytest.raises(ValueError, match="inconsistent with its best start"):
        audit.statistic_from_attempts([independent, dependent])


def test_bootstrap_audit_reconstructs_null_and_failed_draw_bounds(tmp_path):
    """Use an explicit hand-built Q/mask and a nine-draw comparison example."""
    record = dict(
        task=dict(ntips=24),
        generating_prior=[0.25] * 4,
        attempts=[attempt("independent", -5), attempt("dependent", -4)],
        bootstrap=dict(
            nsims=9,
            failed=1,
            exceedances=1,
            pvalue=None,
            pvalue_bounds=[0.2, 0.3],
            observed_statistic=2.0,
        ),
    )
    q = np.array([[-2.0, 1, 1, 0], [1, -2, 0, 1], [1, 0, -2, 1], [0, 1, 1, -2]])
    mask = np.zeros((24, 2), dtype=bool)
    mask[[0, 11, 22], 1] = True
    fingerprint = hashlib.sha256(
        q.tobytes() + np.full(4, 0.25).tobytes() + mask.tobytes()
    ).hexdigest()
    assert audit.null_fingerprint(record) == fingerprint
    for index in range(9):
        likelihood = -3.0 if index == 0 else (-5.000001 if index == 1 else -5.0)
        statistic = 4.0 if index == 0 else (None if index == 1 else 0.0)
        draw = dict(
            index=index,
            statistic=statistic,
            null_fingerprint=fingerprint,
            attempts=[attempt("independent", -5), attempt("dependent", likelihood)],
        )
        (tmp_path / f"bootstrap-{index:03d}.json").write_text(json.dumps(draw))
    assert audit.audit_bootstrap(record, tmp_path) == 9
    altered = deepcopy(record)
    altered["bootstrap"]["pvalue_bounds"] = [0.2, 0.2]
    with pytest.raises(ValueError, match="dropped or misclassified"):
        audit.audit_bootstrap(altered, tmp_path)
    path = tmp_path / "bootstrap-000.json"
    draw = json.loads(path.read_text())
    draw["statistic"] = 6.0
    path.write_text(json.dumps(draw))
    with pytest.raises(ValueError, match="statistic disagrees"):
        audit.audit_bootstrap(record, tmp_path)


def test_shape_summary_retains_failures_and_distinguishes_node_weighting():
    """Unequal numbers of ancestors can reverse node- versus tree-weighted means."""
    first_node = dict(
        true_state=0, independent=[1.0, 0, 0, 0], dependent=[0.5, 0.5, 0, 0]
    )
    records = [
        dict(
            task=dict(ntips=24, replicate=0),
            nested_statistic_available=True,
            estimates=dict(dependent_delta_AIC=-2),
            ancestral=[first_node, first_node],
            bootstrap=dict(pvalue=0.2, pvalue_bounds=[0.2, 0.2], failed=0),
        ),
        dict(
            task=dict(ntips=24, replicate=1),
            nested_statistic_available=False,
            ancestral=[
                dict(true_state=3, independent=[0.25] * 4, dependent=[0.0, 0, 0, 1])
            ],
        ),
    ]
    result = audit.summarize(records)
    assert result["valid_comparisons"] == 1 and result["unresolved_comparisons"] == 1
    assert result["dependent_AIC_wins"] == 1
    assert result["bootstrap_selected"] == 2 and result["bootstrap_complete"] == 1
    assert result["bootstrap_missing_outer_results"] == 1
    assert result["bootstrap_definite_rejections"] == 0
    assert result["bootstrap_possible_rejections"] == 1
    assert result["independent_node_weighted_joint_brier"] == 0.25
    assert result["dependent_node_weighted_joint_brier"] == pytest.approx(1 / 3)
    assert result["dataset_mean_joint_brier_difference_D_minus_I"] == -0.125
    records[0]["ancestral"][0]["independent"] = [-0.1, 1.1, 0, 0]
    with pytest.raises(ValueError, match="Invalid joint ancestral"):
        audit.summarize(records)


def test_runtime_excludes_checkpointed_bootstrap_tasks():
    """A resumed bootstrap timer cannot represent total pipeline runtime."""
    records = [
        dict(task=dict(ntips=24, replicate=0), seconds=1000.0),
        dict(task=dict(ntips=24, replicate=2), seconds=10.0),
        dict(task=dict(ntips=24, replicate=3), seconds=1.0, error="fit failed"),
    ]
    timing = audit.summarize(records)["unbootstrapped_dataset_seconds"]
    assert timing == dict(n=1, median=10.0, minimum=10.0, maximum=10.0)

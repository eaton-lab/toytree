"""Independent targets, cached posterior scoring, and exact rejection bounds."""

import json
from pathlib import Path

import numpy as np
import pytest
from scipy.special import ndtr

from validation.pcm_inference import threshold_pruning_posterior_study as study
from validation.pcm_inference.research.threshold import (
    _threshold_pruning_sampler as sampler,
)
from validation.pcm_inference.run_validation import write_json
from validation.pcm_inference.threshold_pruning_posterior_reference import (
    integrate,
    reference,
)

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research


def test_fixed_root_reference_splits_category_discontinuity():
    """A fixed root's category probability has an analytic prior-only target."""
    case = dict(study.cases("one")[1], states=[-1, -1, -1])
    result = reference(case)
    probability = ndtr((np.log(case["root_fixed"]) + 0.5) / 0.5)
    np.testing.assert_allclose(
        result["target"]["probabilities"],
        [0, 1 - probability, probability],
        rtol=0,
        atol=1e-12,
    )
    assert max(result["changes"]) < 1e-10


def test_two_gap_target_matches_stored_independent_gauss_hermite_fixture():
    """Different quadrature constructions agree on the same posterior moments."""
    path = (
        Path(__file__).parents[2]
        / "validation/pcm_inference/fixtures/threshold_multigap_quadrature.json"
    )
    fixture = next(
        f for f in json.loads(path.read_text()) if f["case"]["name"] == "four_free_root"
    )
    expected = fixture["calculations"][-1]
    target = integrate(study.cases("multi")[0], order=64, root_order=64, tail_sd=10)
    assert target["evidence"] == pytest.approx(expected["evidence"], abs=2e-11)
    for name, mean in expected["means"].items():
        key = "ancestor" if name == "root_liability" else name
        assert target["means"][key] == pytest.approx(mean, abs=2e-8)
        assert target["seconds"][key] == pytest.approx(
            expected["variances"][name] + mean**2, abs=2e-8
        )


def test_exact_likelihood_bound_preserves_metropolis_trajectory(monkeypatch):
    """Compare lazy integration with full evaluation using the same proposals."""
    model, _ = study.make_model(study.cases("one")[0])
    controls = dict(nchains=2, nsteps=60, burnin=20, seed=483022)
    lazy = sampler.sample_pruning_chains(model, **controls)
    assert lazy.complete
    assert lazy.chain_diagnostics.likelihood_bound_rejections.sum() > 0
    original_prior, original_evaluate = sampler._log_prior, sampler._evaluate

    def full_evaluate(*args, **kwargs):
        # Only disable the screening bound. The evaluated posterior keeps the
        # actual prior, and the full evaluator resolves all sampled proposals.
        monkeypatch.setattr(sampler, "_log_prior", original_prior)
        try:
            return original_evaluate(*args, **kwargs)
        finally:
            monkeypatch.setattr(sampler, "_log_prior", lambda *a: np.inf)

    monkeypatch.setattr(sampler, "_log_prior", lambda *a: np.inf)
    monkeypatch.setattr(sampler, "_evaluate", full_evaluate)
    full = sampler.sample_pruning_chains(model, **controls)
    assert full.complete
    np.testing.assert_array_equal(lazy.log_gap_draws, full.log_gap_draws)
    np.testing.assert_array_equal(
        lazy.conditional_probabilities, full.conditional_probabilities
    )
    assert full.chain_diagnostics.likelihood_bound_rejections.sum() == 0
    assert (
        full.chain_diagnostics.inner_evaluations.sum()
        > lazy.chain_diagnostics.inner_evaluations.sum()
    )


def test_posterior_scoring_reuses_arrays_and_retains_missing_tasks(
    tmp_path, monkeypatch
):
    """No fitting or reference integration is allowed in the score-only stage."""
    case = study.cases("one")[0]
    task = dict(
        id="one/pruning",
        case=case,
        backend="pruning",
        seed=101,
        controls=dict(nchains=2, nsteps=40, burnin=20, thin=1),
        identity="saved-task",
        path=str(tmp_path / "task.json"),
    )
    assert study.evaluate_task(task)["complete"]
    target = reference(case)

    def forbidden(*args, **kwargs):
        raise AssertionError("Scoring must reuse saved fits and references")

    monkeypatch.setattr(study, "sample_pruning_chains", forbidden)
    monkeypatch.setattr(study, "reference", forbidden)
    assert study.evaluate_task(task)["cached"]
    missing = dict(task, id="missing/pruning", path=str(tmp_path / "missing.json"))
    manifest, output = tmp_path / "manifest.json", tmp_path / "report.json"
    write_json(
        manifest,
        dict(
            tasks=[task, missing],
            references={case["id"]: target},
            plan=study.PLAN,
            controls=task["controls"],
            provenance={},
        ),
    )
    report = study.score_manifest(manifest, output)
    assert report["summary"]["pruning"]["cases"] == 2
    assert report["summary"]["pruning"]["complete"] == 1
    assert not report["cases"][0]["converged"]
    assert report["cases"][1]["error"] == "missing task"
    json.dumps(report)

    # A forged flag cannot make constant parameter chains pass diagnostics.
    path = Path(task["path"])
    record = json.loads(path.read_text())
    record["converged"] = True
    with np.load(path.with_suffix(".npz")) as saved:
        arrays = {k: saved[k] for k in saved.files}
    arrays["logs"][:] = 0
    arrays["cuts"][:, :, 1] = 1
    np.savez_compressed(path.with_suffix(".npz"), **arrays)
    assert not study.score_task(task, record, target)["converged"]

    record["identity"] = "wrong"
    write_json(path, record)
    with pytest.raises(ValueError, match="identity mismatch"):
        study.score_manifest(manifest, output)
    record["identity"] = task["identity"]
    write_json(path, record)
    path.with_suffix(".npz").unlink()
    with pytest.raises(ValueError, match="arrays are missing"):
        study.evaluate_task(task)

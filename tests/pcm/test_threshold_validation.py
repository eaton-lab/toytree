"""Independent generator, saved-posterior scoring and cache contract checks."""

import hashlib

import numpy as np
import pytest

import toytree
from validation.pcm_inference.threshold_validation import (
    generate_threshold_case,
    score_threshold,
    threshold_task,
)


@pytest.mark.parametrize(
    "scenario",
    [
        "binary_sbc",
        "ordered_sbc",
        "ordered_rare",
        "ordered_absent",
        "prior_sensitivity",
        "missing_zero_sbc",
    ],
)
def test_independent_generator_preserves_units_and_zero_constraints(scenario):
    """Rescaling time and priors preserves states and scales latent truth exactly."""
    tree = toytree.tree("((a:.3,b:.8):.4,(c:.7,d:.5):.6);")
    base = generate_threshold_case(tree, 1.0, scenario, np.random.default_rng(7))
    scaled_tree = tree.copy()
    for node in scaled_tree[:-1]:
        node._dist *= 0.01
    scaled_tree._update()
    scaled = generate_threshold_case(
        scaled_tree, 0.01, scenario, np.random.default_rng(7)
    )
    np.testing.assert_array_equal(base["states"], scaled["states"])
    np.testing.assert_allclose(
        base["liabilities"] * 0.1, scaled["liabilities"], rtol=1e-13
    )
    np.testing.assert_allclose(base["cuts"] * 0.1, scaled["cuts"], rtol=1e-13)
    assert base["sbc"] == scenario.endswith("_sbc")
    if scenario == "missing_zero_sbc":
        assert base["tree"][0].dist == 0
        assert base["liabilities"][0] == base["liabilities"][base["tree"][0].up.idx]
        assert np.isnan(base["observed"][1])
        assert np.isfinite(base["observed"][tree.ntips])
    assert tree[0].dist == 0.3


def test_prior_generation_matches_independent_bm_moments():
    """SBC truth combines root-prior variance with shared path increments."""
    tree = toytree.tree("((a:.3,b:.8):.4,c:1.2);")
    rng = np.random.default_rng(192)
    samples = [
        generate_threshold_case(tree, 1.0, "ordered_sbc", rng) for _ in range(2000)
    ]
    values = np.array([v["liabilities"] for v in samples])
    assert abs(values[:, -1].mean()) < 6 * 2 / np.sqrt(len(samples))
    assert np.var(values[:, -1], ddof=1) == pytest.approx(4.0, rel=0.12)
    assert np.cov(values[:, 0], values[:, 1])[0, 1] == pytest.approx(4.4, rel=0.12)
    logs = np.log([v["cuts"][1] for v in samples])
    assert abs(logs.mean()) < 6 / np.sqrt(len(samples))
    assert np.var(logs, ddof=1) == pytest.approx(1.0, rel=0.12)


@pytest.mark.parametrize("scenario", ["ordered_sbc", "prior_sensitivity"])
def test_task_archives_draws_and_scores_without_refitting(
    tmp_path, monkeypatch, scenario
):
    """A saved task contains full posterior draws; scoring retains nonmixing fits."""
    tree = toytree.tree("((a:.3,b:.8):.4,c:1.2);")
    task = dict(
        path=str(tmp_path / "task.json"),
        id=f"threshold/{scenario}/0",
        threshold_sampling=dict(nchains=2, nsteps=40, burnin=0, thin=1),
    )
    result = threshold_task(tree, 1.0, scenario, np.random.default_rng(44), 927, task)
    result["task"] = task
    assert result["complete"] and not result["converged"]
    assert result["posterior"]["ancestral"]
    from pathlib import Path

    archive = Path(result["draw_archive"]["path"])
    assert (
        result["draw_archive"]["sha256"]
        == hashlib.sha256(archive.read_bytes()).hexdigest()
    )
    with np.load(archive) as data:
        assert data["group_liabilities"].shape[:2] == (2, 40)
        assert data["truth_liabilities"].shape == (tree.nnodes,)
        if scenario == "prior_sensitivity":
            assert "alternate_group_liabilities" in data
    if scenario == "ordered_sbc":
        assert result["posterior"]["sbc_ranks"]["root"]["nposterior"] == 2

    def forbidden(*args, **kwargs):
        pytest.fail("scoring attempted to fit")

    monkeypatch.setattr(toytree.pcm, "fit_discrete_threshold_mcmc", forbidden)
    scores = score_threshold([result, dict(error="failure", converged=False)])
    assert scores["n_tasks"] == 2 and scores["n_complete"] == 1
    assert scores["n_mixing_passed"] == 0
    assert scores["recovery"]["all_complete"]["root"]["n_datasets"] == 1
    assert scores["recovery"]["mixing_passed"]["root"]["n_datasets"] == 0
    if scenario == "prior_sensitivity":
        assert len(scores["prior_sensitivity"]) == 1
        assert not scores["prior_sensitivity"][0]["both_mixing_passed"]
    else:
        assert sum(scores["sbc"]["all_complete"]["root"]["rank_counts"]) == 1
        assert scores["sbc"]["mixing_passed"] == {}

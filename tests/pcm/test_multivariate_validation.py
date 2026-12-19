"""Independent checks for multivariate recovery study generation and scoring."""

import numpy as np
import pytest

import toytree
from validation.pcm_inference.multivariate_validation import (
    independent_realization,
    moment_scores,
    multivariate_task,
    scenario_parameters,
    score_multivariate,
)


def test_joint_coverage_is_not_the_product_of_marginal_coverage():
    """Opposite-sign residuals can miss a correlated ellipse despite small margins."""
    result = moment_scores([1.0, -1.0], [0.0, 0.0], [[1.0, 0.9], [0.9, 1.0]])
    assert result["marginal_covered"] == 2
    assert result["joint_covered"] == 0
    assert result["joint_rank"] == 2
    assert result["squared_error"] == 2
    assert moment_scores([0.0, 0.0], [0.0, 0.0], np.zeros((2, 2)))["joint_covered"] == 1
    assert moment_scores([0.1, 0.0], [0.0, 0.0], np.zeros((2, 2)))["joint_covered"] == 0
    unit = np.array([1e-7, 1e8])
    covariance = np.array([[1.0, 0.9], [0.9, 1.0]]) * unit[:, None] * unit[None, :]
    rescaled = moment_scores(np.array([1.0, -1.0]) * unit, [0.0, 0.0], covariance)
    assert rescaled["joint_covered"] == result["joint_covered"]
    assert rescaled["marginal_covered"] == result["marginal_covered"]


@pytest.mark.parametrize(
    "alpha, noisy",
    [([0.0, 0.0], False), ([0.0, 0.0], True), ([0.1, 1.2], False), ([0.1, 1.2], True)],
)
def test_independent_generator_oracle_matches_edge_path_conditioning(alpha, noisy):
    """Compare structural-equation oracle blocks with independently summed paths."""
    tree = toytree.tree("((a:.2,b:.6):.4,(c:.3,d:.8):.1,e:1.2);")
    alpha, root = np.asarray(alpha), np.array([0.2, -0.3])
    diffusion = np.array([[1.0, 0.3], [0.3, 0.8]])
    error = np.tile(np.diag([0.05, 0.1]) if noisy else np.zeros((2, 2)), (5, 1, 1))
    truth, observed, mean, covariance = independent_realization(
        tree, diffusion, alpha, root, error, np.random.default_rng(22)
    )
    # Numerical integration along the shared lineage supplies a separate oracle.
    from scipy.integrate import quad
    from scipy.linalg import block_diag

    paths, times = [], []
    for node in tree:
        path, time = {}, 0.0
        while node.up is not None:
            path[node.idx] = node.dist
            time += node.dist
            node = node.up
        paths.append(path)
        times.append(time)
    full = np.zeros((tree.nnodes * 2, tree.nnodes * 2))
    for u in range(tree.nnodes):
        for v in range(tree.nnodes):
            shared = sum(paths[u][edge] for edge in paths[u].keys() & paths[v].keys())
            for i in range(2):
                for j in range(2):
                    full[u * 2 + i, v * 2 + j] = (
                        diffusion[i, j]
                        * quad(
                            lambda t: np.exp(
                                -alpha[i] * (times[u] - t) - alpha[j] * (times[v] - t)
                            ),
                            0.0,
                            shared,
                        )[0]
                    )
    tip = full[:10, :10] + block_diag(*error)
    reference_mean = np.tile(root, tree.nnodes) + full[:, :10] @ np.linalg.solve(
        tip, (observed - root).ravel()
    )
    reference_cov = full - full[:, :10] @ np.linalg.solve(tip, full[:10])
    np.testing.assert_allclose(mean, reference_mean.reshape(-1, 2), atol=1e-13)
    for index in range(tree.nnodes):
        np.testing.assert_allclose(
            covariance[index],
            reference_cov[2 * index : 2 * index + 2, 2 * index : 2 * index + 2],
            atol=1e-13,
        )
    if not noisy:
        np.testing.assert_array_equal(observed, truth[:5])
    np.testing.assert_array_equal(truth[-1], root)


def test_study_task_retains_truth_and_scores_saved_predictions_only(monkeypatch):
    """Score a reproducible independent realization without any refitting calls."""
    tree = toytree.rtree.baltree(ntips=8, treeheight=1.0)
    kwargs = dict(
        tree=tree,
        units=1.0,
        scenario="BM",
        fit_seed=22,
        task={"replicate": 0},
        nstarts=1,
    )
    first = multivariate_task(rng=np.random.default_rng(22), **kwargs)
    second = multivariate_task(rng=np.random.default_rng(22), **kwargs)
    assert first["log_likelihood"] == second["log_likelihood"]
    assert first["observations"] == second["observations"]
    assert first["ancestral"] == second["ancestral"]
    assert first["converged"]
    first["shape"] = "balanced"

    def forbidden(*args, **kw):
        raise AssertionError("Scoring must not fit or generate new data")

    monkeypatch.setattr(type(tree.pcm), "fit_multivariate_continuous_ml", forbidden)
    monkeypatch.setattr(
        type(tree.pcm), "infer_ancestral_states_multivariate_continuous_ml", forbidden
    )
    failed = dict(converged=False, ancestral=[], shape="balanced")
    scores = score_multivariate([first, failed])
    assert scores["n_datasets"] == 2
    assert scores["n_with_output"] == scores["n_converged"] == 1
    assert scores["nonroot"]["fitted"]["n_nodes"] == tree.nnodes - tree.ntips - 1
    assert scores["root"]["oracle"]["joint_95_coverage"] == 1
    assert scores["root"]["fitted"]["joint_95_coverage"] == 0
    assert scores["by_shape"]["balanced"]["n_datasets"] == 2


def test_dimensions_and_correlation_are_crossed_with_tree_shape():
    """Confirmation design varies p/rho without conditioning on fitting success."""
    tree = toytree.rtree.baltree(ntips=64, treeheight=1.0)
    pairs = {shape: set() for shape in range(4)}
    for replicate in range(64):
        config = scenario_parameters(tree, 1.0, "OU_diagonal", replicate)
        pairs[replicate % 4].add((config["p"], config["rho"]))
    assert all(
        pair == {(2, 0.0), (2, 0.7), (3, 0.0), (3, 0.7)} for pair in pairs.values()
    )
    assert scenario_parameters(tree, 1.0, "BM_highdim", 0)["p"] == 16


def test_conditioning_failure_retains_the_completed_fit(monkeypatch):
    """An ASR failure preserves estimates and optimizer diagnostics for inspection."""
    tree = toytree.rtree.baltree(ntips=8, treeheight=1.0)

    # Load the lazy API before replacing its registered method, even in isolation.
    _ = tree.pcm.infer_ancestral_states_multivariate_continuous_ml

    def fail_conditioning(*args, **kwargs):
        raise RuntimeError("test conditional failure")

    monkeypatch.setattr(
        type(tree.pcm),
        "infer_ancestral_states_multivariate_continuous_ml",
        fail_conditioning,
    )
    record = multivariate_task(
        tree, 1.0, "BM", np.random.default_rng(22), 22, {"replicate": 0}, nstarts=1
    )
    assert record["converged"]
    assert np.isfinite(record["log_likelihood"])
    assert record["optimizer_starts"] and record["estimates"]
    assert record["ancestral"] == []
    assert record["reconstruction_error"] == "RuntimeError: test conditional failure"
    assert "after fitting" in record["error"]

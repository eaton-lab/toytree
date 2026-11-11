"""Threshold simulation contracts and independent Gaussian probability checks."""

import numpy as np
import pandas as pd
import pytest
from scipy.special import ndtr

import toytree
from toytree.pcm.src.threshold._threshold_model import category_indices, cutpoints
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Unequal tip depths and a shared internal branch distinguish covariance."""
    return toytree.tree("((a:0.3,b:0.5):0.7,c:1.0);")


def test_simulation_pairs_with_the_existing_brownian_generator(tree):
    """The public partner preserves BM draws and complete ordered label metadata."""
    result = tree.pcm.simulate_discrete_threshold_trait(
        [-0.4, 0.8],
        root_state=0.3,
        sigma2=0.8,
        state_labels=["large", "middle", "small"],
        name="size",
        seed=51,
    )
    brownian = tree.pcm.simulate_continuous_trait(
        "bm",
        params=0.8,
        root_state=0.3,
        seed=51,
    )
    np.testing.assert_array_equal(result.size_liability, brownian)
    expected = np.where(
        brownian < -0.4, "large", np.where(brownian < 0.8, "middle", "small")
    )
    np.testing.assert_array_equal(result["size"], expected)
    assert result.attrs["state_labels"] == ("large", "middle", "small")
    assert result.attrs["thresholds"] == (-0.4, 0.8)
    assert result.attrs["sigma2"] == 0.8
    assert list(result.index) == list(range(tree.nnodes))


def test_boundary_equalities_and_zero_diffusion_are_exact(tree):
    """Every cut belongs to its higher category; absent categories stay declared."""
    cuts = [-1.0, 0.0, 1.0]
    np.testing.assert_array_equal(
        category_indices([-2.0, -1.0, 0.0, 1.0, 2.0], cuts), [0, 1, 2, 3, 3]
    )
    for root, state in [(-1.0, 1), (0.0, 2), (1.0, 3)]:
        result = tree.pcm.simulate_discrete_threshold_trait(
            cuts, root_state=root, sigma2=0, seed=1
        )
        np.testing.assert_array_equal(result.X, state)
        np.testing.assert_array_equal(result.X_liability, root)
        assert result.attrs["state_labels"] == (0, 1, 2, 3)


def test_zero_edges_remain_exact_and_output_features_are_consistent():
    """Zero durations are preserved without epsilon or generated latent changes."""
    tree = toytree.tree("((a:0,b:0):0.5,c:0);")
    result = tree.pcm.simulate_discrete_threshold_trait([0], seed=13, inplace=True)
    for node in tree[:-1]:
        if node.dist == 0:
            assert (
                result.loc[node.idx, "X_liability"]
                == result.loc[node.up.idx, "X_liability"]
            )
            assert result.loc[node.idx, "X"] == result.loc[node.up.idx, "X"]
    np.testing.assert_array_equal(tree.get_node_data("X_liability"), result.X_liability)
    tips = tree.pcm.simulate_discrete_threshold_trait(
        [0], seed=13, inplace=True, tips_only=True
    )
    pd.testing.assert_frame_equal(tips, result.iloc[: tree.ntips])
    assert tree.get_node_data("X").iloc[tree.ntips :].isna().all()


def test_location_scale_standardization_preserves_categories(tree):
    """Same random increments prove the generator's stated inference conversion."""
    cuts = np.array([-2.0, 0.5, 3.0])
    original = tree.pcm.simulate_discrete_threshold_trait(
        cuts, root_state=0.6, sigma2=2.25, seed=4
    )
    standardized = tree.pcm.simulate_discrete_threshold_trait(
        (cuts - cuts[0]) / 1.5,
        root_state=(0.6 - cuts[0]) / 1.5,
        sigma2=1,
        seed=4,
    )
    np.testing.assert_allclose(
        (original.X_liability - cuts[0]) / 1.5, standardized.X_liability, atol=1e-15
    )
    np.testing.assert_array_equal(original.X, standardized.X)
    cutpoints((cuts - cuts[0]) / 1.5, nstates=4, standardized=True)
    with pytest.raises(ToytreeError, match="first threshold to zero"):
        cutpoints(cuts, nstates=4, standardized=True)


def test_generator_streams_are_reproducible_and_advance(tree):
    """Integer/SeedSequence streams repeat; supplied Generators advance in place."""
    method = tree.pcm.simulate_discrete_threshold_trait
    pd.testing.assert_frame_equal(
        method([0], seed=3), method([0], seed=np.random.SeedSequence(3))
    )
    generator = np.random.default_rng(3)
    first, second = method([0], seed=generator), method([0], seed=generator)
    pd.testing.assert_frame_equal(first, method([0], seed=3))
    assert not np.array_equal(first.X_liability, second.X_liability)


def test_frequencies_and_covariance_match_independent_gaussian_references(tree):
    """Check category probabilities and shared-path covariance with MC tolerances."""
    count = 2500
    generator = np.random.default_rng(8401)
    draws = np.array(
        [
            tree.pcm.simulate_discrete_threshold_trait(
                [-0.4, 0.8],
                root_state=0.3,
                sigma2=0.8,
                seed=generator,
            ).to_numpy()[: tree.ntips]
            for _ in range(count)
        ]
    )
    depths = np.array([1.0, 1.2, 1.0])
    bounds = ndtr((np.array([-0.4, 0.8])[:, None] - 0.3) / np.sqrt(0.8 * depths))
    probabilities = np.vstack([bounds[0], bounds[1] - bounds[0], 1 - bounds[1]]).T
    actual = np.array([(draws[:, :, 0] == state).mean(axis=0) for state in range(3)]).T
    assert np.all(
        np.abs(actual - probabilities)
        < 6 * np.sqrt(probabilities * (1 - probabilities) / count)
    )
    expected_covariance = 0.8 * np.array(
        [[1.0, 0.7, 0.0], [0.7, 1.2, 0.0], [0.0, 0.0, 1.0]]
    )
    actual_covariance = np.cov(draws[:, :, 1], rowvar=False, bias=True)
    variances = np.diag(expected_covariance)
    mc_sd = np.sqrt(
        (variances[:, None] * variances[None, :] + expected_covariance**2) / count
    )
    assert np.all(np.abs(actual_covariance - expected_covariance) < 6 * mc_sd)


@pytest.mark.parametrize(
    "cuts",
    [
        [],
        [0, 0],
        [1, 0],
        [0, np.nan],
        [0, np.inf],
        [[0, 1]],
        [0 + 0j, 1],
        [False, True],
        [0.0, True],
        ["0", "1"],
        None,
    ],
)
def test_invalid_cutpoints_are_rejected(tree, cuts):
    """Do not coerce ambiguous categorical or nonfinite cut definitions."""
    with pytest.raises(ToytreeError, match="threshold"):
        tree.pcm.simulate_discrete_threshold_trait(cuts)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"sigma2": -1},
        {"sigma2": np.inf},
        {"sigma2": True},
        {"root_state": np.nan},
        {"root_state": True},
        {"root_state": 1j},
        {"state_labels": ["a", "a"]},
        {"state_labels": ["a", 1]},
        {"state_labels": "ab"},
        {"state_labels": [False, True]},
        {"state_labels": ["a"]},
        {"name": "_dist"},
        {"name": "dist"},
        {"name": "copy"},
        {"name": ""},
        {"tips_only": 1},
        {"inplace": 0},
        {"seed": True},
        {"seed": -1},
    ],
)
def test_simulator_rejects_invalid_controls_before_mutation(tree, kwargs):
    """Numerical, identity and RNG errors leave the input tree unchanged."""
    original = tree.write()
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_discrete_threshold_trait([0], **kwargs)
    assert tree.write() == original


@pytest.mark.parametrize("length", [-1.0, np.inf, np.nan])
def test_invalid_branches_are_not_repaired(tree, length):
    """Reject the original branch rather than clamping or rescaling it."""
    tree[0]._dist = length
    with pytest.raises(ToytreeError, match="branch"):
        tree.pcm.simulate_discrete_threshold_trait([0])

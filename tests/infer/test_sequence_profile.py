"""Profiles are nuisance-refitted likelihoods, with honest failure reporting."""

import warnings

import numpy as np
import pandas as pd
import pytest
from numpy.testing import assert_allclose
from pandas.testing import assert_frame_equal
from scipy.optimize import brentq

import toytree
from toytree.infer import NucleotideModel, SiteRateMixture
from toytree.infer.src.likelihood import sequence_profile
from toytree.utils import ToytreeError


@pytest.fixture
def example():
    """Return a reproducible gamma alignment on a named four-tip topology."""
    tree = toytree.tree("((a:.15,b:.25):.15,c:.3,d:.2);")
    data = tree.pcm.simulate_sequence_alignment(
        800,
        rate_mixture=SiteRateMixture.discrete_gamma(0.5),
        seed=12,
        return_type="alignment",
    )
    return tree, data


@pytest.mark.parametrize(
    "grid",
    [
        [],
        [[1, 2]],
        [1, 1],
        [0, 1],
        [-1, 2],
        [np.nan, 1],
        [np.inf],
        [1j],
        ["1"],
        [True],
        None,
    ],
)
def test_invalid_grid(example, grid):
    """Reject malformed grids before any optimizations."""
    with pytest.raises(ToytreeError, match="alphas"):
        toytree.infer.profile_sequence_tree_alpha(*example, grid)


@pytest.mark.parametrize(
    "options",
    [
        {"ncategories": 1},
        {"ncategories": False},
        {"ncategories": 1.5},
        {"on_error": "ignore"},
        {"full": 1},
        {"fit_parameters": "kappa"},
        {"fit_parameters": None},
    ],
)
def test_invalid_options(example, options):
    """Reject malformed controls rather than silently changing their meaning."""
    with pytest.raises(ToytreeError):
        toytree.infer.profile_sequence_tree_alpha(*example, [0.2, 0.5, 2], **options)


def test_refits_match_explicit_calls_and_grid_order(example):
    """Refit lengths independently, preserve ownership, and report true deltas."""
    tree, data = example
    original = tree.write()
    raw = data.to_numpy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = toytree.infer.profile_sequence_tree_alpha(
            tree, data, [2, 0.5, 0.2], full=True
        )
        reverse = toytree.infer.profile_sequence_tree_alpha(tree, data, [0.2, 0.5, 2])
    assert isinstance(reverse, pd.DataFrame)
    assert_frame_equal(result["profile"].sort_index(), reverse.sort_index())
    assert result["profile"].index.tolist() == [2, 0.5, 0.2]
    for alpha, fitted in zip([2, 0.5, 0.2], result["fits"]):
        direct = toytree.infer.fit_sequence_tree(
            tree, data, rate_mixture=SiteRateMixture.discrete_gamma(alpha), full=True
        )
        assert_allclose(fitted["log_likelihood"], direct["log_likelihood"], atol=1e-10)
        assert fitted["tree"].write() == direct["tree"].write()
        fixed_score = toytree.infer.sequence_tree_loglikelihood(
            tree, data, rate_mixture=SiteRateMixture.discrete_gamma(alpha)
        )
        assert fitted["log_likelihood"] >= fixed_score - 1e-9
    assert_allclose(
        result["profile"].delta_log_likelihood,
        result["profile"].log_likelihood.max() - result["profile"].log_likelihood,
    )
    assert (
        result["best_fit"]["log_likelihood"] == result["profile"].log_likelihood.max()
    )
    assert result["complete"]
    assert tree.write() == original
    assert_allclose(raw.view("uint8"), data.to_numpy().view("uint8"))


def test_two_tip_profile_matches_exact_binomial_optimum():
    """JC69 mismatch fractions identify distance transforms, not shape separately."""
    tree = toytree.tree("(a:.1,b:.2);")
    tree.treenode._dist = 4
    # Exactly 20% mismatches gives an independently calculable likelihood maximum.
    data = toytree.Alignment.from_string(
        ">a\n" + "A" * 100 + "\n>b\n" + "A" * 80 + "C" * 20 + "\n"
    )
    grid = [0.1, 0.5, 1, 10]
    with pytest.warns(UserWarning, match="numerically flat"):
        profile = toytree.infer.profile_sequence_tree_alpha(
            tree, data, grid, tol=1e-9, full=True
        )
    expected = 80 * np.log(0.8 / 4) + 20 * np.log(0.2 / 12)
    assert_allclose(profile["profile"].log_likelihood, expected, atol=1e-8, rtol=0)
    assert profile["flat_profile"] and profile["best_at_grid_boundary"]
    for alpha, fit in zip(grid, profile["fits"]):
        mix = SiteRateMixture.discrete_gamma(alpha)

        def mismatch(distance):
            return (
                0.75
                * (
                    1
                    - np.dot(
                        mix.weights, np.exp(-4 * np.array(mix.rates) * distance / 3)
                    )
                )
                - 0.2
            )

        distance = brentq(mismatch, 0, 10)
        assert_allclose(
            fit["tree"].distance.get_node_distance("a", "b"), distance, atol=2e-6
        )
        assert fit["tree"].treenode.dist == 4


def test_selected_parameters_are_refitted_at_every_point(example):
    """Generator selections are frozen and nuisance estimates can change."""
    tree, data = example
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = toytree.infer.profile_sequence_tree_alpha(
            tree,
            data,
            [0.3, 1],
            model=NucleotideModel("K80", kappa=2),
            fit_parameters=(p for p in ["kappa"]),
            full=True,
        )
    for fit in result["fits"]:
        assert fit["parameters"].loc["kappa", "estimated"]
        assert not fit["parameters"].loc["alpha", "estimated"]
    assert (
        result["fits"][0]["parameters"].loc["kappa", "fitted"]
        != result["fits"][1]["parameters"].loc["kappa", "fitted"]
    )


def test_partial_failures_and_warning_retention(example, monkeypatch):
    """Failed rows remain NaN; captured warnings are visible in the result."""
    actual = sequence_profile.fit_sequence_tree

    def fail_one(*args, **kwargs):
        if kwargs["rate_mixture"].alpha == 0.5:
            raise ToytreeError("deliberate failed verification")
        warnings.warn("retained fit warning", UserWarning)
        return actual(*args, **kwargs)

    monkeypatch.setattr(sequence_profile, "fit_sequence_tree", fail_one)
    with pytest.warns(UserWarning, match="1 failed fits") as caught:
        result = sequence_profile.profile_sequence_tree_alpha(
            *example, [0.2, 0.5, 2], on_error="record", full=True
        )
    assert len(caught) == 1
    row = result["profile"].loc[0.5]
    assert (
        not row.success
        and np.isnan(row.log_likelihood)
        and np.isnan(row.delta_log_likelihood)
    )
    assert result["fits"][1] is None
    assert not result["complete"]
    assert "deliberate" in row.error
    assert "retained fit warning" in result["profile"].loc[0.2, "warnings"]
    assert result["best_alpha"] != 0.5
    with pytest.raises(ToytreeError, match="alpha=0.5"):
        sequence_profile.profile_sequence_tree_alpha(*example, [0.5, 0.2])
    with pytest.raises(ToytreeError, match="All gamma profile fits failed"):
        sequence_profile.profile_sequence_tree_alpha(*example, [0.5], on_error="record")


def test_grid_boundary_and_singleton(example):
    """Grid endpoints are distinct from optimizer boundaries and flat profiles."""
    with pytest.warns(UserWarning, match="grid boundary"):
        result = toytree.infer.profile_sequence_tree_alpha(*example, [0.5], full=True)
    assert result["complete"] and not result["flat_profile"]
    assert result["best_at_grid_boundary"]


def test_profile_matches_phangorn_fixture():
    """Match independent length optimization at each supplied shape."""
    import json
    from pathlib import Path

    path = Path(__file__).parents[2] / "validation/gamma_profiles/references.json"
    ref = json.loads(path.read_text())
    tree = toytree.tree(ref["tree"])
    profile = toytree.infer.profile_sequence_tree_alpha(
        tree,
        ref["alignment"],
        [r["alpha"] for r in ref["profiles"]],
        tol=1e-9,
        full=True,
    )
    for fit, expected in zip(profile["fits"], ref["profiles"]):
        assert_allclose(
            fit["log_likelihood"], expected["log_likelihood"], rtol=0, atol=2e-5
        )
        other = toytree.tree(expected["newick"])
        for a in tree.get_tip_labels():
            for b in tree.get_tip_labels():
                assert_allclose(
                    fit["tree"].distance.get_node_distance(a, b),
                    other.distance.get_node_distance(a, b),
                    rtol=0,
                    atol=3e-4,
                )

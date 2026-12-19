"""Simulation records, atomic inputs, and finite arithmetic beyond ordinary fixtures."""

import copy
import inspect

import numpy as np
import pytest

import toytree
from toytree.rtree._src.rates import RATE_FEATURES
from toytree.utils import ToytreeError


def portable(tree, **kwargs):
    """Portable."""
    return tree.write(
        features=set(tree.features) - {"idx", "height"}, include_metadata=True, **kwargs
    )


@pytest.mark.parametrize(
    "model,kwargs",
    [
        ("strict", {}),
        ("discrete", {"category_rates": [0.2, 2], "category_weights": [0.25, 0.75]}),
        ("uncorrelated_lognormal", {"sigma": 0.5}),
        ("autocorrelated_lognormal", {"sigma": 0.5}),
    ],
)
@pytest.mark.parametrize("stem", [0, 0.5])
@pytest.mark.parametrize("nexus", [False, True])
def test_owned_values_and_metadata_roundtrip(model, kwargs, stem, nexus):
    """Owned values and metadata roundtrip."""
    tree = toytree.tree("((a:1,b:0):1,c:2);")
    tree.treenode._dist = stem
    tree[0].sparse = (None, -0.0, 2**70)
    tree = tree.set_node_data(
        "group",
        {0: "02"},
        metadata={"type": "categorical", "state_labels": ["02", "01"]},
    )
    before = portable(tree)
    result = toytree.rtree.simulate_branch_rates(tree, model, seed=12, **kwargs)
    generated = set(RATE_FEATURES[:3])
    if model == "discrete":
        generated.add("rate_category")
        meta = result.feature_metadata["rate_category"]
        assert meta["type"] == "categorical"
        assert meta["state_labels"] == (0, 1)
        assert all(type(i) is int for i in meta["state_labels"])
        assert meta["notes"]["category_rates"] == [0.2, 2.0]
        assert meta["notes"]["category_weights"] == [0.25, 0.75]
        assert (result[-1].rate_category is None) == (stem == 0)
    if model == "autocorrelated_lognormal":
        generated.update(("start_rate", "end_rate"))
        assert "original" in result.feature_metadata["start_rate"]["notes"]["direction"]
    assert generated <= result.edge_features
    assert result.feature_metadata["group"] == tree.feature_metadata["group"]
    assert portable(tree) == before
    for node in result:
        assert node.dist == node.expected_substitutions == node.time * node.rate
    for _ in range(2):
        recovered = toytree.tree(portable(result, nexus=nexus))
        assert recovered.feature_metadata == result.feature_metadata
        for old, new in zip(
            result.traverse("preorder"), recovered.traverse("preorder")
        ):
            assert old.name == new.name and old.dist == new.dist
            assert len(old.children) == len(new.children)
            for name in generated | {"group", "sparse"}:
                assert hasattr(old, name) == hasattr(new, name)
                if hasattr(old, name):
                    assert getattr(old, name) == getattr(new, name)
                    assert type(getattr(old, name)) is type(getattr(new, name))
        result = recovered


@pytest.mark.parametrize("feature", RATE_FEATURES)
@pytest.mark.parametrize("metadata_only", [False, True])
def test_collisions_precede_random_sampling(feature, metadata_only):
    """Collisions precede random sampling."""
    tree = toytree.tree("(a:1,b:1);")
    if metadata_only:
        tree._feature_metadata[feature] = {
            "association": "edge",
            "notes": {"source": "original"},
        }
    else:
        setattr(tree[0], feature, None)
    rng = np.random.default_rng(2)
    state = copy.deepcopy(rng.bit_generator.state)
    before = copy.deepcopy(tree[0].__dict__)
    with pytest.raises(ToytreeError, match="collisions"):
        toytree.rtree.simulate_branch_rates(
            tree, "uncorrelated_lognormal", sigma=1, seed=rng
        )
    assert rng.bit_generator.state == state
    # Compare the attributes relevant to this operation, without object-graph identity.
    assert hasattr(tree[0], feature) == (not metadata_only)
    if not metadata_only:
        assert getattr(tree[0], feature) is before[feature] is None


def test_prefix_and_overwrite_remove_stale_fields_only_in_namespace():
    """Prefix and overwrite remove stale fields only in namespace."""
    tree = toytree.rtree.unittree(4, seed=2)
    old = toytree.rtree.simulate_branch_rates(
        tree, "autocorrelated_lognormal", sigma=0.4, seed=8
    )
    original = portable(old)
    prefixed = toytree.rtree.simulate_branch_rates(
        old, "strict", prefix="trial", mean_rate=2
    )
    assert all(n.trial_time == old[n.idx].dist for n in prefixed)
    assert all(n.rate == old[n.idx].rate for n in prefixed)
    assert {
        "trial_rate",
        "trial_time",
        "trial_expected_substitutions",
    } <= prefixed.edge_features
    replaced = toytree.rtree.simulate_branch_rates(
        old, "strict", overwrite_features=np.bool_(True)
    )
    assert "start_rate" not in replaced.features
    assert "end_rate" not in replaced.feature_metadata
    assert "end_rate" not in replaced.edge_features
    assert all(n.time == old[n.idx].dist for n in replaced)
    assert portable(old) == original
    discrete = toytree.rtree.simulate_branch_rates(
        tree, "discrete", category_rates=[1, 2]
    )
    replaced = toytree.rtree.simulate_branch_rates(
        discrete, "strict", overwrite_features=True
    )
    assert "rate_category" not in replaced.features
    assert "rate_category" not in replaced.feature_metadata


@pytest.mark.parametrize(
    "options",
    [
        {"prefix": ""},
        {"prefix": "_private"},
        {"prefix": "a b"},
        {"prefix": 2},
        {"overwrite_features": 1},
        {"overwrite_features": "yes"},
        {"mean_rate": True},
        {"mean_rate": np.bool_(True)},
    ],
)
def test_invalid_options_do_not_consume_generator(options):
    """Invalid options do not consume generator."""
    rng = np.random.default_rng(1)
    before = copy.deepcopy(rng.bit_generator.state)
    with pytest.raises(ToytreeError):
        toytree.rtree.simulate_branch_rates(
            toytree.tree("(a:1,b:1);"), "strict", seed=rng, **options
        )
    assert rng.bit_generator.state == before


@pytest.mark.parametrize(
    "model,options,length",
    [
        ("strict", {"mean_rate": 1e308}, 2),
        ("strict", {"mean_rate": 1e-300}, 1e-300),
        ("uncorrelated_lognormal", {"sigma": 1e308}, 1),
        ("uncorrelated_lognormal", {"sigma": 1000}, 1),
        ("autocorrelated_lognormal", {"sigma": 1e308}, 1),
        ("autocorrelated_lognormal", {"sigma": 1000}, 1),
    ],
)
def test_numeric_failure_leaves_input_unchanged(model, options, length):
    """Numeric failure leaves input unchanged."""
    tree = toytree.tree(f"(a:{length},b:{length});")
    before = portable(tree)
    with pytest.raises(ToytreeError, match="precision|rescale|finite|underflow"):
        toytree.rtree.simulate_branch_rates(tree, model, seed=4, **options)
    assert portable(tree) == before


def test_zero_duration_and_small_representable_lengths():
    """Zero duration and small representable lengths."""
    tree = toytree.tree("(a:0,b:1e-300);")
    result = toytree.rtree.simulate_branch_rates(tree, "strict", mean_rate=0.5)
    assert result[0].dist == 0
    assert result[1].dist == 5e-301


def test_edge_repolarization_uses_saved_ownership():
    """Edge repolarization uses saved ownership."""
    tree = toytree.tree("(a:1,(b:2,c:3):4,d:5);")
    result = toytree.rtree.simulate_branch_rates(
        tree, "uncorrelated_lognormal", sigma=0.5, seed=7
    )
    original = result.get_mrca_node("b", "c")
    rooted = toytree.tree(portable(result)).root("b")
    moved = rooted.get_mrca_node("a", "d")
    for feature in RATE_FEATURES[:3]:
        assert getattr(moved, feature) == getattr(original, feature)
    assert rooted.feature_metadata == result.feature_metadata


@pytest.mark.parametrize(
    "function,kwargs",
    [
        (
            "birth_death_process",
            {"birth_rate": 1e308, "death_rate": 1e308, "stop_ntips": 4},
        ),
        ("birth_death_process", {"birth_rate": 1e-320, "stop_ntips": 4}),
        ("coalescent_tree", {"nsample": 2, "Ne": 1e308, "ploidy": 1e308}),
        ("coalescent_tree", {"nsample": 2, "Ne": 1e-300, "ploidy": 1e-300}),
        ("unittree", {"ntips": 10, "treeheight": np.nextafter(0.0, 1.0)}),
    ],
)
def test_time_model_precision_errors(function, kwargs):
    """Time model precision errors."""
    with pytest.raises(ToytreeError, match="precision|rescale|finite|positive"):
        getattr(toytree.rtree, function)(seed=1, **kwargs)


def test_conditioned_tiny_ages_and_coalescent_intermediate_overflow():
    """Conditioned tiny ages and coalescent intermediate overflow."""
    tree = toytree.rtree.birth_death_conditioned_tree(10, crown_age=1e-100, seed=1)
    assert np.isfinite([n.dist for n in tree]).all()
    assert all(n.dist > 0 for n in tree[:-1])
    assert tree.treenode.height == pytest.approx(1e-100, rel=1e-12, abs=0)
    tree = toytree.rtree.coalescent_tree(2, Ne=1e308, ploidy=1, seed=2)
    assert np.isfinite(tree.treenode.height)


def test_process_status_is_node_owned_boolean():
    """Process status is node owned boolean."""
    result = toytree.rtree.birth_death_process(stop_ntips=5, seed=3)
    for tree in (result.complete_tree, result.reconstructed_tree):
        for feature in ("extant", "extinct"):
            assert tree.feature_metadata[feature]["association"] == "node"
            assert feature not in tree.edge_features
            assert all(type(getattr(n, feature)) is bool for n in tree[: tree.ntips])


def test_discovery_defaults_match_public_signatures():
    """Discovery defaults match public signatures."""
    from toytree.cli._rtree_cli import FUNCTIONS
    from toytree.cli._rtree_registry import METHOD_INFO

    for method, function in FUNCTIONS.items():
        signature = inspect.signature(getattr(toytree.rtree, function))
        actual = {
            k: v.default
            for k, v in signature.parameters.items()
            if v.default is not inspect.Parameter.empty
        }
        assert METHOD_INFO[method]["defaults"] == actual


@pytest.mark.parametrize(
    "function,kwargs",
    [
        ("random_topology", {"ntips": 2}),
        ("unittree", {"ntips": 2}),
        ("imbtree", {"ntips": 2}),
        ("baltree", {"ntips": 2}),
        ("birth_death_process", {"stop_ntips": 2}),
        ("birth_death_conditioned_tree", {"ntips": 2, "crown_age": 1}),
        ("coalescent_tree", {"nsample": 2}),
    ],
)
def test_blank_names_rejected_before_draws(function, kwargs):
    """Require usable labels without consuming the caller's random stream."""
    rng = np.random.default_rng(10)
    before = copy.deepcopy(rng.bit_generator.state)
    with pytest.raises(ValueError, match="nonempty"):
        getattr(toytree.rtree, function)(names=[" ", "b"], seed=rng, **kwargs)
    assert rng.bit_generator.state == before


@pytest.mark.parametrize(
    "rates,weights",
    [
        ([True], None),
        ([np.bool_(True)], None),
        (["1"], None),
        ([1], [True]),
        ([1], ["1"]),
        ([1, 2], [1e308, 1e308]),
    ],
)
def test_vector_parameters_use_numeric_scalar_rules(rates, weights):
    """Do not silently coerce Boolean/string rates or probabilities."""
    with pytest.raises(ToytreeError):
        toytree.rtree.simulate_branch_rates(
            toytree.tree("(a:1,b:1);"),
            "discrete",
            category_rates=rates,
            category_weights=weights,
        )


def test_invalid_duration_and_geometry_precede_draws():
    """Finite individual edges must also form representable path lengths."""
    tree = toytree.tree("((a:1,b:1):1,c:2);")
    tree[0]._dist = float("nan")
    rng = np.random.default_rng(10)
    before = copy.deepcopy(rng.bit_generator.state)
    with pytest.raises(ToytreeError):
        toytree.rtree.simulate_branch_rates(
            tree, "uncorrelated_lognormal", sigma=1, seed=rng
        )
    assert rng.bit_generator.state == before
    tree[0]._dist = 1e308
    tree[3]._dist = 1e308
    with pytest.raises(ToytreeError, match="geometry"):
        toytree.rtree.simulate_branch_rates(
            tree, "uncorrelated_lognormal", sigma=1, seed=rng
        )
    assert rng.bit_generator.state == before


def test_signed_zero_survives_rate_conversion_and_transport():
    """Zero-duration signs and zero stems do not disappear during serialization."""
    tree = toytree.tree("(a:-0.0,b:1):-0.0;")
    result = toytree.rtree.simulate_branch_rates(tree, "strict")
    restored = toytree.tree(portable(result))
    for index in (0, -1):
        assert np.signbit(restored[index].dist)
        assert np.signbit(restored[index].time)

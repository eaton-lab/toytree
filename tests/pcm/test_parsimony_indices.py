"""Independent correctness checks for topology-based trait parsimony."""

import itertools

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.traits.parsimony import (
    consistency_and_retention_indices,
    convert_trait_to_idx_dict,
    fitch_parsimony_score,
)


@pytest.mark.parametrize(
    "newick,states,score",
    [
        ("(a,b,c);", "ABC", 2),
        ("(a,b,c,d);", "AABB", 2),
    ],
)
def test_hard_polytomy_score(newick, states, score):
    tree = toytree.tree(newick)
    trait = dict(zip(tree.get_tip_labels(), states))
    assert fitch_parsimony_score(tree, trait) == score
    result = consistency_and_retention_indices(tree, trait, 19, 12)
    assert result.loc["CI", "observed"] <= 1


def test_scoring_and_permutations_preserve_node_features():
    tree = toytree.tree("((a,b),(c,d));")
    for node in tree:
        node.fitch = ("original", node.idx)
    before = [dict(node.__dict__) for node in tree]
    consistency_and_retention_indices(tree, dict(zip("abcd", "AABB")), 13, 8)
    assert [dict(node.__dict__) for node in tree] == before


def test_duplicate_resolved_tip_aliases():
    tree = toytree.tree("((a,b),(c,d));")
    with pytest.raises(ValueError, match="duplicate|Duplicate"):
        convert_trait_to_idx_dict(
            tree, {"a": "A", 0: "B", "b": "A", "c": "B", "d": "B"}
        )


def test_duplicate_series_labels():
    tree = toytree.tree("((a,b),(c,d));")
    with pytest.raises(ValueError, match="duplicate|Duplicate"):
        convert_trait_to_idx_dict(tree, pd.Series(list("AAABB"), index=list("aabcd")))


def test_tuple_states_are_atomic_during_permutations():
    tree = toytree.tree("((a,b),(c,d));")
    trait = dict(zip("abcd", [("A", 1), ("A", 1), ("B", 2), ("B", 2)]))
    result = consistency_and_retention_indices(tree, trait, 19, 12)
    assert result.loc["fitch_parsimony_score", "observed"] == 1


@pytest.mark.parametrize("count", [1.5, True, "2", -1])
def test_invalid_permutation_counts(count):
    tree = toytree.tree("((a,b),(c,d));")
    with pytest.raises((ValueError, TypeError), match="integer|nonnegative"):
        consistency_and_retention_indices(tree, dict(zip("abcd", "AABB")), count)


@pytest.mark.parametrize(
    "states,ci,ri", [("AAAA", np.nan, np.nan), ("AAAB", 1, np.nan)]
)
def test_undefined_indices(states, ci, ri):
    tree = toytree.tree("((a,b),(c,d));")
    result = consistency_and_retention_indices(tree, dict(zip("abcd", states)), 9, 12)
    np.testing.assert_allclose(
        result.loc[["CI", "RI"], "observed"], [ci, ri], equal_nan=True
    )
    assert np.isnan(result.loc["RI", "null_mean"])
    assert np.isnan(result.loc["RI", "p_value_greater"])


def enumerate_score(tree, trait):
    """Independent oracle: assign internal states and directly count changed edges."""
    labels = tuple(set(trait.values()))
    internal = list(tree[tree.ntips :])
    edges = [(n.idx, n.up.idx) for n in tree if n.up is not None]
    best = tree.nnodes
    for assignment in itertools.product(labels, repeat=len(internal)):
        states = {tree.get_nodes(name)[0].idx: value for name, value in trait.items()}
        states.update({node.idx: value for node, value in zip(internal, assignment)})
        best = min(best, sum(states[a] != states[b] for a, b in edges))
    return best


@pytest.mark.parametrize(
    "newick",
    [
        "((a,b),(c,d));",
        "(a,(b,(c,d)));",
        "(a,b,c,d);",
        "((a,b),c,d);",
    ],
)
@pytest.mark.parametrize("alphabet", ["AB", "ABC"])
def test_exhaustive_tip_and_ancestor_assignments(newick, alphabet):
    tree = toytree.tree(newick)
    for values in itertools.product(alphabet, repeat=tree.ntips):
        trait = dict(zip(tree.get_tip_labels(), values))
        score = enumerate_score(tree, trait)
        result = consistency_and_retention_indices(tree, trait, 0, 4)
        assert result.loc["fitch_parsimony_score", "observed"] == score
        m = len(set(values)) - 1
        g = len(values) - max(values.count(x) for x in set(values))
        expected_ci = m / score if score else np.nan
        expected_ri = (g - score) / (g - m) if g > m else np.nan
        np.testing.assert_allclose(
            result.loc[["CI", "RI", "RCI"], "observed"],
            [expected_ci, expected_ri, expected_ci * expected_ri],
            equal_nan=True,
        )
        assert result.attrs["min_steps"] == m
        assert result.attrs["max_steps"] == g
        assert result.attrs["parsimony_informative"] == (g > m)
        assert (
            result[["null_mean", "p_value_greater", "p_value_less"]].isna().all().all()
        )


def test_exact_permutation_summaries_and_both_tails():
    tree = toytree.tree("((a,b),(c,d));")
    trait = dict(zip("abcd", "AABB"))
    rng = np.random.default_rng(8)
    scores = np.array(
        [
            enumerate_score(tree, dict(zip("abcd", rng.permutation(list("AABB")))))
            for _ in range(103)
        ]
    )
    result = consistency_and_retention_indices(tree, trait, 103, 8)
    for name, observed, null in [
        ("fitch_parsimony_score", 1, scores),
        ("CI", 1, 1 / scores),
        ("RI", 1, 2 - scores),
        ("RCI", 1, (2 - scores) / scores),
    ]:
        row = result.loc[name]
        assert row.null_mean == pytest.approx(null.mean())
        assert row.p_value_greater == (sum(null >= observed) + 1) / 104
        assert row.p_value_less == (sum(null <= observed) + 1) / 104
    assert result.loc["CI", "null_mean"] != pytest.approx(1 / scores.mean())
    assert (
        result.loc["CI", "p_value_greater"]
        == result.loc["fitch_parsimony_score", "p_value_less"]
    )


def test_input_rooting_branch_and_state_label_invariance():
    tree = toytree.tree("((a:1,b:3):2,(c:2,d:4):5);")
    trait = pd.Series(dict(zip("abcd", "AABB")))
    before = trait.copy(deep=True)
    expected = consistency_and_retention_indices(tree, trait, 99, 10)
    for t in [
        tree,
        tree.unroot(),
        tree.root("a"),
        toytree.tree("((d:0,c:0):0,(b:0,a:0):0);"),
    ]:
        # Topology invariance applies exactly to observed indices; tip order
        # can alter which assignments an integer seed visits on a reordered tree.
        result = consistency_and_retention_indices(t, trait, 0)
        np.testing.assert_allclose(result.observed, expected.observed)
    for data in [
        trait.iloc[::-1],
        dict(reversed(list(trait.items()))),
        {n: trait[n.name] for n in tree[: tree.ntips]},
        trait.set_axis(range(4)),
        trait.map({"A": ("red", 1), "B": ("blue", 2)}),
    ]:
        pd.testing.assert_frame_equal(
            consistency_and_retention_indices(tree, data, 99, 10), expected
        )
    feature_tree = tree.set_node_data("state", trait.to_dict())
    pd.testing.assert_frame_equal(
        consistency_and_retention_indices(feature_tree, "state", 99, 10), expected
    )
    pd.testing.assert_series_equal(trait, before)


@pytest.mark.parametrize("states", ["AAAA", "AAAB", "ABCD", "AABB"])
def test_rng_advancement_and_batch_size_invariance(states, monkeypatch):
    from toytree.pcm.src.traits import parsimony as module

    tree = toytree.tree("((a,b),(c,d));")
    trait = dict(zip("abcd", states))
    control = np.random.default_rng(100)
    for _ in range(103):
        control.permutation(np.arange(4))
    expected_state = control.bit_generator.state
    reference = None
    for batch in [1, 16, 32, 64, 128]:
        monkeypatch.setattr(module, "_MAX_BATCH", batch)
        rng = np.random.default_rng(100)
        result = consistency_and_retention_indices(tree, trait, 103, rng)
        assert rng.bit_generator.state == expected_state
        if reference is None:
            reference = result
        else:
            pd.testing.assert_frame_equal(result, reference)
    a = consistency_and_retention_indices(tree, trait, 17, np.random.SeedSequence(100))
    b = consistency_and_retention_indices(tree, trait, 17, 100)
    pd.testing.assert_frame_equal(a, b)
    rng = np.random.default_rng(123)
    state = rng.bit_generator.state
    consistency_and_retention_indices(tree, trait, 0, rng)
    assert rng.bit_generator.state == state


@pytest.mark.parametrize(
    "value", [None, np.nan, pd.NA, np.inf, -np.inf, complex(0, np.inf), ["A"], {"A"}]
)
def test_invalid_trait_states(value):
    tree = toytree.tree("((a,b),(c,d));")
    trait = dict(zip("abcd", "AABB"))
    trait["a"] = value
    with pytest.raises(ValueError):
        consistency_and_retention_indices(tree, trait, 0)


@pytest.mark.parametrize(
    "trait",
    [
        np.array(["A", "A", "B", "B"]),
        ["A", "A", "B", "B"],
        pd.DataFrame({"x": list("AABB")}),
        1,
    ],
)
def test_unsupported_trait_containers(trait):
    with pytest.raises(TypeError, match="trait"):
        consistency_and_retention_indices(toytree.tree("((a,b),(c,d));"), trait, 0)


def test_strict_tip_selectors_and_missing_features():
    tree = toytree.tree("((a,b),(c,d));")
    for selector in [
        True,
        np.bool_(False),
        0.0,
        -1,
        99,
        "~a",
        tree.treenode,
        tree.copy()[0],
    ]:
        data = dict(zip("abcd", "AABB"))
        del data["a"]
        data[selector] = "A"
        with pytest.raises((TypeError, ValueError)):
            convert_trait_to_idx_dict(tree, data)
    with pytest.raises(ValueError, match="missing"):
        convert_trait_to_idx_dict(tree, "absent_feature")
    duplicate = toytree.tree("((a,a),(c,d));")
    with pytest.raises(ValueError, match="exactly one"):
        convert_trait_to_idx_dict(duplicate, {"a": "A", "c": "B", "d": "B"})
    assert convert_trait_to_idx_dict(duplicate, dict(enumerate("AABB"))) == dict(
        enumerate("AABB")
    )


def test_zero_permutations_single_tip_and_literal_labels():
    tree = toytree.tree("a;")
    result = consistency_and_retention_indices(tree, {"a": "?"}, 11, 1)
    assert result.loc["fitch_parsimony_score", "observed"] == 0
    assert result.loc["fitch_parsimony_score", "p_value_greater"] == 1
    assert result.loc["fitch_parsimony_score", "p_value_less"] == 1
    assert result.loc[["CI", "RI", "RCI"], "observed"].isna().all()
    tree = toytree.tree("((a,b),(c,d));")
    result = consistency_and_retention_indices(tree, dict(zip("abcd", "??--")), 0)
    assert result.loc["fitch_parsimony_score", "observed"] == 1


def test_hard_star_permutation_distribution_is_degenerate():
    tree = toytree.tree("(a,b,c,d);")
    result = consistency_and_retention_indices(tree, dict(zip("abcd", "AABB")), 99, 10)
    np.testing.assert_allclose(result.observed, [2, 0.5, 0, 0])
    np.testing.assert_allclose(result.null_mean, result.observed)
    assert (result[["p_value_greater", "p_value_less"]] == 1).all().all()


def test_pcm_exports_and_deprecated_infer_wrapper():
    tree = toytree.tree("((a,b),(c,d));")
    trait = dict(zip("abcd", "AABB"))
    expected = tree.pcm.consistency_and_retention_indices(trait, 19, 8)
    pd.testing.assert_frame_equal(
        toytree.pcm.consistency_and_retention_indices(tree, trait, 19, 8), expected
    )
    with pytest.warns(
        DeprecationWarning, match="toytree.pcm.consistency_and_retention_indices"
    ):
        legacy = toytree.infer.consistency_and_retention_indices(tree, trait, 19, 8)
    pd.testing.assert_frame_equal(legacy, expected)


def test_adaptive_workspace_preserves_scores(monkeypatch):
    from toytree.pcm.src.traits import parsimony as module

    tree = toytree.rtree.unittree(20, seed=1)
    trait = dict(zip(tree.get_tip_labels(), np.arange(20) % 9))
    reference = consistency_and_retention_indices(tree, trait, 103, 10)
    monkeypatch.setattr(module, "_WORKSPACE_BYTES", tree.nnodes * 9 * 4 * 3)
    out = consistency_and_retention_indices(tree, trait, 103, 10)
    pd.testing.assert_frame_equal(out, reference)


def test_stored_phangorn_reference_fixtures():
    from pathlib import Path

    root = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    trees = pd.read_csv(root / "r_parsimony_trees.csv").set_index("case")
    traits = pd.read_csv(root / "r_parsimony_traits.csv")
    values = pd.read_csv(root / "r_parsimony_values.csv").set_index("case")
    for case, expected in values.iterrows():
        tree = toytree.tree(trees.loc[case, "newick"])
        data = traits.loc[traits["case"] == case].set_index("tip")["state"]
        result = consistency_and_retention_indices(tree, data, 0)
        np.testing.assert_allclose(
            result.observed,
            expected[["score", "CI", "RI", "RCI"]],
            equal_nan=True,
            atol=1e-14,
        )


@pytest.mark.parametrize("seed", [True, -1, 1.5, "2", np.bool_(False)])
def test_simulation_rng_validation(seed):
    with pytest.raises(toytree.ToytreeError, match="seed"):
        consistency_and_retention_indices(
            toytree.tree("(a,b);"), {"a": "A", "b": "B"}, 0, seed
        )


def test_large_finite_numeric_labels_and_numpy_count():
    from decimal import Decimal
    from fractions import Fraction

    tree = toytree.tree("((a,b),(c,d));")
    for pair in [
        (10**1000, 10**1001),
        (Fraction(10**1000, 3), Fraction(1, 3)),
        (Decimal("1e1000"), Decimal("2e1000")),
    ]:
        values = dict(zip("abcd", [pair[0], pair[0], pair[1], pair[1]]))
        result = consistency_and_retention_indices(tree, values, np.int64(3), 12)
        assert result.loc["CI", "observed"] == 1

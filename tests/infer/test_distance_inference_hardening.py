"""Independent numerical and structural checks for distance inference."""

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError

METHODS = [
    toytree.infer.matrix_to_nj,
    toytree.infer.matrix_to_bionj,
    toytree.infer.matrix_to_upgma,
]


def paths(tree, labels):
    """Graph traversal oracle; does not call distance or diagnostic helpers."""
    tips = {n.name: n for n in tree[: tree.ntips]}
    result = np.zeros((len(labels), len(labels)))
    for i, name in enumerate(labels):
        stack = [(tips[name], None, 0.0)]
        while stack:
            node, previous, distance = stack.pop()
            if node.is_leaf():
                result[i, labels.index(node.name)] = distance
            neighbors = [(c, c.dist) for c in node.children]
            if node.up is not None:
                neighbors.append((node.up, node.dist))
            stack.extend(
                (n, node, distance + d) for n, d in neighbors if n is not previous
            )
    return result


def splits(tree):
    """Check splits."""
    return set(tree.iter_bipartitions(type=tuple, sort=True))


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("labels", [["a", "b", "a-b"], ["a", "b", "i-3"]])
def test_collision_and_input_preservation(method, labels):
    """Check collision and input preservation."""
    data = pd.DataFrame([[0, 2, 4], [2, 0, 4], [4, 4, 0]], index=labels, columns=labels)
    original = data.copy(deep=True)
    tree = method(data)
    assert set(tree.get_tip_labels()) == set(labels)
    pd.testing.assert_frame_equal(data, original)
    assert all(c.up is n for n in tree for c in n.children)
    assert tree.treenode.dist == 0


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("as_frame", [False, True])
@pytest.mark.parametrize("read_only", [False, True])
def test_float_matrix_ownership_and_repeated_inference(method, as_frame, read_only):
    """Scaling owns storage, including float frames backed by read-only arrays."""
    original = np.array([[0.0, 2.0, 4.0], [2.0, 0.0, 4.0], [4.0, 4.0, 0.0]])
    backing = original.copy()
    backing.flags.writeable = not read_only
    data = pd.DataFrame(backing) if as_frame else backing
    first = method(data)
    second = method(data)
    np.testing.assert_array_equal(backing, original)
    np.testing.assert_array_equal(np.asarray(data), original)
    assert backing.flags.writeable == (not read_only)
    np.testing.assert_allclose(paths(first, list("012")), original, atol=1e-12)
    assert first.write() == second.write()


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize(
    "data",
    [
        np.ones((2, 3)),
        np.zeros((0, 0)),
        [[0, 1, 2], [3, 0, 4], [2, 4, 0]],
        [[0, -1, 2], [-1, 0, 3], [2, 3, 0]],
        np.full((3, 3), np.nan),
        np.eye(3),
        np.zeros((3, 3), complex),
    ],
)
def test_invalid_matrices(method, data):
    """Check invalid matrices."""
    with pytest.raises(ToytreeError):
        method(data)


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize(
    "labels", [["a", "a", "b"], [1, "1", "b"], ["", "a", "b"], [None, "a", "b"]]
)
def test_invalid_labels(method, labels):
    """Check invalid labels."""
    with pytest.raises(ToytreeError):
        method(pd.DataFrame(np.zeros((3, 3)), index=labels, columns=labels))


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("scale", [1e-250, 1.0, 1e300])
def test_exact_clock_recovery(method, scale):
    """Check exact clock recovery."""
    truth = toytree.tree("((a:1,b:1):2,(c:2,d:2):1);")
    labels = list("abcd")
    matrix = paths(truth, labels) * scale
    matrix.flags.writeable = False
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        tree = method(pd.DataFrame(matrix, index=labels, columns=labels))
    np.testing.assert_allclose(
        paths(tree, labels) / scale, paths(truth, labels), atol=1e-12
    )


@pytest.mark.parametrize("method", METHODS)
def test_zero_and_ties(method):
    """Check zero and ties."""
    tree = method(np.zeros((5, 5)))
    assert tree.ntips == 5
    assert tree.nnodes == 6
    assert all(n.dist == 0 for n in tree)
    data = np.ones((5, 5)) - np.eye(5)
    assert method(data).write() == method(data).write()


def test_small_inputs():
    """Check small inputs."""
    assert toytree.infer.matrix_to_upgma(np.zeros((1, 1))).get_tip_labels() == ["0"]
    tree = toytree.infer.matrix_to_upgma(np.array([[0, 6], [6, 0]]))
    assert [n.dist for n in tree[:2]] == [3, 3]
    for method in METHODS[:2]:
        with pytest.raises(ToytreeError):
            method(np.zeros((2, 2)))


@pytest.mark.parametrize("method", METHODS[:2])
def test_negative_edges_and_diagnostics(method):
    """Check negative edges and diagnostics."""
    matrix = np.array([[0, 1, 1], [1, 0, 10], [1, 10, 0]])
    with pytest.warns(UserWarning, match="negative") as record:
        tree = method(matrix)
    assert len(record) == 1
    assert min(n.dist for n in tree) == -4
    with pytest.raises(ToytreeError, match="negative"):
        method(matrix, negative_edges="raise")
    with pytest.raises(ToytreeError):
        method(matrix, negative_edges="clip")
    stats = toytree.infer.distance_tree_diagnostics(tree, matrix)
    assert stats["negative_edge_count"] == 1
    assert stats["rmse"] == 0
    np.testing.assert_allclose(stats["fitted"], matrix)


def test_diagnostics_alignment_and_root_stem():
    """Check diagnostics alignment and root stem."""
    tree = toytree.tree("((a:1,b:2):3,c:4):99;")
    labels = ["c", "b", "a"]
    expected = paths(tree, labels)
    data = pd.DataFrame(expected + (1 - np.eye(3)), index=labels, columns=labels)
    stats = toytree.infer.distance_tree_diagnostics(tree, data)
    np.testing.assert_allclose(stats["fitted"], expected)
    assert stats["n_pairs"] == 3
    assert stats["rmse"] == pytest.approx(1)
    assert stats["mae"] == pytest.approx(1)
    assert stats["max_abs_error"] == pytest.approx(1)
    assert stats["min_edge_length"] == 1
    with pytest.raises(ToytreeError):
        toytree.infer.distance_tree_diagnostics(tree, np.zeros((3, 3)))


def test_reference_fixtures():
    """Check reference fixtures."""
    source = Path(__file__).parents[2] / "validation/distance_inference/references.json"
    reference = json.loads(source.read_text())
    for case_index, case in enumerate(reference["cases"]):
        labels = case["labels"]
        matrix = pd.DataFrame(case["matrix"], index=labels, columns=labels)
        for method, key in zip(METHODS[:2], ["nj", "bionj"]):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", UserWarning)
                tree = method(matrix)
            expected = toytree.tree(case[key])
            assert splits(tree) == splits(expected)
            # ape's float32 Q rounding selects the complementary final-four
            # pair in fixture 7; topology agrees, branch lengths can differ.
            if key != "bionj" or case_index != 7:
                np.testing.assert_allclose(
                    paths(tree, labels), paths(expected, labels), atol=2e-6
                )
        tree = METHODS[2](matrix)
        np.testing.assert_allclose(
            paths(tree, labels), case["upgma_distances"], atol=1e-12
        )


def test_upgma_membership_weights():
    """Check upgma membership weights."""
    # ab joins at 2, abc at 4, and abc-d at (10+10+6)/3, not (10+6)/2.
    matrix = np.array([[0, 2, 4, 10], [2, 0, 4, 10], [4, 4, 0, 6], [10, 10, 6, 0]])
    tree = METHODS[2](matrix)
    assert tree.treenode.height == pytest.approx(13 / 3)


def test_bionj_weight_boundaries():
    """Check bionj weight boundaries."""
    from toytree.infer.src.distance._distance_inference import bionj_weight

    variance = np.array([[0.0, 1, 1, 1], [1, 0, 10, 10], [1, 10, 0, 1], [1, 10, 1, 0]])
    assert bionj_weight(variance, 0, 1, [2, 3]) == 1
    assert bionj_weight(variance, 1, 0, [2, 3]) == 0
    variance[0, 1] = 0
    assert bionj_weight(variance, 0, 1, [2, 3]) == 0.5


@pytest.mark.parametrize("method", METHODS[:2])
def test_negative_star_with_zero_internal_contraction(method):
    """Check negative star with zero internal contraction."""
    limbs = np.array([-1.0, 2, 3, 4])
    matrix = limbs[:, None] + limbs[None, :]
    np.fill_diagonal(matrix, 0)
    with pytest.warns(UserWarning):
        tree = method(matrix)
    np.testing.assert_allclose(paths(tree, list("0123")), matrix, atol=1e-14)
    assert tree.ntips == 4
    assert all(c.up is n for n in tree for c in n.children)


@pytest.mark.parametrize("method", METHODS[:2])
def test_nonclock_recovery_and_permutation(method):
    """Check nonclock recovery and permutation."""
    truth = toytree.tree("((a:1,b:2):3,(c:4,d:2):1,e:6);")
    labels = list("abcde")
    original = pd.DataFrame(paths(truth, labels), index=labels, columns=labels)
    order = list("edbac")
    tree = method(original.loc[order, order])
    np.testing.assert_allclose(paths(tree, labels), original, atol=1e-13)
    assert splits(tree) == splits(truth)


@pytest.mark.parametrize("method", METHODS)
def test_tolerance_and_duplicate_observations(method):
    """Check tolerance and duplicate observations."""
    data = np.array([[0.0, 0.0, 3.0], [0.0, 0.0, 3.0], [3.0, 3.0, 0.0]])
    original = data.copy()
    data[0, 2] += 1e-13
    data[1, 1] = 1e-13
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        tree = method(data)
    np.testing.assert_allclose(paths(tree, list("012")), original, atol=1e-12)
    assert data[1, 1] == 1e-13


def test_public_exports_and_tie_audit():
    """Keep research helpers private and record complementary reference joins."""
    assert callable(toytree.infer.consensus_tree)
    assert callable(toytree.infer.consensus_features)
    assert not hasattr(toytree.infer, "consistency_and_retention_indices")
    assert not hasattr(toytree.infer, "get_distance_JC69")
    source = Path(__file__).parents[2] / "validation/distance_inference/tie-audit.json"
    audit = json.loads(source.read_text())
    double, single = audit["float64"], audit["float32"]
    assert [x["pair"] for x in double[:-1]] == [x["pair"] for x in single[:-1]]
    assert double[-1]["n"] == single[-1]["n"] == 4
    first = {i for group in double[-1]["pair"] for i in group}
    second = {i for group in single[-1]["pair"] for i in group}
    assert first.isdisjoint(second)
    assert first | second == set(range(7))

"""Independent sequence corrections and fixed-topology fitting checks."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError

SEQ = toytree.infer.sequence_distance_matrix
FIT = toytree.infer.fit_distance_tree


def test_hand_counts_and_deletion():
    """Check one transition and one transversion, independently of encoding."""
    data = {"a": "AAAAAAAAAA", "b": "GCAAAAAAAA", "c": "NAAAAAAAAA"}
    assert SEQ(data).loc["a", "b"] == pytest.approx(0.2)
    assert SEQ(data, model="JC69").loc["a", "b"] == pytest.approx(
        -0.75 * np.log(1 - 4 * 0.2 / 3)
    )
    assert SEQ(data, model="K80").loc["a", "b"] == pytest.approx(
        -0.5 * np.log(0.7) - 0.25 * np.log(0.8)
    )
    fit = SEQ(data, deletion="complete", full=True)
    assert fit["distances"].loc["a", "b"] == pytest.approx(1 / 9)
    assert (fit["n_sites"].to_numpy() == 9).all()
    assert SEQ(data, full=True)["n_sites"].loc["a", "b"] == 10
    assert data["a"] == "AAAAAAAAAA"


@pytest.mark.parametrize("missing", list("RYSWKMBDHVN-?."))
def test_missing_and_lowercase(missing):
    """Every recognized missing character is deleted, not imputed."""
    result = SEQ({"x": "acgt" + missing, "y": "ACGTA"}, full=True)
    assert result["distances"].loc["x", "y"] == 0
    assert result["n_sites"].loc["x", "y"] == 4


@pytest.mark.parametrize(
    "data",
    [
        {"a": "A", "b": "AA"},
        {"a": "U", "b": "A"},
        {"a": "A"},
        {1: "AA", "1": "AA"},
        {"": "AA", "b": "AA"},
        np.zeros((2, 2)),
        [["AA"], ["AC"]],
        {"a": "", "b": ""},
        {"a": "A", "b": " "},
    ],
)
def test_bad_alignments(data):
    """Reject malformed data and ambiguous labels."""
    with pytest.raises(ToytreeError):
        SEQ(data)


@pytest.mark.parametrize(
    "model,a,b",
    [
        ("JC69", "AAAA", "ACGT"),
        ("K80", "AAAA", "GGAA"),
        ("K80", "AAAA", "CCAA"),
        ("p", "NN", "AA"),
    ],
)
def test_invalid_pairs(model, a, b):
    """Undefined estimates raise or remain explicitly NaN."""
    with pytest.raises(ToytreeError):
        SEQ({"a": a, "b": b}, model=model)
    with pytest.warns(UserWarning) as alerts:
        out = SEQ({"a": a, "b": b}, model=model, on_invalid="nan", full=True)
    assert len(alerts) == 1
    assert np.isnan(out["distances"].iloc[0, 1])
    assert len(out["invalid_pairs"]) == 1
    assert np.array_equal(np.diag(out["distances"]), [0, 0])


def test_array_dataframe_and_corrections():
    """Preserve labels and inputs and check corrections against explicit formulas."""
    arr = np.array([list("AAAAAAAA"), list("GCAAAAAA")])
    arr.flags.writeable = False
    df = pd.DataFrame(arr, index=["b", "a"])
    before = df.copy(deep=True)
    assert list(SEQ(df).index) == ["b", "a"]
    assert list(SEQ(arr).index) == ["0", "1"]
    pd.testing.assert_frame_equal(df, before)
    assert SEQ(arr, model="JC69").iloc[0, 1] == pytest.approx(-0.75 * np.log1p(-4 * 0.25 / 3))
    assert SEQ(arr, model="K80").iloc[0, 1] == pytest.approx(-0.5 * np.log1p(-3 / 8) - 0.25 * np.log1p(-2 / 8))


def independent_paths(tree, labels):
    """Compute signed paths by traversing an undirected graph."""
    values = {}
    for tip in tree[: tree.ntips]:
        stack = [(tip, None, 0.0)]
        while stack:
            node, parent, dist = stack.pop()
            if node.is_leaf():
                values[tip.name, node.name] = dist
            neighbors = [(c, c.dist) for c in node.children]
            if node.up is not None:
                neighbors.append((node.up, node.dist))
            stack.extend((c, node, dist + d) for c, d in neighbors if c is not parent)
    return pd.DataFrame(
        [[values[a, b] for b in labels] for a in labels], index=labels, columns=labels
    )


@pytest.mark.parametrize(
    "newick",
    [
        "((a:1,b:2):1,(c:3,d:1):2):4;",
        "(a:1,b:2,c:3,d:4):5;",
        "(((a:1):2,b:2):1,c:3):4;",
        "(((a:1,b:2):3):4):5;",
        "(a:1,b:3):2;",
    ],
)
def test_exact_paths_and_topology(newick):
    """Recover observable lengths while preserving nodes and unseen stems."""
    tree = toytree.tree(newick)
    for node in tree:
        node.custom = {"value": node.idx}
    labels = list(reversed(tree.get_tip_labels()))
    data = independent_paths(tree, labels) * 2
    original = [(n.idx, n.name, n.dist, tuple(c.idx for c in n.children)) for n in tree]
    out = FIT(tree, data, full=True)
    fitted = out["tree"]
    np.testing.assert_allclose(independent_paths(fitted, labels), data, atol=1e-10)
    assert original == [
        (n.idx, n.name, n.dist, tuple(c.idx for c in n.children)) for n in tree
    ]
    assert [(n.idx, n.name, tuple(c.idx for c in n.children)) for n in fitted] == [
        (n.idx, n.name, tuple(c.idx for c in n.children)) for n in tree
    ]
    for n in fitted:
        assert n.custom == tree[n.idx].custom
        assert all(c.up is n for c in n.children)
        if not out["edges"].loc[n.idx, "fitted"]:
            assert n.dist == tree[n.idx].dist
    fitted[0].custom["value"] = -1
    assert tree[0].custom["value"] == 0


def test_constrained_optimum_by_active_sets():
    """Enumerate all active constraints independently for a three-tip star."""
    tree = toytree.tree("(a:1,b:1,c:1);")
    data = pd.DataFrame(
        [[0, 1, 1], [1, 0, 4], [1, 4, 0]], index=list("abc"), columns=list("abc")
    )
    design = np.array([[1, 1, 0], [1, 0, 1], [0, 1, 1.0]])
    observed = np.array([1, 1, 4.0])
    scores = []
    for k in range(4):
        for active in combinations(range(3), k):
            x = np.zeros(3)
            if active:
                x[list(active)] = np.linalg.lstsq(
                    design[:, active], observed, rcond=None
                )[0]
            if min(x) >= 0:
                scores.append(np.sum((design @ x - observed) ** 2))
    out = FIT(tree, data, full=True)
    x = np.array([n.dist for n in out["tree"][:3]])
    assert np.sum((design @ x - observed) ** 2) == pytest.approx(min(scores), abs=1e-9)
    gradient = design.T @ (design @ x - observed)
    assert min(gradient) > -1e-8
    assert max(abs(x * gradient)) < 1e-8
    with pytest.warns(UserWarning):
        signed = FIT(tree, data, nonnegative=False)
    np.testing.assert_allclose([n.dist for n in signed[:3]], [-1, 2, 2], atol=1e-10)


@pytest.mark.parametrize("scale", [0, 1e-200, 1e200])
def test_scales(scale):
    """Fit zero and extreme finite distances without clipping or contraction."""
    tree = toytree.tree("((a:1,b:1):1,c:1);")
    data = independent_paths(tree, list("abc")) * scale
    out = FIT(tree, data)
    assert out.nnodes == tree.nnodes
    np.testing.assert_allclose(
        independent_paths(out, list("abc")), data, rtol=1e-10, atol=0
    )


def test_equal_allocation_and_rejections():
    """Use equal shares when original split edges are zero or signed."""
    tree = toytree.tree("(a:0,b:0):3;")
    data = pd.DataFrame([[0, 6], [6, 0]], index=["a", "b"], columns=["a", "b"])
    for values in [(0, 0), (-1, 2)]:
        tree[0]._dist, tree[1]._dist = values
        out = FIT(tree, data)
        assert out[0].dist == pytest.approx(3)
        assert out[1].dist == pytest.approx(3)
    with pytest.raises(ToytreeError):
        FIT(tree, data.rename(index={"a": "z"}, columns={"a": "z"}))
    tree[0]._dist = np.inf
    with pytest.raises(ToytreeError):
        FIT(tree, data)


def test_ape_fixtures():
    """Compare saved independent ape distances without an R dependency."""
    path = (
        Path(__file__).parents[2] / "validation/sequence_distance_fit/references.json"
    )
    reference = json.loads(path.read_text())
    for case in reference["cases"]:
        actual = SEQ(
            reference["alignment"], model=case["model"], deletion=case["deletion"]
        )
        np.testing.assert_allclose(actual, case["distances"], rtol=1e-12, atol=1e-14)


@pytest.mark.parametrize("seed", range(6))
def test_random_quartet_active_sets(seed):
    """Check constrained optima against all 32 faces of a quartet's cone."""
    design = np.array(
        [
            [1, 1, 0, 0, 0],
            [1, 0, 1, 0, 1],
            [1, 0, 0, 1, 1],
            [0, 1, 1, 0, 1],
            [0, 1, 0, 1, 1],
            [0, 0, 1, 1, 0.0],
        ]
    )
    values = np.random.default_rng(seed).uniform(0, 4, 6)
    matrix = np.zeros((4, 4))
    matrix[np.triu_indices(4, 1)] = values
    matrix += matrix.T
    data = pd.DataFrame(matrix, index=list("abcd"), columns=list("abcd"))
    best = np.inf
    for k in range(6):
        for columns in combinations(range(5), k):
            x = np.zeros(5)
            if columns:
                x[list(columns)] = np.linalg.lstsq(
                    design[:, columns], values, rcond=None
                )[0]
            if np.all(x >= 0):
                best = min(best, float(np.sum((design @ x - values) ** 2)))
    source = toytree.tree("((a:1,b:1):1,c:1,d:1);")
    result = FIT(source, data, full=True)
    residuals = (independent_paths(result["tree"], list("abcd")) - data).to_numpy()[
        np.triu_indices(4, 1)
    ]
    assert residuals @ residuals == pytest.approx(best, abs=1e-8)


@pytest.mark.parametrize(
    "kwargs",
    [{"model": "K2P"}, {"deletion": "bad"}, {"on_invalid": "clip"}, {"full": 1}],
)
def test_sequence_options(kwargs):
    """Reject unsupported behavior rather than silently choosing a default."""
    with pytest.raises(ToytreeError):
        SEQ({"a": "AAAA", "b": "AAAT"}, **kwargs)


def test_solver_failure_does_not_change_input(monkeypatch):
    """Reject false convergence and preserve input lengths on failure."""
    from toytree.infer.src.distance import distance_fit

    tree = toytree.tree("(a:1,b:2,c:3);")
    data = independent_paths(tree, list("abc"))
    before = tree.write()
    monkeypatch.setattr(distance_fit, "lsmr", lambda *a, **k: (np.ones(3), 7, 100))
    with pytest.raises(ToytreeError, match="converge"):
        FIT(tree, data)
    monkeypatch.setattr(distance_fit, "lsmr", lambda *a, **k: (np.ones(3) * 100, 1, 2))
    with pytest.raises(ToytreeError, match="optimality"):
        FIT(tree, data)
    assert tree.write() == before


def test_fit_unlabeled_readonly_and_flags():
    """Use default array names and validate public boolean switches."""
    tree = toytree.tree("(0:1,1:1,2:1);")
    data = np.array([[0, 2, 2], [2, 0, 2], [2, 2, 0.0]])
    data.flags.writeable = False
    fit = FIT(tree, data)
    np.testing.assert_allclose([n.dist for n in fit[:3]], 1)
    for kwargs in [{"full": 1}, {"nonnegative": "yes"}]:
        with pytest.raises(ToytreeError):
            FIT(tree, data, **kwargs)

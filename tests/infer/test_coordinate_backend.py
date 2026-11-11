"""Optional coordinate fits preserve verification, fallback and ownership."""

import numpy as np
import pytest
from scipy.optimize import OptimizeResult

import toytree
from toytree.utils import ToytreeError


@pytest.mark.parametrize("family", ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize(
    "mixture",
    [
        None,
        toytree.infer.SiteRateMixture([0, 2], [0.5, 0.5]),
        toytree.infer.SiteRateMixture.discrete_gamma(0.7),
    ],
)
def test_verified_results(monkeypatch, family, mixture):
    """Check public results against the existing solver and unchanged inputs."""
    pytest.importorskip("numba")
    tree = toytree.rtree.unittree(8, seed=4).unroot()
    options = (
        {} if family in ["JC69", "K80"] else dict(base_frequencies=[0.3, 0.1, 0.4, 0.2])
    )
    if family == "GTR":
        options["exchangeabilities"] = [1, 3, 2, 0.7, 4, 1]
    model = toytree.infer.NucleotideModel(family, **options)
    for node in tree:
        node._dist *= 0.4
    tree._update()
    alignment = tree.pcm.simulate_sequence_alignment(
        500, model=model, rate_mixture=mixture, seed=14, return_type="alignment"
    )
    tree.treenode._dist = 3.0
    tree.treenode.note = {"values": [1]}
    original = tree.write(dist_formatter="%.17g")
    topology = [(n.idx, n.name, tuple(c.idx for c in n.children)) for n in tree]
    observations = alignment.to_numpy()
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "scipy")
    old = toytree.infer.fit_sequence_tree(
        tree, alignment, model=model, rate_mixture=mixture, full=True
    )
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    new = toytree.infer.fit_sequence_tree(
        tree, alignment, model=model, rate_mixture=mixture, full=True
    )
    assert new.keys() == old.keys()
    assert new["solver"]["method"] == "coordinate"
    assert new["solver"]["success"]
    np.testing.assert_allclose(
        new["log_likelihood"], old["log_likelihood"], rtol=0, atol=1e-7
    )
    assert tree.write(dist_formatter="%.17g") == original
    assert [
        (n.idx, n.name, tuple(c.idx for c in n.children)) for n in new["tree"]
    ] == topology
    assert new["tree"].treenode.dist == 3.0
    assert new["tree"].treenode.note == tree.treenode.note
    assert new["tree"].treenode.note is not tree.treenode.note
    np.testing.assert_array_equal(observations, alignment.to_numpy())


@pytest.mark.parametrize(
    "newick",
    [
        "((a:.1,b:.2):.2,(c:.1,d:.2):.1):3;",
        "(((a:.1):.2,b:.2):.1,c:.2,d:.2);",
        "(a:.1,b:.2,c:.3,d:.1);",
    ],
)
def test_ineligible_fallback(monkeypatch, newick):
    """Grouped roots, unary chains and polytomies retain the general fitter."""
    pytest.importorskip("numba")
    tree = toytree.tree(newick)
    alignment = tree.pcm.simulate_sequence_alignment(
        400, seed=3, return_type="alignment"
    )
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    result = toytree.infer.fit_sequence_tree(tree, alignment, full=True)
    assert result["solver"]["method"] != "coordinate"
    assert result["tree"].get_topology_id() == tree.get_topology_id()


def test_failed_candidate_fallback(monkeypatch):
    """An unsuccessful coordinate attempt is reported, then independently refitted."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood import _sequence_coordinate

    tree = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.2);")
    alignment = tree.pcm.simulate_sequence_alignment(
        400, seed=3, return_type="alignment"
    )
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    monkeypatch.setattr(
        _sequence_coordinate,
        "coordinate_candidate",
        lambda *args: OptimizeResult(
            success=False, nit=2, nfev=10, message="test failure"
        ),
    )
    result = toytree.infer.fit_sequence_tree(tree, alignment, full=True)
    assert result["solver"]["method"] != "coordinate"
    assert result["solver"]["failed_starts"][0]["message"] == "test failure"
    assert result["solver"]["evaluations"] >= 10


def test_invalid_backend(monkeypatch):
    """Unknown selection is an informative error instead of silent fallback."""
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "typo")
    tree = toytree.tree("(a:.1,b:.1,c:.1);")
    with pytest.raises(ToytreeError, match="TOYTREE_BRANCH_BACKEND"):
        toytree.infer.fit_sequence_tree(tree, {"a": "ACGT", "b": "ACGG", "c": "ACGA"})


def test_false_success_rejected(monkeypatch):
    """The independent public checks reject an unoptimized successful candidate."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood import _sequence_coordinate

    tree = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.2);")
    alignment = tree.pcm.simulate_sequence_alignment(
        400, seed=3, return_type="alignment"
    )
    for node in tree:
        node._dist *= 3
    tree._update()
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")

    def false_success(tree, context, start, *args):
        return OptimizeResult(
            success=True,
            x=start.copy(),
            jac=np.zeros(len(start)),
            fun=0.0,
            nit=1,
            nfev=1,
            message="false success",
        )

    monkeypatch.setattr(_sequence_coordinate, "coordinate_candidate", false_success)
    with pytest.raises(ToytreeError, match="optimality"):
        toytree.infer.fit_sequence_tree(tree, alignment)


def test_missing_optional_backend(monkeypatch):
    """Explicit requests report the installation requirement clearly."""
    import builtins

    original = builtins.__import__

    def unavailable(name, *args, **kwargs):
        if name.endswith("_sequence_coordinate"):
            raise ImportError("test missing backend")
        return original(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", unavailable)
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    tree = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.2);")
    alignment = tree.pcm.simulate_sequence_alignment(
        400, seed=3, return_type="alignment"
    )
    with pytest.raises(ToytreeError, match="acceleration"):
        toytree.infer.fit_sequence_tree(tree, alignment)


def test_joint_parameter_fit_uses_general_solver(monkeypatch):
    """Selecting coordinates does not substitute for joint model optimization."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood import _sequence_coordinate

    def unexpected(*args):
        raise AssertionError("Fixed-model coordinate solver used for joint fitting")

    monkeypatch.setattr(_sequence_coordinate, "coordinate_candidate", unexpected)
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    tree = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.2);")
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    alignment = tree.pcm.simulate_sequence_alignment(
        600, model=model, seed=3, return_type="alignment"
    )
    result = toytree.infer.fit_sequence_tree(
        tree, alignment, model=model, fit_parameters=("kappa",), full=True
    )
    assert result["solver"]["method"] != "coordinate"


@pytest.mark.parametrize("upper", [0.02, 10.0])
def test_boundaries_and_zero_start(monkeypatch, upper):
    """Zero starts and constrained upper optima retain independent checks."""
    pytest.importorskip("numba")
    truth = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.2);")
    alignment = truth.pcm.simulate_sequence_alignment(
        400, seed=3, return_type="alignment"
    )
    tree = truth.copy()
    for node in tree:
        node._dist = 0.0
    tree._update()
    monkeypatch.setenv("TOYTREE_BRANCH_BACKEND", "coordinate")
    result = toytree.infer.fit_sequence_tree(
        tree, alignment, max_length=upper, full=True
    )
    assert result["solver"]["success"]
    assert all(0 <= node.dist <= upper for node in result["tree"][:-1])
    assert all(node.dist == 0 for node in tree)

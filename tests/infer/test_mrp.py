"""MRP encoding, independent exact scores, and bounded search behavior."""

import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.infer.src.trees.mrp import _MRPScorer
from toytree.utils import ToytreeError


def sources():
    """Two overlapping quartet observations."""
    return toytree.mtree(["((a,b),(c,d));", "((a,b),(d,e));"])


def brute_score(tree, matrix):
    """Enumerate binary assignments to unknown tips and internal nodes."""
    total = 0
    for column in matrix:
        values = matrix[column]
        fixed = {
            n.idx: int(values[n.name])
            for n in tree[: tree.ntips]
            if pd.notna(values[n.name])
        }
        free = [n.idx for n in tree if n.idx not in fixed]
        best = float("inf")
        for states in itertools.product([0, 1], repeat=len(free)):
            assigned = dict(fixed, **{})
            assigned.update(zip(free, states))
            score = sum(assigned[n.idx] != assigned[n.up.idx] for n in tree if n.up)
            best = min(best, score)
        total += best
    return total


def test_matrix_states_and_provenance():
    """Absent taxa remain unknown and source splits remain identifiable."""
    matrix = toytree.infer.get_mrp_matrix(sources())
    assert matrix.index.tolist() == list("abcde")
    assert matrix.columns.tolist() == [(0, 0), (1, 0)]
    np.testing.assert_array_equal(
        matrix.to_numpy(dtype=int, na_value=-1),
        [[0, 0], [0, 0], [1, -1], [1, 1], [-1, 1]],
    )
    assert all(str(dtype) == "Int8" for dtype in matrix.dtypes)


def test_source_invariance():
    """Rerooting, ladderizing, unary chains, and metadata do not add evidence."""
    base = toytree.tree("((a,b),(c,(d,e)));")
    rooted = base.root("d")
    changed = base.mod.ladderize()
    unary = toytree.tree("(((a,b)),(c,((d,e))));")
    for tree in (rooted, changed, unary):
        pd.testing.assert_frame_equal(
            toytree.infer.get_mrp_matrix([base]), toytree.infer.get_mrp_matrix([tree])
        )
    for node in changed:
        node._dist = float("nan")
        node._support = 99
    pd.testing.assert_frame_equal(
        toytree.infer.get_mrp_matrix([base]), toytree.infer.get_mrp_matrix([changed])
    )


@pytest.mark.parametrize(
    "trees",
    [
        [],
        [None],
        ["((a,b),(c,d));"],
        [toytree.tree("((a,a),(c,d));")],
        [toytree.tree("(,a,b,c);")],
    ],
)
def test_invalid_sources(trees):
    """Reject invalid collections and ambiguous identities."""
    with pytest.raises(ToytreeError):
        toytree.infer.get_mrp_matrix(trees)


@pytest.mark.parametrize("newick", ["(a,b,c,d);", "((a,b),(c,d));", "(((a,b),c),d);"])
def test_scoring_against_ancestral_enumeration(newick):
    """Include unknowns, hard polytomies, and complementary patterns."""
    tree = toytree.tree(newick)
    columns = list(itertools.product([-1, 0, 1], repeat=4))
    matrix = (
        pd.DataFrame(np.array(columns).T, index=list("abcd"))
        .replace(-1, pd.NA)
        .astype("Int8")
    )
    assert _MRPScorer(matrix).score(tree) == brute_score(tree, matrix)
    for key in matrix:
        sub = matrix[[key]]
        assert _MRPScorer(sub).score(tree) == brute_score(tree, sub)


def test_pattern_multiplicity():
    """Compression preserves repeated character and source weights."""
    trees = list(sources())
    first = toytree.infer.get_mrp_matrix(trees)
    repeated = toytree.infer.get_mrp_matrix(trees * 3)
    candidate = toytree.tree("((a,c),(b,d),e);")
    assert _MRPScorer(repeated).score(candidate) == 3 * _MRPScorer(first).score(
        candidate
    )
    assert len(_MRPScorer(first).weights) == len(_MRPScorer(repeated).weights)


def test_phangorn_reference():
    """Score every six-taxon binary topology against phangorn."""
    reference = json.loads(
        (Path(__file__).parents[2] / "validation/mrp/references.json").read_text()
    )
    matrix = (
        pd.DataFrame(reference["matrix"], index=reference["labels"])
        .replace(-1, pd.NA)
        .astype("Int8")
    )
    scorer = _MRPScorer(matrix)
    assert len(reference["trees"]) == 105
    for newick, expected in zip(reference["trees"], reference["scores"]):
        assert scorer.score(toytree.tree(newick)) == expected


def test_search_reproducibility_structure_and_input_preservation():
    """Completed searches preserve data and reach an NNI local optimum."""
    trees = sources()
    snapshots = [t.write() for t in trees]
    result = toytree.infer.mrp_supertree(iter(trees), seed=22, full=True)
    repeated = toytree.infer.mrp_supertree(trees, seed=22, full=True)
    assert result["tree"].write() == repeated["tree"].write()
    assert result["score"] == 2
    assert result["evaluations"] == repeated["evaluations"]
    assert result["completed_starts"] == 10
    assert result["stopping_reason"] == "nni_local_optima"
    assert len(result["best_trees"]) > 1
    scorer = _MRPScorer(toytree.infer.get_mrp_matrix(trees))
    for tree in result["best_trees"]:
        assert set(tree.get_tip_labels()) == set("abcde")
        assert not tree.is_rooted()
        assert scorer.score(tree) == result["score"]
        assert all(n.dist == (0 if n.is_root() else 1) for n in tree)
        assert all(np.isnan(n.support) for n in tree)
        assert all(c.up is n for n in tree for c in n.children)
    assert (
        min(scorer.score(n) for n in result["tree"].mod.iter_nni_n(1))
        >= result["score"]
    )
    assert snapshots == [t.write() for t in trees]


def test_budget():
    """A partial neighborhood must not be reported as a local optimum."""
    with pytest.warns(UserWarning, match="budget") as alerts:
        result = toytree.infer.mrp_supertree(
            sources(), seed=4, max_evaluations=1, full=True
        )
    assert len(alerts) == 1
    assert result["evaluations"] == 1
    assert result["completed_starts"] == 0
    assert result["stopping_reason"] == "evaluation_budget"
    assert not result["start_results"][0]["completed"]
    assert result["score"] == _MRPScorer(toytree.infer.get_mrp_matrix(sources())).score(
        result["tree"]
    )


@pytest.mark.parametrize(
    "argument,value",
    [
        ("nstarts", 0),
        ("nstarts", True),
        ("nstarts", 1.5),
        ("max_evaluations", 0),
        ("full", "yes"),
    ],
)
def test_invalid_search_options(argument, value):
    """Reject ambiguous search controls."""
    with pytest.raises(ToytreeError):
        toytree.infer.mrp_supertree(sources(), **{argument: value})


@pytest.mark.parametrize(
    "trees,match",
    [
        (["((a,b),(c,d));", "((e,f),(g,h));"], "disconnected"),
        (["((a,b),(c,d));", "(a,b,e);"], "absent"),
    ],
)
def test_inadequate_coverage(trees, match):
    """Reject unsupported taxon placements when informative evidence exists."""
    with pytest.raises(ToytreeError, match=match):
        toytree.infer.mrp_supertree(toytree.mtree(trees))


@pytest.mark.parametrize(
    "newick,count", [("a;", 1), ("(a,b);", 2), ("(a,b,c);", 3), ("(a,b,c,d,e);", 5)]
)
def test_no_information(newick, count):
    """Return the full unresolved union without inventing resolution."""
    result = toytree.infer.mrp_supertree([toytree.tree(newick)], full=True)
    assert result["tree"].ntips == count
    assert result["tree"].nnodes == count + (count > 1)
    assert result["score"] == result["evaluations"] == 0
    assert result["stopping_reason"] == "no_informative_characters"


def test_global_optimum_for_compatible_sources():
    """Compare search against all 105 six-taxon topologies, not a heuristic."""
    reference = json.loads(
        (Path(__file__).parents[2] / "validation/mrp/references.json").read_text()
    )
    truth = toytree.tree("((a,b),((c,d),(e,f)));")
    trees = [truth.mod.prune(*labels) for labels in ["abcde", "abcdf", "acdef"]]
    scorer = _MRPScorer(toytree.infer.get_mrp_matrix(trees))
    exact = min(scorer.score(toytree.tree(n)) for n in reference["trees"])
    fit = toytree.infer.mrp_supertree(trees, seed=12, full=True)
    assert exact == fit["score"] == 6
    assert fit["tree"].get_topology_id() == truth.get_topology_id()
    assert len(fit["best_trees"]) == 1


def test_conflicting_quartets_and_repetition():
    """Equal conflicts tie, while repeating one source changes its weight."""
    trees = toytree.mtree(["((a,b),(c,d));", "((a,c),(b,d));"])
    fit = toytree.infer.mrp_supertree(trees, seed=7, full=True)
    assert fit["score"] == 3
    assert len(fit["best_trees"]) == 2
    assert {t.get_topology_id() for t in fit["best_trees"]} == {
        t.get_topology_id() for t in trees
    }
    repeated = toytree.infer.mrp_supertree(
        [trees[0], trees[0], trees[1]], seed=7, full=True
    )
    assert repeated["score"] == 4
    assert len(repeated["best_trees"]) == 1
    assert repeated["tree"].get_topology_id() == trees[0].get_topology_id()


def test_arbitrary_names_and_weak_overlap():
    """One shared taxon connects coverage but need not identify a topology."""
    trees = toytree.mtree(["((a,b),(c,d));", "((a,e),(f,g));"])
    names = {"a": "a-b", "b": "internal name", "c": "c,d", "d": "i-3"}
    for tree in trees:
        for node in tree[: tree.ntips]:
            node.name = names.get(node.name, node.name)
    result = toytree.infer.mrp_supertree(trees, seed=3, nstarts=3, full=True)
    assert result["score"] == 2
    assert set(result["tree"].get_tip_labels()) == {
        "a-b",
        "internal name",
        "c,d",
        "i-3",
        "e",
        "f",
        "g",
    }
    assert len(result["best_trees"]) > 1


def test_default_result_and_generator_seed():
    """Default returns a ToyTree; equivalent random generators reproduce it."""
    first = toytree.infer.mrp_supertree(sources(), seed=np.random.default_rng(5))
    second = toytree.infer.mrp_supertree(sources(), seed=np.random.default_rng(5))
    assert isinstance(first, toytree.ToyTree)
    assert first.write() == second.write()

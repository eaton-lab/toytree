"""Prepared pruning observations preserve ordering and isolate mutable work."""

import itertools

import numpy as np
import pytest

import toytree
from toytree.infer.src._shared._prepared_alignment import PreparedAlignment, pruning_data
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning


@pytest.mark.parametrize("ambiguity", ["missing", "fractional"])
def test_pattern_orders_and_selection(ambiguity):
    """Match independent full-site sorting under every row permutation."""
    data = toytree.Alignment.from_string(">a\nARN?ACAC\n>b\nAG-NACAC\n>c\nTCYNATAT\n")
    codes, labels = _alignment(data, "fractional")
    prepared = PreparedAlignment(codes, labels)
    for selection in [slice(None), [3, 1, 1, 0], np.array([True, False] * 4)]:
        child = prepared.select_sites(selection)
        encoded = child.encoded(ambiguity)
        for names in itertools.permutations(labels):
            expected = pruning_data(None, encoded, labels, names)
            actual = pruning_data(child, encoded, labels, names)
            for a, b in zip(actual, expected):
                np.testing.assert_array_equal(a, b)
                assert not a.flags.writeable
            assert pruning_data(child, encoded, labels, names) is actual
            assert len(child.pruning_orders) <= 2
        assert child.pruning_patterns is not prepared.pruning_patterns
    assert prepared.select_sites(np.ones(data.nsites, dtype=bool)) is prepared


@pytest.mark.parametrize("backend", ["numpy", "numba"])
def test_context_reuse_and_changed_models(monkeypatch, backend):
    """Reuse observations without sharing mutable likelihood storage."""
    if backend == "numba":
        pytest.importorskip("numba")
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", backend)
    tree = toytree.tree("((a:.1,b:.2):.1,c:.3,d:.2);")
    data = tree.pcm.simulate_sequence_alignment(100, seed=2, return_type="alignment")
    codes, labels = _alignment(data, "fractional")
    prepared = PreparedAlignment(codes, labels)
    first = _SequencePruning(tree, prepared, None, "likelihood")
    other = tree.mod.rotate_node("a", "b")
    for model in [None, toytree.infer.NucleotideModel("K80", kappa=4)]:
        cached = _SequencePruning(other, prepared, model, "likelihood")
        direct = _SequencePruning(other, data, model, "likelihood")
        lengths = np.array([n.dist for n in other])
        for x, y in zip(cached.evaluate(lengths, True), direct.evaluate(lengths, True)):
            np.testing.assert_array_equal(x, y)
        assert not np.shares_memory(cached._partials, first._partials)


def test_compress_once_and_keep_cache_bounded(monkeypatch):
    """Compress full sites once per policy, not once per candidate topology."""
    data = toytree.Alignment.from_string(">a\nARAC\n>b\nGYAT\n>c\nTCGT\n")
    codes, labels = _alignment(data, "fractional")
    prepared = PreparedAlignment(codes, labels)
    original = np.unique
    calls = []

    def counted(*args, **kwargs):
        calls.append(1)
        return original(*args, **kwargs)

    monkeypatch.setattr(np, "unique", counted)
    for policy in ["fractional", "missing"]:
        for names in itertools.permutations(labels):
            pruning_data(prepared, prepared.encoded(policy), labels, names)
    assert len(calls) == 2
    assert len(prepared.pruning_orders) == 2
    assert len(prepared.pruning_patterns) == 2
    child = prepared.select_sites([1, 1, 0])
    assert not child.pruning_patterns
    pruning_data(child, child.encoded("fractional"), labels, labels)
    assert len(calls) == 3

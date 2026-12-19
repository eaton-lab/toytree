"""Adaptive scaling preserves probabilities and restarts safely on fragile inputs."""

import numpy as np
import pytest


@pytest.mark.parametrize(
    "fragile", ["none", "transition", "prior", "partial", "impossible"]
)
@pytest.mark.parametrize("save", [False, True])
def test_forward_restart(fragile, save):
    """Exercise each guard and preserve saved buffers after a partial restart."""
    pytest.importorskip("numba")
    from toytree.infer.src.likelihood._sequence_pruning_numba import forward
    from validation.inference_cleanup.import_snapshot import load_snapshot
    reference = load_snapshot('validation.adaptive_pruning_scale.reference').forward

    partials = np.empty((3, 2, 4))
    partials[:2] = [[[1, 0, 0, 0], [1, 1, 1, 1]]] * 2
    transitions = np.full((2, 4, 4), 0.25)
    pi = np.full(4, 0.25)
    if fragile in ("transition", "partial"):
        transitions[:, 0, 0] = 1e-80 if fragile == "transition" else 1e-40
        transitions[:, 0, 1:] = (1 - transitions[:, 0, 0, None]) / 3
    if fragile == "prior":
        pi = np.array([1e-80, 0.2, 0.3, 0.5])
    if fragile == "impossible":
        transitions[:] = np.eye(4)
        partials[1, 0] = [0, 1, 0, 0]
    offsets = np.array([0, 0, 0, 2])
    children = np.array([0, 1])
    unknown = np.array([False, True])
    expected = partials.copy()
    actual = partials.copy()
    logs1 = np.zeros((3, 2))
    logs2 = logs1.copy()
    contrib1 = np.full_like(partials, np.nan)
    contrib2 = contrib1.copy()
    before = transitions.copy()
    prior = pi.copy()
    old = reference(
        expected, logs1, contrib1, transitions, offsets, children, 2, pi, unknown, save
    )
    new = forward(
        actual, logs2, contrib2, transitions, offsets, children, 2, pi, unknown, save
    )
    np.testing.assert_allclose(new[1], old[1], rtol=0, atol=1e-14)
    assert new[1][1] == 0
    np.testing.assert_array_equal(actual[:2], partials[:2])
    np.testing.assert_array_equal(transitions, before)
    np.testing.assert_array_equal(pi, prior)
    if fragile in ("transition", "prior", "partial"):
        np.testing.assert_array_equal(actual, expected)
        np.testing.assert_array_equal(logs2, logs1)
        if save:
            np.testing.assert_array_equal(contrib2, contrib1)
    elif fragile == "none":
        # This input truly exercises the unscaled fast path.
        assert actual[-1, 0].max() < 1
        assert expected[-1, 0].max() == 1


@pytest.mark.parametrize("shape", ["balanced", "ladder", "star"])
def test_deep_products(shape, monkeypatch):
    """Compare long products and rate mixtures with independent NumPy pruning."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from validation.inference_cleanup.import_snapshot import load_snapshot
    Reference = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numba")
    if shape == "star":
        tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(300)) + ");")
    else:
        tree = (
            toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree
        )(300, treeheight=10)
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=5, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    mix = toytree.infer.SiteRateMixture.discrete_gamma(0.5)
    rng = np.random.default_rng(14)
    alignment = toytree.Alignment(
        rng.choice(list("ACGTRYN-"), (300, 24)), names=tree.get_tip_labels()
    )
    ref = Reference(tree, alignment, model, "likelihood", mix)
    current = _SequencePruning(tree, alignment, model, "likelihood", mix)
    lengths = np.array([n.dist for n in tree])
    expected = ref.evaluate(lengths, True)
    actual = current.evaluate(lengths, True)
    np.testing.assert_allclose(actual[0], expected[0], atol=1e-10, rtol=1e-12)
    np.testing.assert_allclose(actual[1], expected[1], atol=1e-7, rtol=1e-6)

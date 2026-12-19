"""Per-pattern scaling prototype retains independently checked likelihoods."""

import numpy as np
import pytest


@pytest.mark.parametrize("shape", ["balanced", "ladder", "star"])
@pytest.mark.parametrize("scale", [0.001, 1.0, 100.0])
def test_tip_lookup_reverse_compatibility(shape, scale):
    """Scaled and unscaled patterns coexist without changing branch scores."""
    pytest.importorskip("numba")
    import toytree
    from toytree.infer.src._shared._sequence_search_config import (
        SearchConfig,
        search_configuration,
    )
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
    from validation.fast_search.tip_lookup.kernel import forward

    tree = (
        toytree.tree("(" + ",".join(f"t{i}:.1" for i in range(300)) + ");")
        if shape == "star"
        else (toytree.rtree.baltree if shape == "balanced" else toytree.rtree.imbtree)(
            300, treeheight=2
        )
    )
    rng = np.random.default_rng(917)
    chars = rng.choice(list("ACGTRYN-"), (300, 31))
    chars[:, :2] = "A"
    chars[:, -1] = "N"
    alignment = toytree.Alignment(chars, names=tree.get_tip_labels())
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=4, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    contexts = []
    for backend in ("numpy", "numba"):
        with search_configuration(SearchConfig(pruning_backend=backend)):
            contexts.append(_SequencePruning(tree, alignment, model, "likelihood"))
    codes = np.sum(contexts[1]._partials[:tree.ntips].astype(np.uint8) * np.array([1, 2, 4, 8], dtype=np.uint8), axis=2).astype(np.uint8)
    contexts[1]._workspace.forward = lambda *args: forward(*args, codes)
    lengths = np.array([node.dist for node in tree]) * scale
    expected, actual = [c.evaluate(lengths, gradient=True) for c in contexts]
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b, atol=1e-8, rtol=1e-10)

"""Full pruning optimization compared with frozen and independent calculations."""

import importlib.util
import weakref
from pathlib import Path

import numpy as np
import pytest
from test_sequence_tree import model_for

import toytree
from toytree.infer.src.likelihood import sequence_tree as module
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates


@pytest.fixture(autouse=True)
def numpy_arithmetic_contract(monkeypatch):
    """Preserve historical exact NumPy arithmetic and work-count contracts.

    Cross-backend numerical and workspace checks live in test_pruning_workspace.
    """
    monkeypatch.setenv("TOYTREE_PRUNING_BACKEND", "numpy")


def reference():
    """Load the preceding implementation without replacing public functions."""
    path = (
        Path(__file__).parents[2]
        / "validation/joint_pruning/reference_sequence_tree.py"
    )
    spec = importlib.util.spec_from_file_location(
        "toytree.infer.src._pruning_reference", path
    )
    result = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, result)
    # Compare pruning arithmetic with identical transition inputs. Transition
    # construction now uses expm1 near zero and is independently checked against
    # scipy.linalg.expm in test_short_transitions; do not rewrite the frozen file.
    result._SequencePruning._workspace = None
    result._SequencePruning._transitions = module._SequencePruning._transitions
    return result


@pytest.mark.parametrize("size", [0, 1, 10, 500, 2000])
def test_four_state_normalization(size):
    """Preserve exact maxima, zeros, empty batches, and input ownership."""
    rng = np.random.default_rng(7)
    values = rng.random((size, 4))
    if size:
        values[0] = 0
    before = values.copy()
    actual = module._normalized(values)
    expected = reference()._normalized(values)
    for a, b in zip(actual, expected):
        np.testing.assert_array_equal(a, b)
    np.testing.assert_array_equal(values, before)


@pytest.mark.parametrize("cache_limit", [0, 32 * 1024**2])
@pytest.mark.parametrize("shape", ["balanced", "ladder", "unary", "star", "single"])
@pytest.mark.parametrize("ambiguity", ["likelihood", "missing"])
@pytest.mark.parametrize("rates", [None, [0, 0.5, 2], "gamma"])
@pytest.mark.parametrize("name", ["K80", "HKY85", "TN93", "GTR"])
def test_pruning_reference(monkeypatch, cache_limit, shape, ambiguity, rates, name):
    """Require exact values and scores with both cache policies."""
    monkeypatch.setattr(module, "_FORWARD_CACHE_BYTES", cache_limit)
    makers = {"balanced": toytree.rtree.baltree, "ladder": toytree.rtree.imbtree}
    tree = (
        makers[shape](8, treeheight=0.4)
        if shape in makers
        else toytree.tree(
            {
                "unary": "(((a:0):.1,b:.2):.1,c:.3);",
                "star": "(a:0,b:.1,c:.2,d:.3);",
                "single": "a;",
            }[shape]
        )
    )
    tree.treenode._dist = 3
    model = model_for(name)
    parameters = (
        ("exchangeabilities", "base_frequencies")
        if name == "GTR"
        else (("kappa",) if name == "K80" else ("kappa", "base_frequencies"))
    )
    coordinates = ModelCoordinates(model, parameters, (0.001, 1000), 1e-6)
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4)
        if rates == "gamma"
        else (toytree.infer.SiteRateMixture(rates) if rates else None)
    )
    rng = np.random.default_rng(1)
    symbols = np.array(list("ACGTRYSWKMBDHVN?-"))
    alignment = {
        n: "".join(rng.choice(symbols, 150)) + "NN" for n in tree.get_tip_labels()
    }
    contexts = [
        cls(tree, alignment, model, ambiguity, mixture)
        for cls in (reference()._SequencePruning, module._SequencePruning)
    ]
    lengths = np.array([n.dist for n in tree], dtype=float)
    kwargs = dict(
        gradient=True, model_derivatives=coordinates.derivatives(coordinates.starts)
    )
    if mixture is not None:
        kwargs["rate_derivatives"] = np.arange(len(mixture.rates)) * 0.01
    for factor in (1, 0.1, 10):
        results = [c.evaluate(lengths * factor, **kwargs) for c in contexts]
        for a, b in zip(*results):
            np.testing.assert_array_equal(a, b)
        np.testing.assert_array_equal(
            contexts[0].model_scores, contexts[1].model_scores
        )
        if mixture is not None:
            assert contexts[0].alpha_score == contexts[1].alpha_score


def test_forward_cache_lifetime_and_work(monkeypatch):
    """Reuse each forward pass once; release states and refresh changed models."""
    tree = toytree.rtree.baltree(8, treeheight=0.4)
    model = model_for("HKY85")
    mix = toytree.infer.SiteRateMixture([0, 0.5, 2])
    alignment = tree.pcm.simulate_sequence_alignment(200, model=model, seed=7)
    context = module._SequencePruning(tree, alignment, model, "likelihood", mix)
    lengths = np.array([n.dist for n in tree])
    refs, calls = [], []
    original = context._evaluate_category
    transitions = context._transitions

    def record_transitions(values):
        calls.append(1)
        return transitions(values)

    def capture(*args, **kwargs):
        result = original(*args, **kwargs)
        if kwargs.get("capture") is not None:
            refs.extend(weakref.ref(a) for a in kwargs["capture"][-1])
        return result

    monkeypatch.setattr(context, "_evaluate_category", capture)
    monkeypatch.setattr(context, "_transitions", record_transitions)
    for kappa in (2, 5):
        context.model = toytree.infer.NucleotideModel(
            "HKY85", kappa=kappa, base_frequencies=[0.3, 0.2, 0.2, 0.3]
        )
        expected = reference()._SequencePruning(
            tree, alignment, context.model, "likelihood", mix
        )
        calls.clear()
        actual = context.evaluate(lengths, True)
        for a, b in zip(actual, expected.evaluate(lengths, True)):
            np.testing.assert_array_equal(a, b)
        assert len(calls) == len(mix.rates)
        assert refs and all(r() is None for r in refs)
    monkeypatch.setattr(module, "_FORWARD_CACHE_BYTES", 0)
    calls.clear()
    context.evaluate(lengths, True)
    assert len(calls) == 2 * len(mix.rates)


@pytest.mark.parametrize("name", ["F81", "HKY85", "TN93", "GTR"])
@pytest.mark.parametrize("gamma", [False, True])
def test_complete_fit_reference(monkeypatch, name, gamma):
    """Preserve optimizer outcomes, including fitted models and gamma shape."""
    import pandas as pd

    tree = toytree.rtree.baltree(6, treeheight=0.4).unroot()
    original = tree.write()
    model = model_for(name)
    mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.7, 4) if gamma else None
    alignment = tree.pcm.simulate_sequence_alignment(
        300, model=model, rate_mixture=mixture, seed=18, return_type="alignment"
    )
    before = alignment.to_numpy()
    params = (
        ("base_frequencies",)
        if name == "F81"
        else (
            ("exchangeabilities", "base_frequencies")
            if name == "GTR"
            else ("kappa", "base_frequencies")
        )
    )
    kwargs = dict(
        model=model,
        rate_mixture=mixture,
        fit_alpha=gamma,
        fit_parameters=params,
        full=True,
    )
    actual = module.fit_sequence_tree(tree, alignment, **kwargs)
    monkeypatch.setattr(module, "_SequencePruning", reference()._SequencePruning)
    expected = module.fit_sequence_tree(tree, alignment, **kwargs)
    assert actual["tree"].write(dist_formatter="%.17g") == expected["tree"].write(
        dist_formatter="%.17g"
    )
    assert actual["log_likelihood"] == expected["log_likelihood"]
    pd.testing.assert_frame_equal(
        actual["parameters"], expected["parameters"], check_exact=True
    )
    pd.testing.assert_frame_equal(actual["edges"], expected["edges"], check_exact=True)
    assert actual["rate_mixture"] == expected["rate_mixture"]
    np.testing.assert_array_equal(
        actual["fitted_model"]._q, expected["fitted_model"]._q
    )
    assert actual["solver"]["failed_starts"] == expected["solver"]["failed_starts"]
    assert tree.write() == original
    np.testing.assert_array_equal(alignment.to_numpy(), before)

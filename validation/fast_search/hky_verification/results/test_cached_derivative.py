"""Compiled verification retains stencils, counts, and precision fallback."""

import numpy as np
import pytest

import toytree
from toytree.infer.src.likelihood._sequence_edge import FixedEdgeLikelihood
from toytree.infer.src._shared._sequence_search_config import SearchConfig, search_configuration
from toytree.infer.src._shared._sequence_verification import adaptive_derivative
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning


def make_cache(mixture=None, backend="numba", multi=False):
    """Construct independently owned single-edge verification factors."""
    pytest.importorskip("numba")
    tree = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    alignment = {name: "ACGTRN-" for name in tree.get_tip_labels()}
    with search_configuration(SearchConfig(pruning_backend=backend)):
        context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
    groups = [(i, [i]) for i in range(tree.nnodes - 1)]
    if multi:
        groups = [(0, [0, 1])]
    return FixedEdgeLikelihood(context, np.array([n.dist for n in tree]), groups)


@pytest.mark.parametrize(
    "length,upper", [(0.0, 10.0), (0.1, 10.0), (10.0, 10.0), (0.0, 1e-15)]
)
@pytest.mark.parametrize("invalid_baseline", [False, True])
def test_cached_derivative_exact_report_and_counts(length, upper, invalid_baseline):
    """Match every report field and charged probe at ordinary and boundary points."""
    cache = make_cache()
    for group in range(len(cache.groups)):
        base = cache.objective(group, length)
        if invalid_baseline:
            base = np.inf
        before = cache.context.evaluations
        old = adaptive_derivative(
            lambda x, jac=False: cache.objective(group, x[0]),
            np.array([length]),
            0,
            [(0.0, upper)],
            1e-5,
            base,
        )
        charged = cache.context.evaluations - before
        before = cache.context.evaluations
        new = cache.adaptive_derivative(group, length, (0.0, upper), 1e-5, base)
        assert cache.context.evaluations - before == charged == old["evaluations"]
        assert old.keys() == new.keys()
        for key in old:
            np.testing.assert_equal(new[key], old[key], err_msg=key)


@pytest.mark.parametrize("kind", ["numpy", "mixture", "group", "unprepared"])
def test_unsupported_cache_declines_without_counting(kind):
    """Unsupported inputs retain the original verification path without work charges."""
    rates = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7) if kind == "mixture" else None
    )
    cache = make_cache(rates, "numpy" if kind == "numpy" else "numba", kind == "group")
    base = cache.objective(0, 0.1) if kind != "unprepared" else 0.0
    before = cache.context.evaluations
    assert cache.adaptive_derivative(0, 0.1, (0.0, 10.0), 1e-5, base) is None
    assert cache.context.evaluations == before


def test_invalid_compiled_transition_declines_for_reference_error():
    """Precision loss must return to the original error-reporting path."""
    cache = make_cache()
    baseline = cache.objective(0, 0.1)
    args = list(cache._active_probe_arguments)
    args[7] = np.full(4, np.nan)  # invalid stationary probabilities
    cache._active_probe_arguments = tuple(args)
    before = cache.context.evaluations
    assert cache.adaptive_derivative(0, 0.1, (0.0, 10.0), 1e-5, baseline) is None
    assert cache.context.evaluations == before


def test_joint_fit_retains_verification_report_and_work_counts(monkeypatch):
    """A complete fit retains exact reports, returned lengths, and work counts."""
    pytest.importorskip("numba")
    tree = toytree.rtree.unittree(6, seed=12).unroot()
    for n in tree[:-1]:
        n._dist *= 0.1
    model = toytree.infer.NucleotideModel(
        "HKY85", kappa=3, base_frequencies=[0.1, 0.2, 0.3, 0.4]
    )
    alignment = tree.pcm.simulate_sequence_alignment(300, model=model, seed=4)
    options = dict(model=model, fit_parameters=("kappa", "base_frequencies"), full=True)
    with search_configuration(SearchConfig(pruning_backend="numba")):
        actual = toytree.infer.fit_sequence_tree(tree, alignment, **options)
        monkeypatch.setattr(FixedEdgeLikelihood, "adaptive_derivative", lambda *a: None)
        expected = toytree.infer.fit_sequence_tree(tree, alignment, **options)
    np.testing.assert_equal(
        actual["solver"]["verification"], expected["solver"]["verification"]
    )
    assert actual["log_likelihood"] == expected["log_likelihood"]
    assert actual["tree"].write() == expected["tree"].write()
    for key in ("evaluations", "nfev", "njev"):
        if key in actual["solver"]:
            assert actual["solver"][key] == expected["solver"][key]

"""Independent derivatives of normalized models, transitions, and pruning."""

import numpy as np
import pytest
from scipy.linalg import expm_frechet

import toytree
from toytree.infer import NucleotideModel
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning


@pytest.mark.parametrize("kappa", [0.001, 1.0, 4.0, 1000.0])
@pytest.mark.parametrize(
    "selected", [("kappa",), ("base_frequencies",), ("kappa", "base_frequencies")]
)
def test_model_and_transition_derivatives(kappa, selected):
    """Check model coordinates and spectral derivatives independently."""
    model = NucleotideModel(
        "HKY85", kappa=kappa, base_frequencies=[0.35, 0.15, 0.2, 0.3]
    )
    coordinates = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
    values = coordinates.starts
    dq, dpi = coordinates.derivatives(values)
    tree = toytree.tree("(a:0,b:0.00000001,c:0.2,d:10);")
    context = _SequencePruning(
        tree, {n: "A" for n in tree.get_tip_labels()}, model, "likelihood"
    )
    lengths = np.array([n.dist for n in tree])
    derivatives = context._transition_derivatives(lengths, dq)
    for i in range(len(values)):
        a, b = values.copy(), values.copy()
        a[i] -= 1e-5
        b[i] += 1e-5
        low, high = coordinates.decode(a), coordinates.decode(b)
        np.testing.assert_allclose(
            dq[i], (high._q - low._q) / 2e-5, atol=2e-9, rtol=2e-6
        )
        np.testing.assert_allclose(dpi[i], (high._pi - low._pi) / 2e-5, atol=2e-11)
        for j, length in enumerate(lengths[:-1]):
            expected = expm_frechet(
                model._q * length, dq[i] * length, compute_expm=False
            )
            np.testing.assert_allclose(
                derivatives[j, i], expected, atol=2e-12, rtol=2e-8
            )
    np.testing.assert_allclose(dq.sum(axis=2), 0, atol=1e-14)


@pytest.mark.parametrize(
    "newick", ["(a:.1,b:.2,c:.3,d:.4);", "(((a:0):.1,b:.2):.15,(c:.3,d:.4):.1);", "a;"]
)
@pytest.mark.parametrize("ambiguity", ["missing", "likelihood"])
@pytest.mark.parametrize(
    "model_name,kappa,pi",
    [
        ("K80", 1, None),
        ("K80", 7, None),
        ("HKY85", 1, [0.25] * 4),
        ("HKY85", 5, [0.7, 0.1, 0.15, 0.05]),
        ("HKY85", 2, [0.000002, 0.3, 0.3, 0.399998]),
    ],
)
def test_full_pruning_score(newick, ambiguity, model_name, kappa, pi):
    """Include root priors, ambiguity, repeated eigenvalues, and rare bases."""
    tree = toytree.tree(newick)
    kwargs = {} if pi is None else {"base_frequencies": pi}
    model = NucleotideModel(model_name, kappa=kappa, **kwargs)
    selected = ("kappa",) if pi is None else ("kappa", "base_frequencies")
    coordinates = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
    alignment = dict(a="ARCN-AAT", b="GYAN?ATT", c="TVGN.GTT", d="BHGNNGTA")
    alignment = {n: alignment[n] for n in tree.get_tip_labels()}
    context = _SequencePruning(tree, alignment, model, ambiguity)
    lengths = np.array([n.dist for n in tree])
    values = coordinates.starts
    context.evaluate(lengths, True, coordinates.derivatives(values))
    score = context.model_scores.copy()
    for i in range(len(values)):
        a, b = values.copy(), values.copy()
        a[i] -= 1e-5
        b[i] += 1e-5
        context.model = coordinates.decode(a)
        low = context.counts @ context.evaluate(lengths)[0]
        context.model = coordinates.decode(b)
        high = context.counts @ context.evaluate(lengths)[0]
        assert score[i] == pytest.approx((high - low) / 2e-5, abs=2e-7, rel=2e-5)


@pytest.mark.parametrize("seed", [12, 24, 48])
def test_joint_fit_differential(seed):
    """Compare complete checked fits with the frozen numerical-gradient fitter."""
    import importlib.util
    from pathlib import Path

    from toytree.pcm import simulate_sequence_alignment

    path = Path(__file__).parents[2] / "validation/sequence_gradients/benchmark.py"
    spec = importlib.util.spec_from_file_location("gradient_benchmark", path)
    module = importlib.util.module_from_spec(spec)
    from validation.inference_cleanup.import_snapshot import exec_snapshot
    exec_snapshot(spec, module)
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
    model = NucleotideModel("HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    alignment = simulate_sequence_alignment(
        tree, nsites=500, model=model, seed=seed, return_type="alignment"
    )
    kwargs = dict(model=model, fit_parameters=("kappa", "base_frequencies"), full=True)
    original = tree.write()
    expected = module.reference().fit_sequence_tree(tree, alignment, **kwargs)
    actual = toytree.infer.fit_sequence_tree(tree, alignment, **kwargs)
    assert tree.write() == original
    assert actual["log_likelihood"] == pytest.approx(
        expected["log_likelihood"], abs=2e-5
    )
    np.testing.assert_allclose(
        actual["parameters"]["fitted"], expected["parameters"]["fitted"], atol=2e-4
    )
    np.testing.assert_allclose(
        actual["tree"].distance.get_tip_distance_matrix(),
        expected["tree"].distance.get_tip_distance_matrix(),
        atol=4e-4,
    )
    assert (
        actual["solver"]["total_likelihood_evaluations"]
        < expected["solver"]["total_likelihood_evaluations"]
    )


@pytest.mark.parametrize("length", [1e4, 1e100, 1e308])
def test_stationary_limit_derivatives(length):
    """Long branches converge to pi without amplifying stationary-mode noise."""
    model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    coordinates = ModelCoordinates(
        model, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
    )
    tree = toytree.tree("(a:1,b:1,c:1);")
    context = _SequencePruning(tree, dict(a="A", b="C", c="G"), model, "likelihood")
    dq, dpi = coordinates.derivatives(coordinates.starts)
    derivatives = context._transition_derivatives(np.full(tree.nnodes, length), dq)
    expected = np.broadcast_to(dpi[:, None, :], (4, 4, 4))
    for edge in derivatives:
        np.testing.assert_allclose(edge, expected, atol=2e-14)


def test_model_scores_do_not_depend_on_drawing_root():
    """Reversible model scores include the root prior but not root placement."""
    tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
    alignment = dict(a="ACGRN", b="ACGY?", c="ATGB-", d="TCAV.")
    model = NucleotideModel("HKY85", kappa=4, base_frequencies=[0.35, 0.15, 0.2, 0.3])
    coordinates = ModelCoordinates(
        model, ("kappa", "base_frequencies"), (0.001, 1000), 1e-6
    )
    scores = []
    for candidate in (tree, tree.root("a"), tree.root("c")):
        candidate.treenode._dist = 2.0
        context = _SequencePruning(candidate, alignment, model, "likelihood")
        context.evaluate(
            np.array([n.dist for n in candidate]),
            True,
            coordinates.derivatives(coordinates.starts),
        )
        scores.append(context.model_scores.copy())
    np.testing.assert_allclose(scores[0], scores[1], atol=1e-12)
    np.testing.assert_allclose(scores[0], scores[2], atol=1e-12)

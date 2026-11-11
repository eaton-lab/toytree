"""Independent derivatives and reference fits for F81, TN93, and GTR."""

import json
import warnings
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.linalg import expm_frechet

import toytree
from toytree.infer import NucleotideModel, SiteRateMixture
from toytree.infer.src.likelihood._sequence_parameters import ModelCoordinates
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.utils import ToytreeError

PI = [0.32, 0.18, 0.22, 0.28]
RATES = [1, 4, 1.5, 0.5, 2, 0.8]
CASES = [
    ("F81", ("base_frequencies",)),
    ("TN93", ("kappa",)),
    ("TN93", ("base_frequencies",)),
    ("TN93", ("kappa", "base_frequencies")),
    ("GTR", ("exchangeabilities",)),
    ("GTR", ("base_frequencies",)),
    ("GTR", ("exchangeabilities", "base_frequencies")),
]
ROOT = Path(__file__).parents[2] / "validation/reversible_parameters"


def make_model(name, symmetric=False):
    """Construct a model with unequal rates, or repeated eigenvalues."""
    kwargs = dict(base_frequencies=[0.25] * 4 if symmetric else PI)
    if name == "TN93":
        kwargs["kappa"] = (1, 1) if symmetric else (4, 2)
    if name == "GTR":
        kwargs["exchangeabilities"] = [1] * 6 if symmetric else RATES
    return NucleotideModel(name, **kwargs)


@pytest.mark.parametrize("name,selected", CASES)
@pytest.mark.parametrize("symmetric", [False, True])
def test_model_derivatives_and_transition_reference(name, selected, symmetric):
    """Compare normalized-Q derivatives and spectral Frechet derivatives."""
    model = make_model(name, symmetric)
    coords = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
    values = coords.starts
    dq, dpi = coords.derivatives(values)
    tree = toytree.tree("(a:0,b:.00000001,c:.2,d:10);")
    context = _SequencePruning(
        tree, dict(a="A", b="A", c="A", d="A"), model, "likelihood"
    )
    lengths = np.array([n.dist for n in tree])
    dp = context._transition_derivatives(lengths, dq)
    for i in range(len(values)):
        a, b = values.copy(), values.copy()
        a[i] -= 1e-5
        b[i] += 1e-5
        low, high = coords.decode(a), coords.decode(b)
        assert_allclose(
            dq[i], (high.q_matrix - low.q_matrix) / 2e-5, atol=3e-9, rtol=3e-6
        )
        assert_allclose(
            dpi[i], (high.base_frequencies - low.base_frequencies) / 2e-5, atol=3e-11
        )
        for j, d in enumerate(lengths[:-1]):
            expected = expm_frechet(model.q_matrix * d, dq[i] * d, compute_expm=False)
            assert_allclose(dp[j, i], expected, atol=3e-12, rtol=3e-8)
    assert_allclose(dq.sum(axis=2), 0, atol=1e-14)


@pytest.mark.parametrize("name,selected", CASES)
@pytest.mark.parametrize("mixture", [None, SiteRateMixture.discrete_gamma(0.5)])
def test_whole_tree_scores(name, selected, mixture):
    """Include uncertainty, root priors and gamma responsibilities in scores."""
    model = make_model(name)
    coords = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
    tree = toytree.tree("(((a:0):.1,b:.2):.1,(c:.3,d:.1):.1):.8;")
    alignment = toytree.Alignment.from_string(
        ">a\nACGRN-AT\n>b\nGYCN?ATT\n>c\nTVGN.GTT\n>d\nBHGNNGTA\n"
    )
    context = _SequencePruning(tree, alignment, model, "likelihood", mixture)
    lengths = np.array([n.dist for n in tree])
    values = coords.starts
    context.evaluate(lengths, True, coords.derivatives(values))
    score = context.model_scores.copy()
    for i in range(len(values)):
        a, b = values.copy(), values.copy()
        a[i] -= 1e-5
        b[i] += 1e-5
        context.model = coords.decode(a)
        low = context.counts @ context.evaluate(lengths)[0]
        context.model = coords.decode(b)
        high = context.counts @ context.evaluate(lengths)[0]
        assert_allclose(score[i], (high - low) / 2e-5, atol=2e-7, rtol=1e-5)


@pytest.mark.parametrize("mode", ["F81", "TN93", "GTR", "GTR_gamma"])
def test_phangorn_fits(mode):
    """Compare fitted likelihoods, relative rates, frequencies, shape and paths."""
    ref = json.loads((ROOT / "references.json").read_text())
    expected = next(row for row in ref["fits"] if row["mode"] == mode)
    name = mode.split("_")[0]
    kwargs = dict(base_frequencies=[0.25] * 4)
    if name == "GTR":
        kwargs["exchangeabilities"] = [1] * 6
    model = NucleotideModel(name, **kwargs)
    selected = (
        ("base_frequencies",)
        if name == "F81"
        else ("kappa", "base_frequencies")
        if name == "TN93"
        else ("exchangeabilities", "base_frequencies")
    )
    tree = toytree.tree(ref["tree"])
    original = tree.write()
    q = model.q_matrix.copy()
    data = toytree.Alignment(ref["alignment"])
    fit = toytree.infer.fit_sequence_tree(
        tree,
        data,
        model=model,
        fit_parameters=selected,
        rate_mixture=SiteRateMixture.discrete_gamma(1) if mode == "GTR_gamma" else None,
        fit_alpha=mode == "GTR_gamma",
        tol=1e-8,
        full=True,
    )
    assert_allclose(
        fit["log_likelihood"], expected["log_likelihood"], atol=3e-5, rtol=0
    )
    rates = fit["exchangeabilities"] / fit["exchangeabilities"][-1]
    assert_allclose(
        rates,
        [expected["r_" + p] for p in ["AC", "AG", "AT", "CG", "CT", "GT"]],
        atol=3e-3,
        rtol=0,
    )
    assert_allclose(
        fit["base_frequencies"], [expected[b] for b in "ACGT"], atol=2e-4, rtol=0
    )
    if mode == "GTR_gamma":
        assert_allclose(fit["rate_mixture"].alpha, expected["alpha"], atol=3e-3, rtol=0)
    other = toytree.tree(expected["newick"])
    for a in tree.get_tip_labels():
        for b in tree.get_tip_labels():
            assert_allclose(
                fit["tree"].distance.get_node_distance(a, b),
                other.distance.get_node_distance(a, b),
                atol=4e-4,
                rtol=0,
            )
    assert tree.write() == original
    assert_allclose(model.q_matrix, q, atol=0)
    rescored = toytree.infer.sequence_tree_loglikelihood(
        fit["tree"], data, model=fit["fitted_model"], rate_mixture=fit["rate_mixture"]
    )
    assert_allclose(rescored, fit["log_likelihood"], atol=1e-9)
    if name == "GTR":
        assert fit["parameters"].loc["r_GT", "fitted"] == 1
        assert not fit["parameters"].loc["r_GT", "estimated"]


def test_scale_invariance_and_selection_order():
    """Five independent GTR ratios remove the common rate scale."""
    states = []
    for factor in [1e-200, 1, 1e200]:
        model = NucleotideModel(
            "GTR", base_frequencies=PI, exchangeabilities=np.array(RATES) * factor
        )
        for selected in [
            ("exchangeabilities", "base_frequencies"),
            ("base_frequencies", "exchangeabilities"),
        ]:
            coords = ModelCoordinates(model, selected, (0.001, 1000), 1e-6)
            assert len(coords.starts) == 8
            states.append((coords.starts, coords.decode(coords.starts).q_matrix))
    for values, q in states:
        assert_allclose(values, states[0][0], atol=1e-14)
        assert_allclose(q, states[0][1], atol=1e-14)


def test_nested_model_reductions():
    """F81, HKY85 and TN93 arise at their constrained GTR rates."""
    hky = NucleotideModel("HKY85", base_frequencies=PI, kappa=3)
    tn = NucleotideModel("TN93", base_frequencies=PI, kappa=(3, 3))
    gtr = NucleotideModel(
        "GTR", base_frequencies=PI, exchangeabilities=[1, 3, 1, 1, 3, 1]
    )
    assert_allclose(hky.q_matrix, tn.q_matrix, atol=1e-15)
    assert_allclose(hky.q_matrix, gtr.q_matrix, atol=1e-15)
    f81 = NucleotideModel("F81", base_frequencies=PI)
    unit = NucleotideModel("GTR", base_frequencies=PI, exchangeabilities=[1] * 6)
    assert_allclose(f81.q_matrix, unit.q_matrix, atol=1e-15)
    h = ModelCoordinates(hky, ("kappa",), (0.001, 1000), 1e-6)
    t = ModelCoordinates(tn, ("kappa",), (0.001, 1000), 1e-6)
    assert_allclose(
        h.derivatives(h.starts)[0][0],
        t.derivatives(t.starts)[0].sum(axis=0),
        atol=1e-15,
    )


@pytest.mark.parametrize(
    "bounds",
    [(0, 1), (1, 1), (2, 3), (1, np.inf), (True, 3), (-1, 3), ("bad", 2), (1, 2, 3)],
)
def test_bad_rate_bounds(bounds):
    """Reject invalid or incompatible bounds without clipping starting ratios."""
    with pytest.raises(ToytreeError, match="exchangeability_bounds"):
        ModelCoordinates(
            make_model("GTR"), ("exchangeabilities",), (0.001, 1000), 1e-6, bounds
        )


@pytest.mark.parametrize(
    "name,selected",
    [
        ("F81", ("kappa",)),
        ("TN93", ("exchangeabilities",)),
        ("GTR", ("kappa",)),
        ("GTR", ("exchangeabilities", "exchangeabilities")),
    ],
)
def test_unsupported_selections(name, selected):
    """Reject selections that would silently fit a different family."""
    with pytest.raises(ToytreeError):
        ModelCoordinates(make_model(name), selected, (0.001, 1000), 1e-6)


def test_profile_and_workflow_routing():
    """Forward GTR coordinates and their bounds through existing entry points."""
    tree = toytree.tree("((a:.1,b:.15):.1,c:.25,d:.2);")
    model = make_model("GTR")
    data = tree.pcm.simulate_sequence_alignment(
        1000, model=model, seed=52, return_type="alignment"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        profile = toytree.infer.profile_sequence_tree_alpha(
            tree,
            data,
            [1, 5],
            model=model,
            fit_parameters=("exchangeabilities",),
            exchangeability_bounds=(0.01, 100),
            full=True,
        )
        flow = toytree.infer.infer_distance_tree(
            data,
            branch_lengths="likelihood",
            model=model,
            fixed_parameters=("base_frequencies",),
            fit_kwargs=dict(
                exchangeability_bounds=(0.01, 100),
            ),
            full=True,
        )
    for fit in [*profile["fits"], flow["fitting"]["likelihood"]]:
        assert fit["parameters"].loc["r_AG", "estimated"]
        assert fit["parameters"].loc["r_AG", "lower"] == 0.01
        assert fit["parameters"].loc["r_AG", "upper"] == 100


def test_fixed_extreme_gtr_scale_frequency_derivatives():
    """Frequency-only fitting does not overflow fixed unnormalized GTR rates."""
    model = NucleotideModel(
        "GTR",
        base_frequencies=[2e-6, 0.3, 0.3, 0.399998],
        exchangeabilities=np.array(RATES) * 1e250,
    )
    coordinates = ModelCoordinates(model, ("base_frequencies",), (0.001, 1000), 1e-6)
    dq, dpi = coordinates.derivatives(coordinates.starts)
    for i in range(3):
        a, b = coordinates.starts.copy(), coordinates.starts.copy()
        a[i] -= 1e-5
        b[i] += 1e-5
        low, high = coordinates.decode(a), coordinates.decode(b)
        assert_allclose(
            dq[i], (high.q_matrix - low.q_matrix) / 2e-5, atol=3e-9, rtol=3e-5
        )
    assert np.isfinite(dq).all() and np.isfinite(dpi).all()


def test_gtr_ratio_bound_is_reported():
    """Constrained rates retain meaningful GT-reference boundary diagnostics."""
    tree = toytree.tree("(((a:.1,b:.15):.08,c:.2):.12,d:.25,(e:.12,f:.18):.1);")
    generating = NucleotideModel(
        "GTR", base_frequencies=PI, exchangeabilities=[1, 20, 1, 1, 2, 1]
    )
    starting = NucleotideModel("GTR", base_frequencies=PI, exchangeabilities=[1] * 6)
    data = tree.pcm.simulate_sequence_alignment(
        3000, model=generating, seed=14, return_type="alignment"
    )
    with pytest.warns(UserWarning, match="boundary"):
        fit = toytree.infer.fit_sequence_tree(
            tree,
            data,
            model=starting,
            fit_parameters=("exchangeabilities",),
            exchangeability_bounds=(0.5, 2),
            full=True,
        )
    assert fit["parameters"].loc["r_AG", "at_bound"]
    assert_allclose(fit["parameters"].loc["r_AG", "fitted"], 2, atol=1e-7)
    assert not fit["parameters"].loc["r_GT", "at_bound"]

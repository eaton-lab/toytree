"""Gamma quadrature, derivatives, fitting, and independent reference checks."""

import json
from pathlib import Path

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.stats import gamma

import toytree
from toytree.infer import NucleotideModel, SiteRateMixture
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning
from toytree.utils import ToytreeError

TREE = "((a:.15,b:.25):.15,c:.3,d:.2);"
REFERENCE = Path(__file__).parents[2] / "validation/gamma_site_rates/references.json"


@pytest.mark.parametrize("alpha", [0, -1, np.nan, np.inf, True, "1", None])
def test_invalid_shape(alpha):
    """Invalid shape."""
    with pytest.raises(ToytreeError):
        SiteRateMixture.discrete_gamma(alpha)


@pytest.mark.parametrize("k", [0, -1, 1.5, True, "4"])
def test_invalid_categories(k):
    """Invalid categories."""
    with pytest.raises(ToytreeError):
        SiteRateMixture.discrete_gamma(1, k)


@pytest.mark.parametrize("alpha", [0.05, 0.5, 1, 10, 100])
def test_conditional_means_by_independent_integration(alpha):
    """Conditional means by independent integration."""
    mixture = SiteRateMixture.discrete_gamma(alpha)
    cuts = gamma.ppf(np.linspace(0, 1, 5), alpha, scale=1 / alpha)
    expected = [
        4
        * quad(lambda x: x * gamma.pdf(x, alpha, scale=1 / alpha), a, b, epsabs=1e-12)[
            0
        ]
        for a, b in zip(cuts[:-1], cuts[1:])
    ]
    assert_allclose(mixture.rates, expected, rtol=1e-8, atol=1e-12)
    assert_allclose(np.dot(mixture.rates, mixture.weights), 1, atol=1e-15)
    assert np.all(np.diff(mixture.rates) > 0)
    assert mixture.alpha == alpha
    assert SiteRateMixture.discrete_gamma(alpha, 1).rates == (1.0,)


def test_unrepresentable_shape_and_homogeneous_limit():
    """Unrepresentable shape and homogeneous limit."""
    with pytest.raises(ToytreeError, match="precision"):
        SiteRateMixture.discrete_gamma(1e-10)
    tree = toytree.tree(TREE)
    alignment = tree.pcm.simulate_sequence_alignment(100, seed=4)
    homogeneous = toytree.infer.sequence_tree_loglikelihood(tree, alignment)
    approximate = toytree.infer.sequence_tree_loglikelihood(
        tree, alignment, rate_mixture=SiteRateMixture.discrete_gamma(1e6)
    )
    assert abs(homogeneous - approximate) < 0.001


def test_versioned_phangorn_rates_and_fit():
    """Versioned phangorn rates and fit."""
    reference = json.loads(REFERENCE.read_text())
    for row in reference["rates"]:
        mixture = SiteRateMixture.discrete_gamma(row["alpha"], row["k"])
        assert_allclose(
            mixture.rates[row["category"] - 1], row["rate"], rtol=2e-12, atol=1e-14
        )
    tree = toytree.tree(reference["tree"])
    mixture = SiteRateMixture.discrete_gamma(0.5)
    score = toytree.infer.sequence_tree_loglikelihood(
        tree, reference["alignment"], rate_mixture=mixture
    )
    assert_allclose(
        score, reference["fit"]["initial_log_likelihood"], atol=1e-8, rtol=0
    )
    fitted = toytree.infer.fit_sequence_tree(
        tree, reference["alignment"], rate_mixture=mixture, fit_alpha=True, full=True
    )
    assert_allclose(
        fitted["log_likelihood"], reference["fit"]["log_likelihood"], atol=2e-5, rtol=0
    )
    assert_allclose(
        fitted["rate_mixture"].alpha, reference["fit"]["alpha"], atol=2e-4, rtol=0
    )
    other = toytree.tree(reference["fit"]["newick"])
    names = tree.get_tip_labels()
    for a in names:
        for b in names:
            assert_allclose(
                fitted["tree"].distance.get_node_distance(a, b),
                other.distance.get_node_distance(a, b),
                atol=2e-4,
                rtol=0,
            )


@pytest.mark.parametrize("alpha", [0.05, 0.5, 10, 100])
def test_log_alpha_chain_rule(alpha):
    """Log alpha chain rule."""
    tree = toytree.tree(TREE)
    alignment = tree.pcm.simulate_sequence_alignment(100, seed=2)
    context = _SequencePruning(
        tree, alignment, None, "likelihood", SiteRateMixture.discrete_gamma(alpha)
    )
    lengths = np.array([n.dist for n in tree])
    h = 1e-5
    a = SiteRateMixture.discrete_gamma(alpha * np.exp(-h))
    b = SiteRateMixture.discrete_gamma(alpha * np.exp(h))
    derivatives = (np.array(b.rates) - a.rates) / (2 * h)
    context.evaluate(lengths, gradient=True, rate_derivatives=derivatives)
    analytic = context.alpha_score
    scores = []
    for shift in [-1e-4, 1e-4]:
        context.rate_mixture = SiteRateMixture.discrete_gamma(alpha * np.exp(shift))
        scores.append(context.counts @ context.evaluate(lengths)[0])
    assert_allclose(analytic, (scores[1] - scores[0]) / 2e-4, rtol=2e-5, atol=2e-6)


@pytest.mark.parametrize(
    "options",
    [
        {"fit_alpha": 1},
        {"fit_alpha": True},
        {"fit_alpha": True, "rate_mixture": SiteRateMixture([1, 2])},
        {"fit_alpha": True, "rate_mixture": SiteRateMixture.discrete_gamma(1, 1)},
        *[
            {
                "fit_alpha": True,
                "rate_mixture": SiteRateMixture.discrete_gamma(1),
                "alpha_bounds": bounds,
            }
            for bounds in [
                (2, 3),
                (1, 1),
                (0, 1),
                (1, np.inf),
                (True, False),
                ("a", "b"),
                (1, 2, 3),
            ]
        ],
    ],
)
def test_invalid_fit_options(options):
    """Invalid fit options."""
    tree = toytree.tree(TREE)
    alignment = tree.pcm.simulate_sequence_alignment(50, seed=4)
    with pytest.raises(ToytreeError):
        toytree.infer.fit_sequence_tree(tree, alignment, **options)


def test_joint_model_shape_fit_ownership_rescoring_and_fixed_shape():
    """Joint model shape fit ownership rescoring and fixed shape."""
    tree = toytree.tree(TREE)
    tree.treenode._dist = 1.2
    original = tree.write()
    model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3])
    mixture = SiteRateMixture.discrete_gamma(0.7)
    alignment = tree.pcm.simulate_sequence_alignment(
        2000, model=model, rate_mixture=mixture, seed=38, return_type="alignment"
    )
    raw = alignment.to_numpy()
    fit = toytree.infer.fit_sequence_tree(
        tree,
        alignment,
        model=model,
        rate_mixture=mixture,
        fit_alpha=True,
        fit_parameters=("kappa", "base_frequencies"),
        full=True,
    )
    assert fit["parameters"].loc["alpha", "estimated"]
    assert fit["parameters"].loc["kappa", "estimated"]
    assert fit["tree"].treenode.dist == 1.2
    assert tree.write() == original
    assert_allclose(raw.view("uint8"), alignment.to_numpy().view("uint8"))
    assert mixture.alpha == 0.7
    score = toytree.infer.sequence_tree_loglikelihood(
        fit["tree"],
        alignment,
        model=fit["fitted_model"],
        rate_mixture=fit["rate_mixture"],
    )
    assert_allclose(score, fit["log_likelihood"], atol=1e-9)
    assert fit["log_likelihood"] >= fit["initial_log_likelihood"]
    fixed = toytree.infer.fit_sequence_tree(
        tree, alignment, model=model, rate_mixture=mixture, full=True
    )
    assert not fixed["parameters"].loc["alpha", "estimated"]
    assert fixed["rate_mixture"] == mixture


def test_boundary_is_reported():
    """Boundary is reported."""
    tree = toytree.tree(TREE)
    data = tree.pcm.simulate_sequence_alignment(
        2000, rate_mixture=SiteRateMixture.discrete_gamma(0.2), seed=12
    )
    with pytest.warns(UserWarning, match="boundary"):
        fit = toytree.infer.fit_sequence_tree(
            tree,
            data,
            rate_mixture=SiteRateMixture.discrete_gamma(1.5),
            fit_alpha=True,
            alpha_bounds=(1, 2),
            full=True,
        )
    assert fit["parameters"].loc["alpha", "at_bound"]
    assert_allclose(fit["rate_mixture"].alpha, 1, atol=1e-7)


def test_workflow_routes_alpha_options():
    """The primary likelihood fit receives alpha options through the workflow."""
    tree = toytree.tree(TREE)
    mixture = SiteRateMixture.discrete_gamma(0.5)
    data = tree.pcm.simulate_sequence_alignment(
        1000, rate_mixture=mixture, seed=12, return_type="alignment"
    )
    workflow = toytree.infer.infer_distance_tree(
        data,
        distance_method="likelihood",
        branch_lengths="likelihood",
        model=NucleotideModel(),
        rate_mixture=SiteRateMixture.discrete_gamma(1),
        fit_kwargs=dict(
            alpha_bounds=(0.1, 20),
        ),
        full=True,
    )
    result = workflow["fitting"]["likelihood"]
    assert result["parameters"].loc["alpha", "estimated"]
    assert result["parameters"].loc["alpha", "lower"] == 0.1
    assert result["rate_mixture"].alpha != 1

"""Independent deterministic targets for private fixed-cut liability pruning."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.special import ndtr
from scipy.stats import norm

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from toytree.utils import ToytreeError
from validation.pcm_inference.research.threshold._threshold_pruning import (
    prune_threshold,
    refinement_study,
)
from validation.pcm_inference.threshold_references import star_root_moments

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research

FIXTURES = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
CASES = pd.read_csv(FIXTURES / "r_threshold_cases.csv").set_index("case")
TRAITS = pd.read_csv(FIXTURES / "r_threshold_traits.csv")
POSTERIORS = pd.read_csv(FIXTURES / "r_threshold_posteriors.csv")


def make_model(newick="((a:.4,b:.8):.3,c:1.5);", data=None, **kwargs):
    """Build a small fixed-cut model with optional known observations."""
    tree = toytree.tree(newick)
    if data is None:
        data = pd.Series(np.nan, index=range(tree.nnodes))
    return ThresholdTreeModel(tree, data, 3, thresholds=[0, 0.8], **kwargs)


@pytest.mark.parametrize("case", CASES.index)
def test_likelihood_and_ancestral_categories_match_r_rectangles(case):
    """Compare independent R rectangles under matching conditioning."""
    row = CASES.loc[case]
    tree = toytree.tree(row.newick)
    ids = {"|".join(sorted(n.get_leaf_names())): n.idx for n in tree}
    data = pd.Series(
        {
            ids[r.node]: np.nan if r.state < 0 else int(r.state)
            for r in TRAITS[TRAITS.case == case].itertuples()
        }
    )
    cuts = list(map(float, row.thresholds.split(";")))
    model = ThresholdTreeModel(
        tree,
        data,
        len(cuts) + 1,
        thresholds=cuts,
        root_state=row.root_mean if row.root_sd == 0 else None,
        priors=dict(root_mean=row.root_mean, root_sd=row.root_sd or 2.0),
    )
    fit = prune_threshold(model, order=128, tail_sd=10)
    assert np.exp(fit.log_likelihood) == pytest.approx(
        row.probability,
        abs=2e-9,
        rel=0,
    )
    for ref in POSTERIORS[POSTERIORS.case == case].itertuples():
        node = ids[ref.node]
        if node >= tree.ntips:
            assert fit.ancestral.loc[node, "probabilities"][ref.state] == (
                pytest.approx(ref.posterior, abs=2e-7, rel=0)
            )
    assert fit.diagnostics["max_normalization_residual"] < 1e-12


@pytest.mark.parametrize("fixed", [None, 0.2])
@pytest.mark.parametrize(
    "newick",
    [
        "((a:.4,b:.8):.3,c:1.5);",
        "((a:0,b:.8):0,(c:.3,d:.5):.7);",
        "(a:.3,b:.7,c:1.2,d:.5);",
    ],
)
def test_missing_observations_recover_prior_gaussian(newick, fixed):
    """Recover analytic prior distributions when data convey no information."""
    model = make_model(
        newick, root_state=fixed, priors=dict(root_mean=0.2, root_sd=1.3)
    )
    fit = prune_threshold(model, order=128, tail_sd=10)
    assert fit.log_likelihood == pytest.approx(0.0, abs=1e-11)
    for nodeidx, row in fit.ancestral.iterrows():
        node = model.tree[nodeidx]
        duration = sum(n.dist for n in [node, *node.get_ancestors()] if n.up)
        variance = duration + (1.3**2 if fixed is None else 0)
        assert row["mean"] == pytest.approx(0.2, abs=1e-11)
        assert row["sd"] == pytest.approx(np.sqrt(variance), abs=1e-10)
        if variance:
            expected = np.diff(
                ndtr((np.r_[-np.inf, 0, 0.8, np.inf] - 0.2) / np.sqrt(variance))
            )
        else:
            expected = [0, 1, 0]
        np.testing.assert_allclose(row.probabilities, expected, atol=1e-11, rtol=0)


@pytest.mark.parametrize("root_interval", [(-np.inf, np.inf), (0, 0.8)])
def test_star_against_scalar_integration(root_interval):
    """Check evidence and moments using an independent adaptive integral."""
    data = pd.Series({0: 0, 1: 1, 2: 2, 3: np.nan})
    if np.isfinite(root_interval[0]):
        data[3] = 1
    model = make_model(
        "(a:.2,b:.7,c:1.4);", data, priors=dict(root_mean=0.3, root_sd=1.2)
    )
    fit = prune_threshold(model, order=128, tail_sd=10)
    ref = star_root_moments(
        [0.2, 0.7, 1.4],
        [0, 1, 2],
        [0, 0.8],
        root_mean=0.3,
        root_sd=1.2,
        root_interval=root_interval,
    )
    row = fit.ancestral.loc[3]
    assert np.exp(fit.log_likelihood) == pytest.approx(ref["probability"], abs=1e-12)
    assert row["mean"] == pytest.approx(ref["mean"], abs=1e-11)
    assert row["sd"] ** 2 == pytest.approx(ref["variance"], abs=1e-11)
    edges = [-np.inf, 0, 0.8, np.inf]
    for i in range(3):
        part = star_root_moments(
            [0.2, 0.7, 1.4],
            [0, 1, 2],
            [0, 0.8],
            root_mean=0.3,
            root_sd=1.2,
            root_interval=(
                max(edges[i], root_interval[0]),
                min(edges[i + 1], root_interval[1]),
            ),
        )
        assert row.probabilities[i] == pytest.approx(
            part["probability"] / ref["probability"],
            abs=1e-11,
        )


def test_one_tip_conditioning_matches_dense_gaussian():
    """Independent shared-edge covariance and truncated-normal moments."""
    tree = toytree.tree("((a:.4,b:.8):.3,(c:.5,d:1.1):.7);")
    model = ThresholdTreeModel(
        tree,
        pd.Series({"a": 1}),
        2,
        thresholds=[0],
        priors=dict(root_mean=0.3, root_sd=1.2),
    )
    fit = prune_threshold(model, order=128, tail_sd=10)
    paths = [{n.idx for n in [node, *node.get_ancestors()] if n.up} for node in tree]
    covariance = np.array(
        [[1.2**2 + sum(tree[e].dist for e in a & b) for b in paths] for a in paths]
    )
    vy = covariance[0, 0]
    alpha = -0.3 / np.sqrt(vy)
    mills = norm.pdf(alpha) / norm.sf(alpha)
    assert fit.log_likelihood == pytest.approx(norm.logsf(alpha), abs=1e-11)
    for nodeidx, row in fit.ancestral.iterrows():
        cross = covariance[nodeidx, 0]
        mean = 0.3 + cross / np.sqrt(vy) * mills
        variance = covariance[nodeidx, nodeidx] + cross**2 / vy * (
            alpha * mills - mills**2
        )
        assert row["mean"] == pytest.approx(mean, abs=1e-10)
        assert row["sd"] ** 2 == pytest.approx(variance, abs=1e-10)

        # The full marginal density follows from conditioning the independent
        # dense bivariate Normal reference on the observed tip event Y > 0.
        vx = covariance[nodeidx, nodeidx]
        group = fit.node_groups[nodeidx]
        x = fit.grids[group]
        conditional_mean = 0.3 + cross / vx * (x - 0.3)
        conditional_sd = np.sqrt(vy - cross**2 / vx)
        log_density = (
            norm.logpdf(x, 0.3, np.sqrt(vx))
            + norm.logcdf(conditional_mean / conditional_sd)
            - norm.logsf(alpha)
        )
        # Compare the bulk, where the finite-domain approximation is relevant
        # to posterior interpretation rather than vanishing extreme-tail mass.
        bulk = np.abs((x - 0.3) / np.sqrt(vx)) <= 4
        np.testing.assert_allclose(
            fit.log_densities[group][bulk],
            log_density[bulk],
            atol=1e-10,
            rtol=0,
        )


def test_log_arithmetic_survives_polytomy_underflow():
    """Preserve tiny observation probabilities through sums of logarithms."""
    n = 2000
    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(n)) + ");")
    model = ThresholdTreeModel(
        tree,
        pd.Series(np.arange(n) % 2, index=range(n)),
        2,
        thresholds=[0],
        root_state=0,
    )
    fit = prune_threshold(model)
    assert np.exp(fit.log_likelihood) == 0
    assert fit.log_likelihood == pytest.approx(n * np.log(0.5), abs=1e-9)
    assert fit.ancestral.iloc[0].probabilities == (0.0, 1.0)
    assert fit.point_groups == (model.root,)


def test_labeled_alignment_and_state_order():
    """Reordered labeled observations preserve liability category order."""
    tree = toytree.tree("((a:.4,b:.8):.3,c:1.5);")
    categories = ["low", "medium", "high"]
    ordered = pd.Series(
        pd.Categorical(["low", "high", "medium"], categories=categories, ordered=True),
        index=["a", "b", "c"],
    )
    a = ThresholdTreeModel(tree, ordered, 3, thresholds=[0, 0.8])
    b = ThresholdTreeModel(tree, ordered.iloc[::-1], 3, thresholds=[0, 0.8])
    fa, fb = prune_threshold(a), prune_threshold(b)
    assert fa.state_labels == tuple(categories)
    assert fa.ancestral.attrs["state_labels"] == tuple(categories)
    assert fa.log_likelihood == fb.log_likelihood
    pd.testing.assert_frame_equal(fa.ancestral, fb.ancestral)


def test_zero_edges_exact_but_short_positive_edges_not_contracted():
    """Contract exact zeros and reject inaccurate short-edge approximations."""
    zero = make_model("((a:0,b:.8):0,c:1.5);", pd.Series({"a": 1, "c": 2}))
    fit = prune_threshold(zero)
    assert zero.ngroups == 3
    pd.testing.assert_series_equal(
        fit.ancestral.iloc[0],
        fit.ancestral.iloc[1],
        check_names=False,
    )
    short = make_model("((a:.4,b:.8):.00000001,c:1.5);")
    study = refinement_study(short, orders=(16, 32), tail_sds=(8, 10))
    assert short.ngroups == short.tree.nnodes
    assert not study["stable"]
    assert study["result"].diagnostics["max_kernel_mass_error"] > 0.1


def test_resolution_and_domain_checks_separate():
    """Resolve integration accuracy separately from omitted tails."""
    model = make_model(data=pd.Series({"a": 0, "b": 1, "c": 2}))
    good = refinement_study(model, orders=(64, 128), tail_sds=(8, 10))
    assert good["stable"]
    assert good["result"].diagnostics["stable"]
    assert len(good["evaluations"]) == 4
    bad = refinement_study(model, orders=(64, 128), tail_sds=(0.5, 1.0))
    assert not bad["stable"]
    assert bad["domain_change"]["loglik_change"] > 0.01


def test_domain_missing_support_retained_as_failure():
    """Keep failed narrow domains visible when wider evaluations succeed."""
    model = make_model(
        data=pd.Series({3: 2}), priors=dict(root_mean=-10.0, root_sd=1.0)
    )
    study = refinement_study(model, orders=(32, 64), tail_sds=(1, 16))
    table = study["evaluations"]
    assert table.iloc[:2].error.str.contains("misses observed support").all()
    assert study["result"] is not None
    assert not study["stable"]


def test_memory_blocking_and_likelihood_only():
    """Memory controls and skipping reconstruction preserve evidence."""
    model = make_model(data=pd.Series({"a": 0, "b": 1, "c": 2}))
    a = prune_threshold(model, order=64, block_size=1)
    b = prune_threshold(model, order=64, block_size=1000)
    c = prune_threshold(model, order=64, reconstruct=False)
    assert a.log_likelihood == b.log_likelihood == c.log_likelihood
    np.testing.assert_allclose(
        a.ancestral[["mean", "sd"]], b.ancestral[["mean", "sd"]], atol=1e-14
    )
    assert c.ancestral.empty and not c.grids and not c.log_densities


@pytest.mark.parametrize(
    "kwargs",
    [
        {"order": 3},
        {"order": True},
        {"order": 2.5},
        {"tail_sd": 0},
        {"tail_sd": np.inf},
        {"block_size": 0},
        {"max_points": 4},
        {"reconstruct": "yes"},
    ],
)
def test_invalid_evaluation_controls(kwargs):
    """Reject invalid numerical controls without coercing them."""
    with pytest.raises(ToytreeError):
        prune_threshold(make_model(), **kwargs)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"orders": (64,)},
        {"orders": (64, 32)},
        {"orders": (2, 64)},
        {"tail_sds": (8,)},
        {"tail_sds": (-1, 8)},
        {"tail_sds": (8, 8)},
        {"loglik_tolerance": 0},
        {"reconstruct": False},
    ],
)
def test_invalid_refinement_controls(kwargs):
    """Require an interpretable refinement design and positive tolerances."""
    with pytest.raises(ToytreeError):
        refinement_study(make_model(), **kwargs)


def test_free_cuts_and_nonmodels_rejected():
    """Integrate liabilities at fixed cutpoints only."""
    tree = toytree.tree("(a:1,b:1);")
    free = ThresholdTreeModel(tree, pd.Series({"a": 0, "b": 2}), 3)
    for model in (free, None):
        with pytest.raises(ToytreeError, match="fixed"):
            prune_threshold(model)
        with pytest.raises(ToytreeError, match="fixed"):
            refinement_study(model)


@pytest.mark.parametrize("units", [1e-6, 1e6])
def test_branch_liability_unit_equivariance(units):
    """Changing branch units rescales liabilities but preserves event evidence."""
    tree = toytree.tree("((a:.4,b:.8):.3,c:1.5);")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    baseline = ThresholdTreeModel(
        tree,
        data,
        3,
        thresholds=[0, 0.8],
        priors=dict(root_mean=0.2, root_sd=1.3),
    )
    expected = prune_threshold(baseline, order=128, tail_sd=10)
    for node in tree[:-1]:
        node._dist *= units
    tree._update()
    scale = np.sqrt(units)
    scaled = ThresholdTreeModel(
        tree,
        data,
        3,
        thresholds=[0, 0.8 * scale],
        priors=dict(root_mean=0.2 * scale, root_sd=1.3 * scale),
    )
    result = prune_threshold(scaled, order=128, tail_sd=10)
    assert result.log_likelihood == pytest.approx(expected.log_likelihood, abs=1e-11)
    np.testing.assert_allclose(
        result.ancestral.probabilities.tolist(),
        expected.ancestral.probabilities.tolist(),
        atol=1e-11,
    )
    np.testing.assert_allclose(
        result.ancestral[["mean", "sd"]] / scale,
        expected.ancestral[["mean", "sd"]],
        atol=1e-11,
    )


@pytest.mark.parametrize("root_sd", [1e-150, 1e154])
def test_extreme_representable_units_preserve_gaussian_evidence(root_sd):
    """Standardize before squaring liabilities even when tail squares overflow."""
    duration = root_sd**2 * 0.01
    tree = toytree.tree(f"(a:{duration:.17g},b:{duration:.17g});")
    model = ThresholdTreeModel(
        tree,
        pd.Series({"a": np.nan, "b": np.nan}),
        2,
        thresholds=[0],
        priors=dict(root_mean=0.0, root_sd=root_sd),
    )
    with np.errstate(over="raise", invalid="raise"):
        fit = prune_threshold(model, order=128, tail_sd=10)
    assert fit.log_likelihood == pytest.approx(0, abs=1e-11)
    row = fit.ancestral.iloc[0]
    assert row["sd"] / root_sd == pytest.approx(1.0, abs=1e-11)
    assert abs(row["mean"] / root_sd) < 1e-11
    np.testing.assert_allclose(row.probabilities, [0.5, 0.5], atol=1e-11)

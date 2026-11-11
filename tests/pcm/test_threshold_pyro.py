"""Independent density/Jacobian/gradient checks for the optional threshold adapter."""

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.optimize._numdiff import approx_derivative
from scipy.stats import multivariate_normal, norm

import toytree
from toytree.pcm.src.threshold._threshold_model import ThresholdTreeModel
from validation.pcm_inference.research.threshold._threshold_pyro import (
    ThresholdNUTSAdapter,
    normal_log_interval,
    sample_threshold_nuts,
)

# Archived algorithms and experiment replay are opt-in release checks.
pytestmark = pytest.mark.threshold_research

pytest.importorskip("pyro")


def density_reference(adapter, position):
    """Dense Gaussian ancestor density with separately integrated tip intervals.

    Path intersections construct covariance directly from the original tree.
    A finite-difference Jacobian checks the adapter's change of coordinates.
    No production Gaussian, pruning, or interval-probability helper is used.
    """
    model = adapter.model
    names = list(position)
    lengths = [position[n].numel() for n in names]
    vector = (
        np.concatenate([position[n].detach().numpy().ravel() for n in names])
        if names
        else np.array([])
    )

    def transform(x):
        blocks = np.split(x, np.cumsum(lengths)[:-1]) if names else []
        tensors = {n: adapter.tensor(v) for n, v in zip(names, blocks)}
        logs, cuts, latent, _ = adapter.decode(tensors)
        return logs.numpy(), cuts.numpy(), latent.numpy()

    def change_coordinates(x):
        logs, _, latent = transform(x)
        return np.r_[logs, [latent[adapter.lookup[g]] for g in adapter.free]]

    logs, cuts, latent = transform(vector)
    jac = (
        np.linalg.slogdet(approx_derivative(change_coordinates, vector))[1]
        if len(vector)
        else 0.0
    )
    representatives = {
        g: next(n for n in model.tree if model.node_groups[n.idx] == g)
        for g in adapter.free
    }
    paths = {}
    for group, node in representatives.items():
        path = {}
        while node.up is not None:
            path[node.idx] = node.dist
            node = node.up
        paths[group] = path
    covariance = np.empty((len(adapter.free), len(adapter.free)))
    for i, g in enumerate(adapter.free):
        for j, h in enumerate(adapter.free):
            shared = sum(paths[g][edge] for edge in paths[g].keys() & paths[h].keys())
            covariance[i, j] = shared + (
                model.priors["root_sd"] ** 2 if model.root_fixed is None else 0
            )
    mean = model.priors["root_mean"] if model.root_fixed is None else model.root_fixed
    density = jac
    if len(adapter.free):
        density += multivariate_normal.logpdf(
            [latent[adapter.lookup[g]] for g in adapter.free],
            mean=np.repeat(mean, len(adapter.free)),
            cov=covariance,
        )
    if model.free_thresholds:
        density += norm.logpdf(
            logs, model.priors["log_gap_mean"], model.priors["log_gap_sd"]
        ).sum()
    bounds = np.r_[-np.inf, cuts, np.inf]
    for group in adapter.observed_leaves:
        state = model.observed[group]
        parent = latent[adapter.lookup[model.parent[group]]]
        sd = np.sqrt(model.incoming_time[group])
        integral = quad(
            lambda x: norm.pdf(x, parent, sd),
            bounds[state],
            bounds[state + 1],
            epsabs=1e-12,
        )[0]
        density += np.log(integral)
    return -density


@pytest.mark.parametrize(
    "case",
    [
        "binary",
        "free",
        "fixed",
        "internal",
        "zero",
        "zero_internal",
        "root_1",
        "root_2",
        "root_3",
        "missing",
        "fixed_cuts",
    ],
)
def test_density_jacobian_and_autodiff_against_independent_calculations(case):
    """Tree and observation contracts survive marginalization and transformations."""
    tree = toytree.tree("((a:0.6,b:1.1):0.4,c:1.8);")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    kwargs = dict(nstates=3)
    if case == "binary":
        kwargs["nstates"] = 2
        data["c"] = 1
    if case == "fixed":
        kwargs["root_state"] = 0.2
    if case == "fixed_cuts":
        kwargs["thresholds"] = [0, 0.8]
    if case == "internal":
        data.loc[tree.ntips] = 1
    if case == "zero":
        tree = toytree.tree("((a:0,b:1.1):0.4,c:1.8);")
    if case == "zero_internal":
        tree = toytree.tree("((a:0,b:0):0.4,c:1.8);")
        data["b"] = 0
    if case.startswith("root_"):
        kwargs.update(nstates=4, root_state=1.2)
        data.loc[tree.nnodes - 1] = int(case[-1])
    if case == "missing":
        data["b"] = np.nan
    model = ThresholdTreeModel(tree, data, **kwargs)
    adapter = ThresholdNUTSAdapter(model)
    for seed in (10, 123):
        position = {
            k: adapter.tensor(v).requires_grad_()
            for k, v in adapter.initialize(np.random.default_rng(seed)).items()
        }
        expected = density_reference(adapter, position)
        assert float(adapter.potential(position).detach()) == pytest.approx(
            expected, abs=3e-7
        )
        assert adapter.torch.autograd.gradcheck(
            lambda *v: adapter.potential(dict(zip(position, v))),
            tuple(position.values()),
            atol=2e-5,
        )


@pytest.mark.parametrize(
    "lower,width",
    [
        (-50, 0.0001),
        (30, 0.0001),
        (-1, 1e-14),
        (0, 1e-14),
        (10, 0.1),
        (-2, 3),
        (-100, 200),
    ],
)
def test_log_interval_preserves_tiny_widths_tails_and_gradients(lower, width):
    """Scaled scalar quadrature supplies a representable independent log target."""
    import torch

    a, w = [
        torch.tensor(x, dtype=torch.float64, requires_grad=True) for x in (lower, width)
    ]
    mode = np.clip(0.0, lower, lower + width)
    mass = quad(
        lambda u: np.exp(-0.5 * ((lower + width * u) ** 2 - mode**2)),
        0,
        1,
        epsabs=1e-12,
    )[0]
    expected = np.log(width) - 0.5 * np.log(2 * np.pi) - 0.5 * mode**2 + np.log(mass)
    actual = normal_log_interval(a, w)
    assert float(actual.detach()) == pytest.approx(expected, abs=2e-11)
    da, dw = torch.autograd.grad(actual, (a, w))
    first = quad(
        lambda u: (lower + width * u)
        * np.exp(-0.5 * ((lower + width * u) ** 2 - mode**2)),
        0,
        1,
        epsabs=1e-12,
    )[0]
    assert float(da) == pytest.approx(-first / mass, abs=1e-8)
    assert float(dw) == pytest.approx(
        np.exp(norm.logpdf(lower + width) - expected), rel=1e-8, abs=1e-10
    )


def test_fixed_binary_root_has_deterministic_posterior_without_latent_coordinates():
    """The generic empty target and adapter broadcast deterministic summaries."""
    model = ThresholdTreeModel(
        toytree.tree("(a:1,b:1);"), pd.Series({"a": 0, "b": 1}), 2, root_state=0.2
    )
    fit = sample_threshold_nuts(
        model, num_chains=2, num_samples=20, warmup_steps=0, seed=1
    )
    assert fit.complete and fit.converged
    assert fit.backend.draws == {}
    np.testing.assert_array_equal(fit.liability_draws, 0.2)
    np.testing.assert_array_equal(fit.probability_draws[..., 1], 1)


def test_zero_internal_node_reconstruction_and_reordered_data():
    """Collapsed groups containing original ancestors remain reconstructable."""
    tree = toytree.tree("((a:0,b:0):1,c:1);")
    data = pd.Series({"a": 0, "b": 0, "c": 1})
    first = ThresholdTreeModel(tree, data, 2)
    second = ThresholdTreeModel(tree, data.iloc[::-1], 2)
    kwargs = dict(num_chains=2, num_samples=20, warmup_steps=20, seed=34)
    a, b = (
        sample_threshold_nuts(first, **kwargs),
        sample_threshold_nuts(second, **kwargs),
    )
    assert a.complete and b.complete
    np.testing.assert_array_equal(a.liability_draws, b.liability_draws)
    assert (a.liability_draws[..., 0] < 0).all()
    np.testing.assert_array_equal(a.probability_draws[..., 0, 0], 1)


@pytest.mark.parametrize("category", [1, 2])
def test_observed_fixed_root_gap_posterior_matches_truncated_normal(category):
    """Moving-boundary gap transforms preserve an analytically truncated prior."""
    tree = toytree.tree("(a:1,b:1);")
    model = ThresholdTreeModel(
        tree, pd.Series({tree.nnodes - 1: category}), 3, root_state=1.0
    )
    fit = sample_threshold_nuts(
        model, num_chains=4, num_samples=1000, warmup_steps=300, seed=483030 + category
    )
    assert fit.complete and fit.converged
    logs = fit.log_gap_draws[..., 0]
    sign = 1 if category == 1 else -1
    assert (sign * logs > 0).all()
    assert logs.mean() == pytest.approx(sign * np.sqrt(2 / np.pi), abs=0.045)
    assert np.mean(logs**2) == pytest.approx(1.0, abs=0.08)


def test_liability_unit_rescaling_preserves_unconstrained_density_and_gradient():
    """Branch times scale quadratically with liabilities and log-gap prior shifts."""
    import torch

    models = []
    for scale in (1.0, 7.0):
        tree = toytree.tree(
            f"((a:{.6*scale**2},b:{1.1*scale**2}):{.4*scale**2},c:{1.8*scale**2});"
        )
        models.append(
            ThresholdTreeModel(
                tree,
                pd.Series({"a": 0, "b": 1, "c": 2}),
                3,
                priors=dict(
                    root_mean=0.3 * scale,
                    root_sd=1.2 * scale,
                    log_gap_mean=-0.5 + np.log(scale),
                    log_gap_sd=0.5,
                ),
            )
        )
    first, second = map(ThresholdNUTSAdapter, models)
    position = first.initialize(np.random.default_rng(23))
    shifted = {k: value.copy() for k, value in position.items()}
    shifted["gap_coordinates"] += np.log(7)
    a = {k: first.tensor(v).requires_grad_() for k, v in position.items()}
    b = {k: second.tensor(v).requires_grad_() for k, v in shifted.items()}
    fa, fb = first.potential(a), second.potential(b)
    assert fa.item() == pytest.approx(fb.item(), abs=1e-12)
    for ga, gb in zip(
        torch.autograd.grad(fa, tuple(a.values())),
        torch.autograd.grad(fb, tuple(b.values())),
    ):
        np.testing.assert_allclose(ga.numpy(), gb.numpy(), atol=1e-12)

"""Independent Gaussian and transformed-density checks for hierarchical PGLS."""

import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import block_diag
from scipy.stats import beta as beta_dist
from scipy.stats import halfnorm, multivariate_normal, norm

import toytree
from toytree.pcm.src.regression._pgls_hierarchical_data import prepare_assays
from toytree.pcm.src.regression._pgls_hierarchical_model import (
    HierarchicalAdapter,
    population_condition,
)


def fixture(missing=False):
    """Create paired within-assay traits and independent cross-assay specimens."""
    tree = toytree.tree("((a:0.6,b:0.6):0.4,(c:0.7,d:0.7):0.3);")
    rng = np.random.default_rng(125)
    obs = {}
    for name, traits in [("rna", ["x", "y"]), ("chem", ["z"])]:
        rows = [
            dict(
                species=tip,
                sample=f"{tip}_{i}",
                **dict(zip(traits, rng.normal(size=len(traits)))),
            )
            for tip in tree.get_tip_labels()
            for i in range(3)
        ]
        obs[name] = pd.DataFrame(rows)
    if missing:
        obs["rna"].loc[0, "y"] = np.nan
        obs["chem"] = obs["chem"].query("species != 'd'")
    spec = {
        "rna": {"traits": ["x", "y"], "covariance": "correlated", "pooling": 0.35},
        "chem": {"traits": ["z"], "pooling": 0},
    }
    return tree, obs, spec


def adapter(missing=False, known=False):
    """Construct a fixed test target with optional masking or known errors."""
    pytest.importorskip("pyro")
    tree, obs, spec = fixture(missing)
    errors = None
    if known:
        errors = {
            a: {
                row["sample"]: pd.DataFrame(
                    np.eye(len(spec[a]["traits"])) * 0.12,
                    index=spec[a]["traits"],
                    columns=spec[a]["traits"],
                )
                for _, row in frame.iterrows()
            }
            for a, frame in obs.items()
        }
    data = prepare_assays(tree, ["y", "z"], ["x"], obs, spec, error_cov=errors)
    prior = dict(
        beta_scale=1.5,
        mean_scale=1.5,
        predictor_scale=1.0,
        residual_scale=1.0,
        within_scale=0.5,
        lkj_eta=2.0,
    )
    fit = HierarchicalAdapter(data, prior, {}, None, (0, 1), 1)
    z = {
        k: fit.tensor(v).requires_grad_()
        for k, v in fit.initialize(np.random.default_rng(9)).items()
    }
    return tree, obs, spec, fit, z


def raw_reference(tree, obs, fit, out):
    """Construct raw-observation covariance through an explicit structural map."""
    tips = tree.get_tip_labels()
    # Independently sum root paths; never call production covariance routines.
    incidence = np.zeros((len(tips), tree.nnodes - 1))
    for i, tip in enumerate(tree[: tree.ntips]):
        node = tip
        while node.up is not None:
            incidence[i, node.idx] = np.sqrt(node.dist)
            node = node.up
    K = incidence @ incidence.T
    K /= np.diag(K).max()
    Ky = out["lambda"] * K + (1 - out["lambda"]) * np.diag(K.diagonal())
    # Trait-major latent input [x for all tips, u_y for all tips, u_z for all tips].
    base = block_diag(out["predictor_cov"][0, 0] * K, np.kron(out["residual_cov"], Ky))
    mean, H, y, noise = [], [], [], []
    for assay in sorted(obs):
        names = fit.data.assays[assay]["traits"]
        for _, row in obs[assay].sort_values(["species", "sample"]).iterrows():
            ti = tips.index(row.species)
            keep = [j for j, name in enumerate(names) if pd.notna(row[name])]
            if not keep:
                continue
            noise.append(
                out["within_cov"][assay][ti][np.ix_(keep, keep)]
                if fit.data.mode == "replicate"
                else np.eye(len(keep)) * 0.12
            )
            for j in keep:
                name = names[j]
                v = np.zeros(12)
                if name == "x":
                    v[ti] = 1
                    mu = out["predictor_mean"][0]
                else:
                    ri = ["y", "z"].index(name)
                    v[ti] = out["beta"][1, ri]
                    v[4 + ri * 4 + ti] = 1
                    mu = (
                        out["beta"][0, ri]
                        + out["predictor_mean"][0] * out["beta"][1, ri]
                    )
                H.append(v)
                mean.append(mu)
                y.append(row[name])
    H = np.array(H)
    return multivariate_normal.logpdf(y, mean, H @ base @ H.T + block_diag(*noise))


@pytest.mark.parametrize("missing", [False, True])
@pytest.mark.parametrize("known", [False, True])
def test_marginal_density_against_raw_specimens(missing, known):
    """Compare compressed likelihood to an independent raw-data Gaussian."""
    tree, obs, _, fit, z = adapter(missing, known)
    out = fit.numpy_parameters({k: v.detach().numpy() for k, v in z.items()})
    tensor_out, _ = fit.decode(z)
    actual = fit.log_likelihood(tensor_out).item()
    assert actual == pytest.approx(raw_reference(tree, obs, fit, out), abs=2e-9)


def test_all_gradients_and_two_dimensional_lkj_jacobian():
    """Check all coordinate gradients and closed-form transformed priors."""
    _, _, _, fit, z = adapter(True)
    torch = fit.torch
    actual = fit.potential(z)
    gradient = torch.autograd.grad(actual, tuple(z.values()))
    h = 1e-5
    for (key, values), grad in zip(z.items(), gradient):
        for index in np.ndindex(values.shape):
            plus = {k: v.detach().clone() for k, v in z.items()}
            minus = {k: v.detach().clone() for k, v in z.items()}
            plus[key][index] += h
            minus[key][index] -= h
            numeric = (fit.potential(plus) - fit.potential(minus)).item() / (2 * h)
            assert grad[index].item() == pytest.approx(numeric, abs=5e-6)
    # Full transformed prior checked independently; in 2D LKJ maps rho via tanh.
    out, logprior = fit.decode(z)
    expected = norm.logpdf(z["beta"].detach().numpy(), scale=1.5).sum()
    expected += norm.logpdf(z["predictor_mean"].detach().numpy(), scale=1.5).sum()
    for key, value in z.items():
        v = value.detach().numpy()
        if key.endswith("_log_sd"):
            scale = 0.5 if key.startswith("assay") else 1
            expected += halfnorm.logpdf(np.exp(v), scale=scale).sum() + v.sum()
        elif key.endswith("_corr"):
            rho = np.tanh(v)
            expected += (
                beta_dist.logpdf((rho + 1) / 2, 2, 2) - np.log(2) + np.log1p(-(rho**2))
            ).sum()
        elif key.endswith("_deviation"):
            expected += norm.logpdf(v).sum()
        elif key == "lambda_logit":
            u = 1 / (1 + np.exp(-v))
            expected += np.log(u) + np.log1p(-u)
    assert logprior.item() == pytest.approx(expected, abs=1e-10)


def test_summary_mean_reduction_and_conditioning():
    """Check sufficient-statistic equivalence and conditional sampling moments."""
    tree, obs, spec, fit, z = adapter()
    out = fit.numpy_parameters({k: v.detach().numpy() for k, v in z.items()})
    means, errors = {}, {}
    for assay, table in obs.items():
        names = spec[assay]["traits"]
        frame = table.groupby("species")[names].mean().reset_index()
        frame["sample"] = frame.species
        means[assay] = frame
        errors[assay] = {
            tip: pd.DataFrame(
                out["within_cov"][assay][i] / 3, index=names, columns=names
            )
            for i, tip in enumerate(tree.get_tip_labels())
        }
    summary = prepare_assays(tree, ["y", "z"], ["x"], means, spec, error_cov=errors)
    cm, cc = population_condition(fit.data, out, 1.0)
    sm, sc = population_condition(summary, out, 1.0)
    np.testing.assert_allclose(cm, sm, atol=1e-12)
    np.testing.assert_allclose(cc, sc, atol=1e-12)
    rng = np.random.default_rng(221)
    draws = np.array(
        [population_condition(summary, out, 1.0, rng).ravel() for _ in range(3000)]
    )
    np.testing.assert_allclose(draws.mean(0), cm.ravel(), atol=0.03)
    np.testing.assert_allclose(np.cov(draws.T), cc, atol=0.022)


def test_replicate_permutation_and_independent_assay_ids():
    """Preserve likelihood under row/ID changes without cross-assay pairing."""
    tree, obs, spec = fixture(True)
    original = prepare_assays(tree, ["y", "z"], ["x"], obs, spec)
    changed = {
        a: df.sample(frac=1, random_state=4).assign(
            sample=lambda d: "new_" + d["sample"]
        )
        for a, df in obs.items()
    }
    other = prepare_assays(tree, ["y", "z"], ["x"], changed, spec)
    np.testing.assert_allclose(original.values, other.values)
    assert original.fingerprint == other.fingerprint
    assert original.counts.loc["a", "y"] == 2
    assert original.counts.loc["d", "z"] == 0
    # IDs overlap across independent assays in the fixture and do not create pairing.
    assert set(obs["rna"]["sample"]) & set(obs["chem"]["sample"])


@pytest.mark.parametrize(
    "issue",
    [
        "duplicate",
        "unknown_tip",
        "infinite",
        "unknown_trait",
        "overlap",
        "no_replicates",
        "bad_cov",
        "bad_scale",
        "latent_formula",
        "singular_design",
    ],
)
def test_bad_inputs(issue):
    """Reject inconsistent labels, transforms, uncertainty and replication."""
    tree, obs, spec = fixture()
    kwargs = {}
    if issue == "duplicate":
        obs["rna"].loc[1, "sample"] = obs["rna"].loc[0, "sample"]
    if issue == "unknown_tip":
        obs["rna"].loc[0, "species"] = "missing"
    if issue == "infinite":
        obs["rna"].loc[0, "x"] = np.inf
    if issue == "unknown_trait":
        spec["rna"]["traits"] = ["other"]
    if issue == "overlap":
        spec["chem"]["traits"] = ["x", "z"]
    if issue == "no_replicates":
        obs = {a: d.groupby("species").head(1) for a, d in obs.items()}
    if issue == "bad_cov":
        spec["rna"]["covariance"] = "unrestricted"
    if issue == "bad_scale":
        kwargs["standardization"] = {"x": (0, 0)}
    if issue == "latent_formula":
        kwargs["formula"] = "~ np.log(x)"
    if issue == "singular_design":
        kwargs.update(
            formula="~a", covariates=pd.DataFrame({"a": 1}, index=tree.get_tip_labels())
        )
    with pytest.raises(toytree.ToytreeError):
        prepare_assays(tree, ["y", "z"], ["x"], obs, spec, **kwargs)


def test_lazy_import():
    """Keep optional Bayesian packages unloaded until inference is requested."""
    code = (
        "import sys,toytree; f=toytree.pcm.pgls_hierarchical; "
        "assert 'torch' not in sys.modules; assert 'pyro' not in sys.modules"
    )
    subprocess.run([sys.executable, "-c", code], check=True)


def test_public_fit_and_predictions():
    """Exercise complete chains and derived results without claiming convergence."""
    torch = pytest.importorskip("torch")
    pytest.importorskip("pyro")
    torch.set_num_threads(1)
    tree, obs, spec = fixture()
    # A brief execution test; deliberately too short to claim convergence.
    result = tree.pcm.pgls_hierarchical(
        ["y", "z"],
        ["x"],
        obs,
        assay_spec=spec,
        lambda_=0.6,
        fixed={"predictor_cov": [[1]], "residual_cov": [[0.7, 0.2], [0.2, 0.5]]},
        num_chains=2,
        num_samples=20,
        warmup_steps=20,
        seed=451,
        max_tree_depth=4,
    )
    assert result.complete
    assert not result.converged
    assert result.coefficient_summary().shape == (4, 5)
    assert result.population_draws(5, seed=10).shape == (5, 12)
    pd.testing.assert_frame_equal(
        result.population_draws(5, seed=10), result.population_draws(5, seed=10)
    )
    assert result.plant_predictive("rna", 5, seed=10).shape == (5, 8)
    assert result.population_summary(seed=20).shape == (12, 5)
    assert len(result.latent_diagnostics) == 12
    assert (
        0 <= result.joint_sign_probability("x", {"y": 1, "z": -1})["probability"] <= 1
    )
    assert result.model_spec["normalization_height"] == 1.0


def test_failed_chains_retained_and_summaries_withheld():
    """Retain interrupted prefixes and refuse inference from incomplete chains."""
    torch = pytest.importorskip("torch")
    torch.set_num_threads(1)
    tree, obs, spec = fixture()
    result = tree.pcm.pgls_hierarchical(
        ["y", "z"],
        ["x"],
        obs,
        assay_spec=spec,
        num_chains=2,
        num_samples=20,
        warmup_steps=20,
        seed=451,
        max_seconds=0.0001,
    )
    assert not result.complete
    assert np.isnan(result.draws["beta"]).any()
    with pytest.raises(toytree.ToytreeError, match="Incomplete"):
        result.population_draws()


def test_fixed_predictor_limit_and_replicate_information():
    """Small predictor error approaches fixed-X Gaussian regression contrasts."""
    tree = toytree.tree("((a:.5,b:.5):.5,(c:.5,d:.5):.5);")
    x = np.array([-1.0, -0.2, 0.4, 1.0])
    y = np.array([-0.5, 0.2, 0.6, 0.7])
    obs = {
        k: pd.DataFrame(
            {"species": tree.get_tip_labels(), "sample": tree.get_tip_labels(), k: v}
        )
        for k, v in [("x", x), ("y", y)]
    }
    spec = {k: {"traits": [k]} for k in obs}
    errors = {
        k: {
            tip: pd.DataFrame([[var]], index=[k], columns=[k])
            for tip in tree.get_tip_labels()
        }
        for k, var in [("x", 1e-9), ("y", 0.04)]
    }
    data = prepare_assays(tree, ["y"], ["x"], obs, spec, error_cov=errors)
    pytest.importorskip("pyro")
    fit = HierarchicalAdapter(
        data,
        dict(
            beta_scale=1.5,
            mean_scale=1.5,
            predictor_scale=1,
            residual_scale=1,
            within_scale=0.5,
            lkj_eta=2,
        ),
        {
            "predictor_mean": np.zeros(1),
            "predictor_cov": np.ones((1, 1)),
            "residual_cov": np.array([[0.25]]),
        },
        0.6,
        (0, 1),
        1.0,
    )

    def likelihood(b):
        out, _ = fit.decode({"beta": fit.tensor([[0.1], [b]])})
        return fit.log_likelihood(out).item()

    C = 0.25 * (0.6 * data.kernel + 0.4 * np.eye(4)) + 0.04 * np.eye(4)
    expected = multivariate_normal.logpdf(
        y, 0.1 + 0.8 * x, C
    ) - multivariate_normal.logpdf(y, 0.1 + 0.2 * x, C)
    assert likelihood(0.8) - likelihood(0.2) == pytest.approx(expected, abs=1e-7)
    out = fit.numpy_parameters({"beta": np.array([[0.1], [0.8]])})
    _, low = population_condition(data, out, 1.0)
    larger = {
        a: {tip: block * 3 for tip, block in e.items()} for a, e in errors.items()
    }
    data2 = prepare_assays(tree, ["y"], ["x"], obs, spec, error_cov=larger)
    _, high = population_condition(data2, out, 1.0)
    assert np.linalg.eigvalsh(high - low).min() > -1e-12


def test_withheld_tip_labels_and_kernel_units():
    """Retain unobserved tips and normalize before observation masking."""
    tree, obs, spec = fixture()
    reduced = {a: frame.query("species != 'd'") for a, frame in obs.items()}
    data = prepare_assays(tree, ["y", "z"], ["x"], reduced, spec)
    assert data.unobserved_tips == ("d",)
    assert data.counts.loc["d"].sum() == 0
    taller = tree.copy()
    for node in taller:
        if node.up is not None:
            node._dist *= 7
    other = prepare_assays(taller, ["y", "z"], ["x"], reduced, spec)
    np.testing.assert_allclose(data.kernel, other.kernel, atol=1e-15)
    assert other.height == pytest.approx(7)
    assert data.height == pytest.approx(1)


def test_standardization_and_original_unit_outputs(monkeypatch):
    """Transform coefficients/covariances without changing the modeled density."""
    import importlib

    module = importlib.import_module("toytree.pcm.src.regression.pgls_hierarchical")
    pytest.importorskip("pyro")
    tree, obs, spec = fixture()
    transformed = {a: df.copy() for a, df in obs.items()}
    units = {"x": (10, 2), "y": (20, 3), "z": (-5, 4)}
    for a, df in transformed.items():
        for trait in spec[a]["traits"]:
            c, s = units[trait]
            df[trait] = c + s * df[trait]

    def sampling(target, **kwargs):
        from types import SimpleNamespace

        z = target.initialize(np.random.default_rng(8))
        draws = {k: np.broadcast_to(v, (2, 20) + v.shape).copy() for k, v in z.items()}
        return SimpleNamespace(draws=draws, complete=True, converged=False)

    monkeypatch.setattr(module, "sample_nuts", sampling)
    a = tree.pcm.pgls_hierarchical(
        ["y", "z"], ["x"], obs, assay_spec=spec, num_chains=2, num_samples=20
    )
    b = tree.pcm.pgls_hierarchical(
        ["y", "z"],
        ["x"],
        transformed,
        assay_spec=spec,
        standardization=units,
        num_chains=2,
        num_samples=20,
    )
    np.testing.assert_allclose(a._data.values, b._data.values)
    np.testing.assert_allclose(
        b.draws["beta"][:, :, 1], a.draws["beta"][:, :, 1] * np.array([3, 4]) / 2
    )
    np.testing.assert_allclose(
        b.draws["beta"][:, :, 0],
        a.draws["beta"][:, :, 0] * np.array([3, 4])
        + np.array([20, -5])
        - 10 * b.draws["beta"][:, :, 1],
    )
    # Identical random conditional draws map back to each trait's original units.
    pa = a.population_draws(10, seed=4).to_numpy().reshape(10, 4, 3)
    pb = b.population_draws(10, seed=4).to_numpy().reshape(10, 4, 3)
    np.testing.assert_allclose(
        pb, pa * np.array([2, 3, 4]) + np.array([10, 20, -5]), atol=1e-12
    )


def test_three_trait_correlation_transform_jacobian():
    """Match the LKJ Cholesky transform Jacobian to a finite-difference matrix."""
    torch = pytest.importorskip("torch")
    transform = torch.distributions.transforms.CorrCholeskyTransform()
    x = np.array([0.2, -0.3, 0.4])
    indices = np.tril_indices(3, -1)
    h = 1e-6

    def f(v):
        return transform(torch.tensor(v)).numpy()[indices]

    numeric = np.column_stack(
        [
            (f(x + np.eye(3)[i] * h) - f(x - np.eye(3)[i] * h)) / (2 * h)
            for i in range(3)
        ]
    )
    expected = np.linalg.slogdet(numeric)[1]
    tx = torch.tensor(x)
    assert transform.log_abs_det_jacobian(tx, transform(tx)).item() == pytest.approx(
        expected, abs=1e-9
    )


@pytest.mark.parametrize("nuisance", [False, True])
def test_two_uncertain_predictors_and_three_independent_assays(nuisance):
    """Verify a general trait-major structural map with multiple predictors."""
    pytest.importorskip("pyro")
    tree = toytree.tree("((a:.5,b:.5):.5,(c:.6,(d:.3,e:.3):.3):.4);")
    rng = np.random.default_rng(9)
    tips = tree.get_tip_labels()
    trait_groups = {"flower": ["x", "y"], "leaf": ["w"], "pigment": ["z"]}
    obs = {
        a: pd.DataFrame(
            [
                dict(
                    species=t,
                    sample=f"{t}_{r}",
                    **dict(zip(names, rng.normal(size=len(names)))),
                )
                for t in tips
                for r in range(3)
            ]
        )
        for a, names in trait_groups.items()
    }
    spec = {
        a: {"traits": names, "pooling": 0, "covariance": "correlated"}
        for a, names in trait_groups.items()
    }
    covariates = pd.DataFrame({"environment": [-1.0, 0.0, 1.0, -0.5, 0.5]}, index=tips)
    data = prepare_assays(
        tree,
        ["y", "z"],
        ["x", "w"],
        obs,
        spec,
        covariates=covariates,
        formula="~environment" if nuisance else "~1",
    )
    prior = dict(
        beta_scale=1.5,
        mean_scale=1.5,
        predictor_scale=1,
        residual_scale=1,
        within_scale=0.5,
        lkj_eta=2,
    )
    fit = HierarchicalAdapter(data, prior, {}, 0.6, (0, 1), 1)
    z = fit.initialize(rng)
    out = fit.numpy_parameters(z)
    tensor_out, _ = fit.decode({k: fit.tensor(v) for k, v in z.items()})
    n = 5
    # Build [Z_1(all tips), Z_2(all tips), U_1(all tips), U_2(all tips)].
    incidence = np.zeros((n, tree.nnodes - 1))
    for i in range(n):
        node = tree[i]
        while node.up is not None:
            incidence[i, node.idx] = np.sqrt(node.dist)
            node = node.up
    K = incidence @ incidence.T
    K /= K.diagonal().max()
    base = block_diag(
        np.kron(out["predictor_cov"], K),
        np.kron(out["residual_cov"], 0.6 * K + 0.4 * np.diag(K.diagonal())),
    )
    structural = np.eye(20)
    fixed_count = 2 if nuisance else 1
    slopes = out["beta"][fixed_count:]
    structural[10:, :10] = np.kron(slopes.T, np.eye(5))
    joint = structural @ base @ structural.T
    response_mean = np.tile(out["beta"][0] + out["predictor_mean"] @ slopes, (n, 1))
    if nuisance:
        response_mean += covariates.environment.to_numpy()[:, None] * out["beta"][1]
    means = np.r_[np.repeat(out["predictor_mean"], n), response_mean.T.ravel()]
    selected, observed, noise = [], [], []
    for a, frame in obs.items():
        names = trait_groups[a]
        for _, row in frame.iterrows():
            i = tips.index(row.species)
            noise.append(out["within_cov"][a][i])
            for trait in names:
                selected.append(data.traits.index(trait) * n + i)
                observed.append(row[trait])
    expected = multivariate_normal.logpdf(
        observed,
        means[selected],
        joint[np.ix_(selected, selected)] + block_diag(*noise),
    )
    assert fit.log_likelihood(tensor_out).item() == pytest.approx(expected, abs=1e-9)

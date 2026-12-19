"""Independent complete-generator checks for phylogenetic GLM simulation."""

import numpy as np
import pytest

import toytree
from validation.pcm_simulation.run_pglm_analytic import (
    BASE_SEED,
    CASES,
    gaussian_reference,
    inverse_link,
    observation_cdf,
    sample_case,
    score_case,
)


@pytest.fixture(scope="module")
def samples():
    """Reuse public draws for correctness gates and independent negative controls."""
    streams = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))
    return {
        name: sample_case(name, 3000, int(stream.generate_state(1)[0]))
        for name, stream in zip(CASES, streams)
    }


@pytest.mark.parametrize("name", CASES)
def test_public_pglm_joint_latent_and_observation_laws(name, samples):
    """Check joint latent variation and conditional response sampling."""
    result = score_case(name, samples[name])
    assert result["passed"], [c for c in result["checks"] if not c["passed"]]


def test_shared_path_covariance_reference():
    """Explicit asymmetric branch arithmetic anchors normalization and lambda."""
    _, mean, covariance = gaussian_reference("poisson_log")
    shared = np.array([[0.55, 0.35, 0], [0.35, 1.05, 0], [0, 0, 1.1]]) / 1.1
    expected = 0.6 * (0.8 * shared + 0.2 * np.diag(np.diag(shared)))
    np.testing.assert_allclose(mean, [0.02, 0.38, 0.74], atol=1e-15)
    np.testing.assert_allclose(covariance, expected, atol=1e-15)


@pytest.mark.parametrize(
    "case,mu,y,expected",
    [
        ({"family": "binomial"}, 0.3, 0, 0.7),
        ({"family": "poisson"}, 2.0, 0, np.exp(-2)),
        (
            {"family": "negative_binomial", "family_params": {"alpha": 1.0}},
            2.0,
            0,
            1 / 3,
        ),
        (
            {"family": "gamma", "family_params": {"dispersion": 1.0}},
            2.0,
            2.0,
            1 - np.exp(-1),
        ),
        ({"family": "beta", "family_params": {"phi": 2.0}}, 0.5, 0.3, 0.3),
    ],
)
def test_conditional_cdf_reference_known_limits(case, mu, y, expected):
    """Special family cases have elementary probabilities independent of SciPy."""
    assert observation_cdf(y, mu, case) == pytest.approx(expected, abs=1e-14)


@pytest.mark.parametrize(
    "defect",
    ["latent covariance", "inverse link", "response dispersion", "noise dependence"],
)
def test_distribution_checker_detects_negative_controls(defect, samples):
    """Reject deliberately incorrect covariance, links, or observations."""
    values = samples["poisson_log"].copy()
    if defect == "latent covariance":
        _, mean, _ = gaussian_reference("poisson_log")
        values[:, :, 1] = mean + 1.5 * (values[:, :, 1] - mean)
        values[:, :, 2] = inverse_link(values[:, :, 1], "log")
    elif defect == "inverse link":
        values[:, :, 2] += 0.2
    elif defect == "response dispersion":
        values[:, :, 0] *= 3
    else:
        # Preserve each observed marginal but create a spurious association
        # with the latent values by matching the response and latent ranks.
        for tip in range(values.shape[1]):
            order = np.argsort(values[:, tip, 1])
            values[order, tip, 0] = np.sort(values[:, tip, 0])
    assert not score_case("poisson_log", values)["passed"]


@pytest.mark.parametrize(
    "newick",
    [
        "(a:0,b:1,c:1)root;",
        "((a:0,b:0)ancestor:1,c:1)root;",
    ],
)
def test_zero_edges_preserve_latent_value_exactly(newick):
    """Copy zero-branch latent values exactly while observations still vary."""
    tree = toytree.tree(newick)
    for seed in range(10):
        out = tree.pcm.simulate_pglm_trait(
            "y ~ 1",
            betas={"Intercept": 0.4},
            family="poisson",
            link="log",
            lambda_=1.0,
            sigma2=0.6,
            return_latent=True,
            seed=seed,
        )
        if tree.get_nodes("a")[0].up.is_root():
            assert out.loc["a", "eta"] == 0.4
        else:
            assert out.loc["a", "eta"] == out.loc["b", "eta"]


def test_branch_unit_conversion_preserves_seeded_public_path():
    """Root normalization removes uniform changes in branch-length units."""
    tree = toytree.tree("((a:.2,b:.7):.35,c:1.1);")
    converted = tree.set_node_data("dist", {n.idx: n.dist * 1000 for n in tree})
    kwargs = dict(
        formula="y ~ 1",
        betas={"Intercept": 0.4},
        family="poisson",
        link="log",
        return_latent=True,
        seed=147,
    )
    np.testing.assert_allclose(
        tree.pcm.simulate_pglm_trait(**kwargs),
        converted.pcm.simulate_pglm_trait(**kwargs),
        atol=1e-13,
    )

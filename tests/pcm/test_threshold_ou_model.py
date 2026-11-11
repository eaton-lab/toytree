"""Independent Gaussian targets for the OU threshold model and public generator."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import multivariate_normal, norm

import toytree
from toytree.pcm.src.threshold._threshold_ou_model import OUThresholdTreeModel, affine_ou
from toytree.utils import ToytreeError


def dense_reference(tree, alpha, optima, codes, root_mean, root_var):
    """Build node means/covariances from Gaussian propagation, without PCM helpers."""
    means = np.zeros(tree.nnodes)
    cov = np.zeros((tree.nnodes, tree.nnodes))
    means[-1], cov[-1, -1] = root_mean, root_var
    visited = [tree.nnodes - 1]
    for node in tree.traverse("preorder"):
        if node.up is None:
            continue
        i, p, t = node.idx, node.up.idx, node.dist
        a = np.exp(-alpha * t)
        means[i] = a * means[p] + (1 - a) * optima[codes[i]]
        cov[i, visited] = a * cov[p, visited]
        cov[visited, i] = cov[i, visited]
        cov[i, i] = a * a * cov[p, p] + (
            -np.expm1(-2 * alpha * t) / (2 * alpha) if alpha else t
        )
        visited.append(i)
    return means, cov


@pytest.mark.parametrize("root_model", ["prior", "fixed", "optimum"])
@pytest.mark.parametrize("with_regime", [False, True])
def test_conditionals_and_joint_density_against_dense(root_model, with_regime):
    """Check conditionals and joint density against dense."""
    tree = toytree.tree("((a:.4,b:.2)i:.7,c:1.1)r;")
    regime = pd.Series([0, 1, 1, 0, 0]) if with_regime else None
    optimum = {0: 0.3, 1: -0.7} if with_regime else 0.3
    settings = (
        dict(root_state=0.25) if root_model == "fixed" else dict(root_model=root_model)
    )
    model = OUThresholdTreeModel(
        tree,
        pd.Series(dtype=float),
        2,
        alpha=0.8,
        optimum=optimum,
        regime=regime,
        **settings,
    )
    root_mean = (
        model.priors["root_mean"]
        if root_model == "prior"
        else 0.25
        if root_model == "fixed"
        else 0.3
    )
    root_var = model.priors["root_sd"] ** 2 if root_model == "prior" else 0
    mean, covariance = dense_reference(
        tree, 0.8, model.optima, model.regime_codes, root_mean, root_var
    )
    nodes = [
        int(np.flatnonzero(model.node_groups == g)[0]) for g in range(model.ngroups)
    ]
    active = (
        np.arange(model.ngroups)
        if root_model == "prior"
        else np.arange(model.ngroups - 1)
    )
    covariance = covariance[np.ix_(nodes, nodes)]
    mean = mean[nodes]
    values = mean + np.linspace(-0.15, 0.2, len(mean))
    if root_model != "prior":
        values[model.root] = root_mean
    precision = np.linalg.inv(covariance[np.ix_(active, active)])
    actual = model.conditional_means(values)
    for offset, group in enumerate(active):
        others = np.arange(len(active)) != offset
        expected = (
            mean[group]
            - precision[offset, others]
            @ (values[active[others]] - mean[active[others]])
            / precision[offset, offset]
        )
        assert actual[group] == pytest.approx(expected, abs=1e-12)
        assert model.conditional_sd[group] ** 2 == pytest.approx(
            1 / precision[offset, offset], abs=1e-12
        )
    expected = multivariate_normal.logpdf(
        values[active], mean[active], covariance[np.ix_(active, active)]
    )
    assert model.joint_log_density(values, np.array([])) == pytest.approx(
        expected, abs=1e-12
    )


def test_optimum_conditional_includes_root_coupling():
    """Check optimum conditional includes root coupling."""
    tree = toytree.tree("((a:.4,b:.2)i:.7,c:1.1)r;")
    regimes = pd.Series([0, 1, 1, 0, 0])
    model = OUThresholdTreeModel(
        tree,
        pd.Series({tree.nnodes - 1: 1, 1: 0}),
        3,
        thresholds=[0, 1],
        alpha=0.8,
        regime=regimes,
    )
    values = np.array([0.3, -0.2, 1.1, 0.4, 0.5])
    model.set_process(0.8, [0.5, -0.4])
    for index in range(2):
        mean, sd, lo, hi = model.optimum_conditional(
            index, values, np.array([0.0, 1.0])
        )
        assert (lo, hi) == ((0, 1) if index == model.root_regime else (-np.inf, np.inf))
        points = [0.2, 0.4, 0.6]
        densities = []
        for point in points:
            optima = model.optima.copy()
            optima[index] = point
            model.set_process(0.8, optima)
            proposal = values.copy()
            proposal[model.root] = model.optima[model.root_regime]
            densities.append(model.joint_log_density(proposal, np.array([])))
        expected = norm.logpdf(points, mean, sd)
        np.testing.assert_allclose(np.diff(densities), np.diff(expected), atol=1e-12)
        model.set_process(0.8, [0.5, -0.4])


@pytest.mark.parametrize("alpha", [0, 1e-200, 1e-12, 0.7, 1e4, 1e308])
def test_stable_transition_limits(alpha):
    """Check stable transition limits."""
    times = np.array([0, 1e-200, 1e-12, 0.1, 2.0])
    a, d, v = affine_ou(alpha, times)
    assert np.isfinite(a).all() and np.isfinite(d).all() and np.isfinite(v).all()
    assert a[0] == 1 and d[0] == 0 and v[0] == 0
    assert (v[1:] > 0).all()
    if alpha < 1e-10:
        np.testing.assert_allclose(v, times, rtol=3e-12)
    # Semigroup composition gives the same variance after splitting one edge.
    aa, dd, vv = affine_ou(alpha, np.array([0.3, 0.7, 1.0]))
    assert vv[1] + aa[1] ** 2 * vv[0] == pytest.approx(vv[2], rel=1e-12, abs=0)
    assert aa[1] * aa[0] == pytest.approx(aa[2], rel=1e-12, abs=1e-300)


def test_zero_group_and_root_constraints():
    """Check zero group and root constraints."""
    tree = toytree.tree("((a:0,b:.3)i:0,c:.5)r;")
    with pytest.raises(ToytreeError, match="Zero-length"):
        OUThresholdTreeModel(tree, pd.Series({"a": 0, "r": 1}), 2, alpha=0.8)
    model = OUThresholdTreeModel(tree, pd.Series({"a": 1}), 2, alpha=0.8)
    assert model.ngroups == 3
    assert model.node_groups[0] == model.root
    with pytest.raises(ToytreeError, match="conflicts"):
        OUThresholdTreeModel(tree, pd.Series({"a": 1}), 2, alpha=0.8, optimum=-1)


def test_simulator_deterministic_regimes_and_metadata():
    """Check simulator deterministic regimes and metadata."""
    tree = toytree.tree("((a:.2,b:0)i:.5,c:.7)r;")
    regime = pd.Series([3, 4, 4, 3, 3])
    result = tree.pcm.simulate_discrete_threshold_trait(
        [0, 0.4],
        model="OU",
        sigma2=0,
        alpha=0.7,
        optimum={3: 0.8, 4: -1.0},
        regime=regime,
        root_state=0.2,
        seed=31,
        state_labels=["low", "mid", "high"],
        name="trait",
        inplace=True,
    )
    means, _ = dense_reference(tree, 0.7, [0.8, -1], np.array([0, 1, 1, 0, 0]), 0.2, 0)
    np.testing.assert_allclose(result.trait_liability, means, atol=1e-15)
    np.testing.assert_array_equal(
        result.trait,
        np.array(["low", "mid", "high"])[(means[:, None] >= np.array([0, 0.4])).sum(1)],
    )
    assert result.trait_liability.iloc[1] == result.trait_liability.iloc[3]
    assert tree.feature_metadata["trait"]["state_labels"] == ("low", "mid", "high")
    assert not tree.feature_metadata.get("trait_liability", {})
    assert result.attrs["regime_labels"] == (3, 4)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(alpha=-1),
        dict(alpha=True),
        dict(alpha=np.nan),
        dict(alpha=0.4, optimum=True),
        dict(alpha=0.4, regime=pd.Series([0, 0], index=[0, 0])),
        dict(alpha=0.4, regime=pd.Series({0: 0})),
        dict(alpha=0.4, optimum={"x": 1}),
    ],
)
def test_simulator_rejects_bad_inputs(kwargs):
    """Check simulator rejects bad inputs."""
    tree = toytree.tree("(a:1,b:1)r;")
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_discrete_threshold_trait([0], model="ou", **kwargs)


def test_simulator_moments_against_independent_gaussian():
    """Check simulator moments against independent gaussian."""
    tree = toytree.tree("((a:.3,b:.6)i:.5,c:.9)r;")
    rng = np.random.default_rng(8712)
    draws = np.array(
        [
            tree.pcm.simulate_discrete_threshold_trait(
                [0, 0.6], model="ou", alpha=0.8, optimum=0.3, root_state=-0.1, seed=rng
            ).X_liability
            for _ in range(2500)
        ]
    )
    mean, cov = dense_reference(
        tree, 0.8, [0.3], np.zeros(tree.nnodes, dtype=int), -0.1, 0
    )
    sd = np.sqrt(np.diag(cov))
    np.testing.assert_array_less(
        np.abs(draws.mean(0) - mean), 6 * sd / np.sqrt(len(draws)) + 1e-14
    )
    empirical = np.cov(draws, rowvar=False)
    se = np.sqrt((np.outer(np.diag(cov), np.diag(cov)) + cov**2) / (len(draws) - 1))
    assert np.all(np.abs(empirical - cov) < 6 * se + 1e-14)


def test_scalar_kernel_and_label_invariance():
    """Scalar limits and renamed regimes preserve the same affine Gaussian law."""
    assert affine_ou(0.0, 0.5)[2] == 0.5
    assert affine_ou(0.8, 0.0)[2] == 0
    tree = toytree.tree("((a:.4,b:.5)i:.2,c:1)r;")
    data = pd.Series({"c": 2, "a": 0, "b": 1})
    global_model = OUThresholdTreeModel(tree, data, 3, alpha=0.8, optimum=0.3)
    regime_model = OUThresholdTreeModel(
        tree,
        data,
        3,
        alpha=0.8,
        optimum={7: 0.3},
        regime=pd.Series(7, index=range(tree.nnodes)).iloc[::-1],
    )
    for key in ["a", "b", "v", "linear_weight", "conditional_sd"]:
        np.testing.assert_array_equal(
            getattr(global_model, key), getattr(regime_model, key)
        )


def test_unused_free_optimum_and_mean_confounding():
    """Reject structurally unused optima and expose root/optimum mean confounding."""
    tree = toytree.tree("(a:1,b:0,c:1)r;")
    data = pd.Series({"a": 0, "c": 1})
    with pytest.raises(ToytreeError, match="no influence"):
        OUThresholdTreeModel(tree, data, 2, alpha=1, regime=pd.Series([0, 1, 0, 0]))
    model = OUThresholdTreeModel(tree, data, 2, alpha=1, root_model="prior")
    assert model.identifiability["rank"] == 1
    assert model.identifiability["null_combinations"]


def test_branch_unit_transformation():
    """Transform liability priors as well as time when checking unit invariance."""
    tree = toytree.tree("((a:.4,b:.5)i:.2,c:1)r;")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    base = OUThresholdTreeModel(
        tree, data, 3, alpha=0.8, optimum=0.3, thresholds=[0, 1], root_model="prior"
    )
    bigger = tree.copy()
    for node in bigger[:-1]:
        node._dist *= 9
    bigger._update()
    other = OUThresholdTreeModel(
        bigger,
        data,
        3,
        alpha=0.8 / 9,
        optimum=0.9,
        thresholds=[0, 3],
        root_model="prior",
        priors={"root_sd": 6},
    )
    values = np.array([-0.2, 0.2, 1.5, 0.4, 0.1])
    np.testing.assert_allclose(
        other.conditional_means(3 * values),
        3 * base.conditional_means(values),
        atol=1e-12,
    )
    np.testing.assert_allclose(
        other.conditional_sd, 3 * base.conditional_sd, atol=1e-12
    )
    assert other.joint_log_density(3 * values, np.array([])) == pytest.approx(
        base.joint_log_density(values, np.array([])) - tree.nnodes * np.log(3),
        abs=1e-12,
    )


def test_two_regime_renaming_and_zero_edge_composition():
    """Changing regime names preserves the law; zero edges never reset liability."""
    tree = toytree.tree("((a:0,b:.5)i:.2,c:1)r;")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    first = pd.Series([2, 3, 3, 2, 2])
    second = first.map({2: "wet", 3: "dry"}).iloc[::-1]
    left = OUThresholdTreeModel(
        tree, data, 3, alpha=0.8, regime=first, optimum={2: 0.3, 3: -0.2}
    )
    right = OUThresholdTreeModel(
        tree, data, 3, alpha=0.8, regime=second, optimum={"dry": -0.2, "wet": 0.3}
    )
    for key in ["a", "b", "v", "node_groups", "conditional_sd"]:
        np.testing.assert_array_equal(getattr(left, key), getattr(right, key))
    assert left.node_groups[0] == left.node_groups[3]
    # A zero edge carrying another regime still has no drift or innovation.
    a, d, v = affine_ou(0.8, np.array([0.0, 0.2]))
    assert (a[0], d[0], v[0]) == (1.0, 0.0, 0.0)


def test_regime_parameter_keys_keep_integer_identity():
    """A float or Boolean key cannot silently alias a declared integer label."""
    tree = toytree.tree("(a:.3,b:.6);")
    regimes = pd.Series([1, 2, 1])
    data = pd.Series({"a": 0, "b": 1})
    for optimum in [{1.0: 0.0, 2: 1.0}, {True: 0.0, 2: 1.0}]:
        with pytest.raises(ToytreeError, match="typed regime labels"):
            OUThresholdTreeModel(
                tree, data, 2, alpha=0.8, regime=regimes, optimum=optimum
            )


@pytest.mark.parametrize("root_model", ["prior", "optimum", "fixed"])
def test_estimated_process_prior_branch_units(root_model):
    """Transform all priors and sampling coordinates, retaining their Jacobian."""
    tree = toytree.tree("((a:.4,b:.5)i:.2,c:1)r;")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    root = (
        dict(root_state=0.3) if root_model == "fixed" else dict(root_model=root_model)
    )
    base = OUThresholdTreeModel(tree, data, 3, **root)
    bigger = tree.copy()
    for node in bigger[:-1]:
        node._dist *= 9
    bigger._update()
    new_root = dict(root_state=3 * 0.3) if root_model == "fixed" else root
    other = OUThresholdTreeModel(
        bigger,
        data,
        3,
        **new_root,
        priors=dict(root_sd=6, optimum_sd=6, log_gap_mean=np.log(3)),
    )
    base.set_process(0.8, [0.3])
    other.set_process(0.8 / 9, 3 * np.array([0.3]))
    values = np.array([-0.2, 0.2, 1.5, 0.4, 0.3])
    # Log-alpha and log-gap shift additively. Gaussian liability/optimum
    # coordinates scale by three, each contributing one log-Jacobian term.
    dimension = base.ngroups - (root_model != "prior") + 1
    assert other.joint_log_density(3 * values, np.array([np.log(3)])) == pytest.approx(
        base.joint_log_density(values, np.array([0.0])) - dimension * np.log(3),
        abs=1e-11,
    )


def test_simulated_liability_identification_transform():
    """Changing liability origin/scale preserves the generated ordered categories."""
    tree = toytree.tree("((a:.4,b:.5)i:.2,c:1)r;")
    root, optimum, cuts, sigma2 = 0.4, -0.2, np.array([-1.0, 0.8]), 2.25
    shift, scale = cuts[0], np.sqrt(sigma2)
    original = tree.pcm.simulate_discrete_threshold_trait(
        cuts,
        model="OU",
        alpha=0.8,
        root_state=root,
        optimum=optimum,
        sigma2=sigma2,
        seed=37,
    )
    identified = tree.pcm.simulate_discrete_threshold_trait(
        (cuts - shift) / scale,
        model="OU",
        alpha=0.8,
        root_state=(root - shift) / scale,
        optimum=(optimum - shift) / scale,
        seed=37,
    )
    np.testing.assert_array_equal(original.X, identified.X)
    np.testing.assert_allclose(
        (original.X_liability - shift) / scale, identified.X_liability, atol=1e-12
    )

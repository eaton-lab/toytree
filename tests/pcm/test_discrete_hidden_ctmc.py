"""Hidden CTMC contracts, independent reductions and numerical references."""

from itertools import product
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import expm

import toytree
from toytree.pcm.src.discrete._ctmc_fit import RateConstraints
from toytree.pcm.src.discrete.fit_discrete_hidden_ctmc import _hidden_groups
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Use an asymmetric tree to distinguish rate directions and time scales."""
    return toytree.tree("((a:0.2,b:0.3):0.4,c:0.5);")


@pytest.fixture
def observations():
    """Supply sorted state names explicitly in tests with absent categories."""
    return pd.Series(["A", "B", "A"], index=["a", "b", "c"], name="x")


@pytest.fixture
def params():
    """Use unequal directional rates and asymmetric hidden switching."""
    return {
        "observed_rates": np.array([[[0, 0.2], [0.4, 0]], [[0, 1.2], [0.7, 0]]]),
        "hidden_rates": np.array([[0, 0.3], [0.1, 0]]),
    }


def manual_q():
    """Specify a compound Q directly without the production group builder."""
    q = np.array(
        [[0, 0.3, 0.2, 0], [0.1, 0, 0, 1.2], [0.4, 0, 0, 0.3], [0, 0.7, 0.1, 0]]
    )
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def fixed_fit(tree, observations, **kwargs):
    """Fit a completely specified hidden model, leaving only states uncertain."""
    return tree.pcm.fit_discrete_hidden_ctmc(
        observations,
        2,
        model="ARD",
        hidden_model="ARD",
        fixed_rates=manual_q(),
        state_labels=["A", "B"],
        **kwargs,
    )


def test_public_fixed_q_matches_enumeration(tree, observations):
    """Check every node's joint posterior by summing complete assignments."""
    prior = np.array([0.1, 0.2, 0.3, 0.4])
    fit = fixed_fit(tree, observations, root_prior=prior)
    q = manual_q()
    transitions = {n.idx: expm(q * n.dist) for n in tree[:-1]}
    total, mass = 0.0, np.zeros((tree.nnodes, 4))
    for assignment in product(range(4), repeat=tree.nnodes):
        if any(assignment[i] // 2 != [0, 1, 0][i] for i in range(3)):
            continue
        value = prior[assignment[-1]]
        for node in tree[:-1]:
            value *= transitions[node.idx][
                assignment[node.up.idx], assignment[node.idx]
            ]
        total += value
        for node in tree:
            mass[node.idx, assignment[node.idx]] += value
    result = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        observations, 2, model_fit=fit
    )
    joint = np.array(result["data"].x_joint_posterior.tolist())
    np.testing.assert_allclose(fit.log_likelihood, np.log(total), atol=1e-12)
    np.testing.assert_allclose(joint, mass / total, atol=1e-12)
    np.testing.assert_allclose(
        np.array(result["data"].x_anc_posterior.tolist()),
        joint.reshape(-1, 2, 2).sum(axis=2),
        atol=1e-12,
    )
    np.testing.assert_allclose(
        np.array(result["data"].x_hidden_posterior.tolist()),
        joint.reshape(-1, 2, 2).sum(axis=1),
        atol=1e-12,
    )
    assert fit.nparams == 0 and fit.converged
    np.testing.assert_allclose(fit.qmatrix, q)


@pytest.mark.parametrize(
    "model,hidden_model,k,h,count",
    [
        ("ER", "SYM", 3, 2, 3),
        ("SYM", "SYM", 3, 2, 7),
        ("ARD", "SYM", 3, 2, 13),
        ("ARD", "ARD", 3, 3, 24),
        ("ER", "ER", 2, 1, 1),
    ],
)
def test_constraint_counts(model, hidden_model, k, h, count):
    """Count equality groups rather than entries of the expanded Q matrix."""
    groups = _hidden_groups(k, h, model, hidden_model)
    constraints = RateConstraints(groups)
    assert constraints.nparams == count
    q = constraints.qmatrix(np.zeros(count))
    np.testing.assert_allclose(q.sum(axis=1), 0)
    for i, j in product(range(k * h), repeat=2):
        if i // h != j // h and i % h != j % h:
            assert q[i, j] == 0


@pytest.mark.parametrize(
    "model,rates",
    [
        ("ER", [[0, 0.3], [0.3, 0]]),
        ("SYM", [[0, 0.3], [0.3, 0]]),
        ("ARD", [[0, 0.2], [0.8, 0]]),
    ],
)
def test_one_regime_reduces_to_ordinary_ctmc(tree, observations, model, rates):
    """With matched roots, one regime gives identical likelihood/posteriors."""
    root = [0.8, 0.2]
    hidden = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        observations, 2, model=model, nhidden=1, fixed_rates=rates, root_prior=root
    )
    ordinary = tree.pcm.infer_ancestral_states_discrete_ctmc(
        observations, 2, model=model, fixed_rates=np.array(rates), root_prior=root,
        state_labels=hidden["model_fit"].state_labels,
    )
    assert hidden["model_fit"].log_likelihood == pytest.approx(
        ordinary["model_fit"].log_likelihood, abs=1e-12
    )
    np.testing.assert_allclose(
        np.array(hidden["data"].x_anc_posterior.tolist()),
        np.array(ordinary["data"].x_anc_posterior.tolist()),
        atol=1e-12,
    )


def test_equal_regime_rates_reduce_to_homogeneous_observed_process(tree, observations):
    """Hidden switching cannot alter observations when component Qs match."""
    q = manual_q()
    q[1, 3], q[3, 1] = q[0, 2], q[2, 0]
    prior = [0.1, 0.2, 0.3, 0.4]
    hidden = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        observations,
        2,
        model="ARD",
        hidden_model="ARD",
        fixed_rates=q,
        root_prior=prior,
    )
    ordinary = tree.pcm.infer_ancestral_states_discrete_ctmc(
        observations,
        2,
        model="ARD",
        fixed_rates=np.array([[0, 0.2], [0.4, 0]]),
        root_prior=[0.3, 0.7],
        state_labels=hidden["model_fit"].state_labels,
    )
    assert hidden["model_fit"].log_likelihood == pytest.approx(
        ordinary["model_fit"].log_likelihood, abs=1e-12
    )
    np.testing.assert_allclose(
        np.array(hidden["data"].x_anc_posterior.tolist()),
        np.array(ordinary["data"].x_anc_posterior.tolist()),
        atol=1e-12,
    )


def test_time_units_and_label_permutation(tree, observations):
    """Invert rates when changing time units and retain observed-state order."""
    first = fixed_fit(tree, observations)
    scaled = tree.copy()
    for node in scaled[:-1]:
        node._dist *= 100
    scaled._update()
    second = scaled.pcm.fit_discrete_hidden_ctmc(
        observations[::-1],
        2,
        model="ARD",
        hidden_model="ARD",
        fixed_rates=manual_q() / 100,
        state_labels=["A", "B"],
    )
    assert first.log_likelihood == pytest.approx(second.log_likelihood, abs=1e-12)
    order = [2, 3, 0, 1]
    permuted = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        observations,
        2,
        model="ARD",
        hidden_model="ARD",
        fixed_rates=manual_q()[np.ix_(order, order)],
        state_labels=["B", "A"],
    )
    original = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        observations, 2, model_fit=first
    )
    assert first.log_likelihood == pytest.approx(
        permuted["model_fit"].log_likelihood, abs=1e-12
    )
    np.testing.assert_allclose(
        np.array(permuted["data"].x_joint_posterior.tolist())[:, order],
        np.array(original["data"].x_joint_posterior.tolist()),
        atol=1e-12,
    )


def test_reuse_never_refits_and_rejects_changed_evidence(tree, observations):
    """Identity reordering is harmless, but changed observations/trees are errors."""
    fit = fixed_fit(tree, observations)
    with patch(
        "toytree.pcm.src.discrete.fit_discrete_hidden_ctmc.fit_discrete_hidden_ctmc",
        side_effect=AssertionError("must not refit"),
    ):
        tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            observations[::-1], 2, model_fit=fit
        )
    altered = observations.copy()
    altered.iloc[0] = "B"
    with pytest.raises(ToytreeError, match="do not match"):
        tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(altered, 2, model_fit=fit)
    tree[0]._dist *= 2
    with pytest.raises(ToytreeError, match="do not match"):
        tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            observations, 2, model_fit=fit
        )


@pytest.mark.parametrize(
    "conflict",
    [
        {"model": "SYM"},
        {"hidden_model": "ER"},
        {"nhidden": 3},
        {"state_labels": ["B", "A"]},
        {"hidden_names": ["other", "names"]},
        {"root_prior": [1, 0, 0, 0]},
        {"fixed_rates": np.zeros((4, 4))},
    ],
)
def test_reuse_configuration_conflicts(tree, observations, conflict):
    """Explicit nondefault model constraints cannot silently override a fit."""
    fit = fixed_fit(tree, observations)
    with pytest.raises(ToytreeError, match="conflict"):
        tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            observations, 2, model_fit=fit, **conflict
        )


def test_missing_tips_and_internal_evidence(tree, observations):
    """An internal character fixes only its observed component, not its regime."""
    data = observations.copy()
    data.loc["a"] = np.nan
    data.loc[tree.nnodes - 1] = "B"
    with pytest.warns(UserWarning, match="internal"):
        result = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            data,
            2,
            model="ARD",
            hidden_model="ARD",
            fixed_rates=manual_q(),
            state_labels=["A", "B"],
        )
    p = np.array(result["data"].x_joint_posterior.tolist())
    assert np.all(p[0] > 0)
    assert np.all(p[-1, :2] == 0) and np.all(p[-1, 2:] > 0)
    np.testing.assert_allclose(p.sum(axis=1), 1, atol=1e-12)


def test_zero_branches_and_impossible_evidence(observations):
    """A zero-duration connection cannot reconcile conflicting characters."""
    tree = toytree.tree("(a:0,b:0,c:0);")
    fit = fixed_fit(tree, observations)
    assert fit.log_likelihood == -np.inf and not fit.converged
    with pytest.raises(ToytreeError, match="posterior mass"):
        tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            observations, 2, model_fit=fit
        )


def test_reducible_stationary_prior_needs_explicit_distribution(tree, observations):
    """Uniform fixed priors remain valid when zero switching makes Q reducible."""
    q = manual_q()
    q[0, 1] = q[1, 0] = q[2, 3] = q[3, 2] = 0
    fit = tree.pcm.fit_discrete_hidden_ctmc(
        observations, 2, model="ARD", hidden_model="ARD", fixed_rates=q
    )
    assert fit.converged
    with pytest.raises(ToytreeError, match="unique stationary"):
        tree.pcm.fit_discrete_hidden_ctmc(
            observations,
            2,
            model="ARD",
            hidden_model="ARD",
            fixed_rates=q,
            root_prior="stationary",
        )


def test_free_fit_records_all_starts_and_failed_fits_get_no_weight():
    """Keep convergence failures visible rather than replacing them with success."""
    tree = toytree.rtree.unittree(16, seed=4)
    data = pd.Series([0, 1, 0, 1] * 4, name="x")
    fit = tree.pcm.fit_discrete_hidden_ctmc(data, 2, nstarts=4, max_iter=1, seed=5)
    assert len(fit.optimizer_starts) == 4
    assert fit.nparams == 3
    assert fit.log_likelihood == fit.optimizer_starts.log_likelihood.max()
    assert fit.optimizer_nfev == fit.optimizer_starts.nfev.sum()
    assert not fit.converged
    assert not np.isfinite(toytree.pcm.aic_table([fit]).weight.iloc[0])
    repeated = tree.pcm.fit_discrete_hidden_ctmc(data, 2, nstarts=4, max_iter=1, seed=5)
    np.testing.assert_array_equal(fit.qmatrix, repeated.qmatrix)


@pytest.mark.parametrize(
    "argument,value",
    [
        ("nhidden", 0),
        ("nhidden", True),
        ("nstarts", 0),
        ("nstarts", 1.2),
        ("max_iter", -1),
        ("max_iter", True),
        ("bounds_rates", (0, 1)),
        ("bounds_rates", (2, 1)),
        ("bounds_rates", (1, np.inf)),
        ("root_prior", [1, 0]),
        ("root_prior", [1, -1, 1, 0]),
        ("root_prior", "unknown"),
        ("seed", True),
        ("hidden_model", "bad"),
    ],
)
def test_invalid_controls(tree, observations, argument, value):
    """Reject invalid counts, priors, bounds and RNG controls explicitly."""
    with pytest.raises(ToytreeError):
        tree.pcm.fit_discrete_hidden_ctmc(observations, 2, **{argument: value})


def test_invalid_observation_identities_types_and_absent_labels(tree, observations):
    """Never silently overwrite duplicate identities or coerce Boolean states."""
    invalid = [
        pd.Series([0, 1], index=["a", "a"]),
        pd.Series([0, 1], index=["a", 0]),
        pd.Series([True, False, True]),
        pd.Series([0, 0.5, 1]),
        pd.Series([0, np.inf, 1]),
        np.array([0, 1, 0]),
        pd.DataFrame({"x": observations}),
    ]
    for data in invalid:
        with pytest.raises(ToytreeError):
            tree.pcm.fit_discrete_hidden_ctmc(data, 2)
    with pytest.raises(ToytreeError, match="state_labels"):
        tree.pcm.fit_discrete_hidden_ctmc(pd.Series([0, 0, 0]), 2)


def test_fixed_rate_group_conflicts_and_forbidden_changes(tree, observations):
    """Tied entries, fixed zeros and structural zeros obey distinct constraints."""
    q = manual_q()
    with pytest.raises(ToytreeError, match="shared rate"):
        tree.pcm.fit_discrete_hidden_ctmc(observations, 2, fixed_rates=q)
    q[0, 3] = 0.1
    with pytest.raises(ToytreeError, match="Simultaneous"):
        tree.pcm.fit_discrete_hidden_ctmc(
            observations, 2, model="ARD", hidden_model="ARD", fixed_rates=q
        )
    constraints = np.full((4, 4), np.nan)
    constraints[0, 2] = 0
    fit = tree.pcm.fit_discrete_hidden_ctmc(
        observations, 2, fixed_rates=constraints, nstarts=1, max_iter=10
    )
    assert fit.qmatrix[0, 2] == fit.qmatrix[2, 0] == 0
    assert fit.nparams == 2


def test_simulator_truth_order_q_and_rng(tree, params):
    """Generative direct matrices and observed/hidden labels stay paired."""
    original = tree.get_node_data().copy(deep=True)
    kwargs = dict(
        nstates=2,
        model="ARD",
        hidden_model="ARD",
        params=params,
        state_labels=["A", "B"],
        hidden_names=["slow", "fast"],
        name="x",
    )
    first = tree.pcm.simulate_discrete_hidden_trait(**kwargs, seed=9)
    repeated = tree.pcm.simulate_discrete_hidden_trait(**kwargs, seed=9)
    pd.testing.assert_frame_equal(first, repeated)
    pd.testing.assert_frame_equal(tree.get_node_data(), original)
    np.testing.assert_array_equal(first.attrs["qmatrix"], manual_q())
    assert first.attrs["compound_states"] == (
        ("A", "slow"),
        ("A", "fast"),
        ("B", "slow"),
        ("B", "fast"),
    )
    assert list(first) == ["x", "x_hidden"] and len(first) == tree.nnodes
    rng = np.random.default_rng(9)
    tree.pcm.simulate_discrete_hidden_trait(**kwargs, seed=rng)
    expected_rng = np.random.default_rng(9)
    assert rng.random() != expected_rng.random()
    fit = fixed_fit(tree, first.x.iloc[: tree.ntips], hidden_names=["slow", "fast"])
    np.testing.assert_array_equal(
        fit.simulation_params["observed_rates"], params["observed_rates"]
    )
    np.testing.assert_array_equal(
        fit.simulation_params["hidden_rates"], params["hidden_rates"]
    )


def test_simulator_edge_transition_frequencies(params):
    """Independent terminal draws match a matrix exponential on a large star."""
    tree = toytree.tree("(" + ",".join(f"t{i}:.5" for i in range(8000)) + ");")
    sim = tree.pcm.simulate_discrete_hidden_trait(
        2,
        model="ARD",
        hidden_model="ARD",
        params=params,
        root_prior=[1, 0, 0, 0],
        hidden_names=[0, 1],
        seed=21,
    )
    counts = np.bincount((sim.X * 2 + sim.X_hidden).iloc[: tree.ntips], minlength=4)
    expected = expm(manual_q() * 0.5)[0]
    np.testing.assert_allclose(counts / tree.ntips, expected, atol=0.018, rtol=0)


def test_simulator_zero_branches_and_inplace(params):
    """Zero edges preserve both components and tips_only limits returned rows."""
    tree = toytree.tree("(a:0,b:0,c:0);")
    sim = tree.pcm.simulate_discrete_hidden_trait(
        2,
        model="ARD",
        hidden_model="ARD",
        params=params,
        root_prior=[0, 0, 0, 1],
        hidden_names=[0, 1],
        inplace=True,
        tips_only=True,
        seed=2,
    )
    assert len(sim) == tree.ntips
    assert (sim.X == 1).all() and (sim.X_hidden == 1).all()
    np.testing.assert_array_equal(tree.get_tip_data("X").to_numpy(), sim.X.to_numpy())


@pytest.mark.parametrize(
    "override",
    [
        {"params": None},
        {"params": {"observed_rates": [1], "hidden_rates": [1]}},
        {"tips_only": 1},
        {"inplace": "yes"},
        {"name": "name"},
        {"name": ""},
        {"state_labels": ["A", "A"]},
        {"hidden_names": [True, False]},
        {"seed": -2},
    ],
)
def test_simulator_invalid_inputs(tree, params, override):
    """Malformed simulation requests fail before modifying the tree."""
    kwargs = dict(model="ARD", hidden_model="ARD", params=params)
    kwargs.update(override)
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_discrete_hidden_trait(2, **kwargs)


def test_hidden_polytomy_underflow_and_root_posterior():
    """Check a large star against an independent closed-form root mixture."""
    from scipy.special import logsumexp

    tree = toytree.tree("(" + ",".join(f"t{i}:1" for i in range(1600)) + ");")
    data = pd.Series(np.arange(tree.ntips) % 2, name="x")
    q = manual_q()
    prior = np.array([0.1, 0.2, 0.3, 0.4])
    transition = expm(q)
    root_logweights = np.log(prior) + 800 * np.log(transition[:, :2].sum(axis=1))
    root_logweights += 800 * np.log(transition[:, 2:].sum(axis=1))
    expected = logsumexp(root_logweights)
    result = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        data, 2, model="ARD", hidden_model="ARD", fixed_rates=q, root_prior=prior
    )
    assert expected < -745
    assert result["model_fit"].log_likelihood == pytest.approx(expected, abs=2e-9)
    joint = np.array(result["data"].x_joint_posterior.tolist())
    np.testing.assert_allclose(
        joint[-1], np.exp(root_logweights - expected), atol=1e-11
    )
    np.testing.assert_allclose(joint.sum(axis=1), 1, atol=1e-12)


def test_matched_corhmm_fixtures():
    """Match fixed-Q likelihoods and all internal compound-state marginals."""
    from pathlib import Path

    base = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    cases = pd.read_csv(base / "r_hidden_cases.csv")
    rates = pd.read_csv(base / "r_hidden_rates.csv")
    traits = pd.read_csv(base / "r_hidden_traits.csv")
    probabilities = pd.read_csv(base / "r_hidden_posteriors.csv")
    assert len(cases) == 36
    for case in cases.itertuples():
        tree = toytree.tree(case.newick)
        r = rates[rates.case == case.case]
        q = r.pivot(index="from", columns="to", values="rate").to_numpy()
        prior = r[r["to"] == 0].sort_values("from").root_prior.to_numpy()
        t = traits[traits.case == case.case]
        data = pd.Series(t.state.to_numpy(), index=t.tip, name="x")
        result = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
            data,
            case.nstates,
            model=case.model,
            hidden_model=case.hidden_model,
            fixed_rates=q,
            root_prior=prior,
            state_labels=list(range(case.nstates)),
        )
        assert result["model_fit"].log_likelihood == pytest.approx(
            case.log_likelihood, abs=1e-9
        )
        p = probabilities[probabilities.case == case.case]
        for node in tree[tree.ntips :]:
            key = "|".join(sorted(node.get_leaf_names()))
            expected = (
                p[p.node == key].sort_values("compound_state").probability.to_numpy()
            )
            np.testing.assert_allclose(
                result["data"].loc[node.idx, "x_joint_posterior"],
                expected,
                atol=1e-9,
                err_msg=case.case,
            )


@pytest.mark.parametrize("invalid_objective", [np.nan, np.inf, -np.inf])
def test_nonfinite_start_cannot_hide_a_finite_fit(
    tree, observations, invalid_objective
):
    """Optimizer failures never displace a later finite candidate."""
    from scipy.optimize import OptimizeResult

    calls = []

    def optimizer(fun, x, **kwargs):
        value = invalid_objective if not calls else fun(x)
        calls.append(value)
        return OptimizeResult(
            x=x,
            fun=value,
            success=np.isfinite(value),
            message="controlled optimizer output",
            nit=1,
            nfev=1,
        )

    with patch("toytree.pcm.src.discrete._ctmc_fit.minimize", optimizer):
        fit = tree.pcm.fit_discrete_hidden_ctmc(observations, 2, nstarts=2)
    assert fit.converged
    assert fit.log_likelihood == -calls[1]
    assert not np.isfinite(fit.optimizer_starts.iloc[0].log_likelihood)


def test_rate_search_endpoint_is_reported(tree, observations):
    """The boundary diagnostic describes the actual numerical search bounds."""
    from scipy.optimize import OptimizeResult

    def optimizer(fun, x, **kwargs):
        endpoint = np.full(len(x), np.log(0.5))
        return OptimizeResult(
            x=endpoint,
            fun=fun(endpoint),
            success=True,
            message="controlled endpoint",
            nit=1,
            nfev=1,
        )

    with patch("toytree.pcm.src.discrete._ctmc_fit.minimize", optimizer):
        fit = tree.pcm.fit_discrete_hidden_ctmc(
            observations, 2, nstarts=1, bounds_rates=(0.01, 0.5)
        )
    assert fit.boundary and fit.converged


def test_integer_states_promoted_to_float_by_missing_values(tree):
    """Pandas missing-value promotion must not invalidate integer categories."""
    data = pd.Series([0, np.nan, 1], name="x")
    reference = pd.Series([0, None, 1], name="x", dtype=object)
    kwargs = dict(
        nstates=2,
        model="ARD",
        hidden_model="ARD",
        fixed_rates=manual_q(),
        state_labels=[0, 1],
    )
    expected = tree.pcm.fit_discrete_hidden_ctmc(reference, **kwargs)
    actual = tree.pcm.fit_discrete_hidden_ctmc(data, **kwargs)
    assert actual.log_likelihood == pytest.approx(expected.log_likelihood, abs=1e-12)


@pytest.mark.parametrize("values", [[0, False, 1], [False, 0, 1], [1, True, 0]])
def test_boolean_observations_are_rejected_before_deduplication(tree, values):
    """Boolean/int equality must not hide an invalid categorical observation."""
    data = pd.Series(values, dtype=object, name="x")
    with pytest.raises(ToytreeError, match="Boolean"):
        tree.pcm.fit_discrete_hidden_ctmc(
            data, 2, state_labels=[0, 1], model="ARD", hidden_model="ARD",
            fixed_rates=manual_q(),
        )


@pytest.mark.parametrize("source_kind", ["feature", "categorical", "series"])
def test_declared_order_and_absent_states_survive_input_forms(tree, source_kind):
    """A missing category must not drop its declared place in the compound Q."""
    data = pd.Series(["B", "B", "B"], name="x")
    data.attrs["metadata"] = {"state_labels": ("B", "A")}
    if source_kind == "feature":
        tree.set_node_data("x", data, inplace=True)
        source = "x"
    elif source_kind == "categorical":
        source = pd.Series(pd.Categorical(data, categories=["B", "A"]), name="x")
    else:
        source = data
    kwargs = dict(model="ARD", hidden_model="ARD", fixed_rates=manual_q())
    fit = tree.pcm.fit_discrete_hidden_ctmc(source, 2, **kwargs)
    expected = tree.pcm.fit_discrete_hidden_ctmc(
        data, 2, state_labels=["B", "A"], **kwargs,
    )
    assert fit.state_labels == ("B", "A")
    assert fit.log_likelihood == pytest.approx(expected.log_likelihood)


def test_hidden_probability_features_retain_their_own_label_orders(tree, observations):
    """Character and regime probability tuples need distinct plotting labels."""
    fit = tree.pcm.fit_discrete_hidden_ctmc(
        observations, 2, model="ARD", hidden_model="ARD", fixed_rates=manual_q(),
        state_labels=["B", "A"], hidden_names=["fast", "slow"],
    )
    result = tree.pcm.infer_ancestral_states_discrete_hidden_ctmc(
        observations, 2, model_fit=fit, inplace=True,
    )
    for feature, labels in [
        ("x_anc_posterior", ("B", "A")),
        ("x_hidden_posterior", ("fast", "slow")),
        ("x_joint_posterior", (0, 1, 2, 3)),
    ]:
        meta = tree.feature_metadata[feature]
        assert meta["state_labels"] == labels
        assert meta["type"] == "probabilities"
        assert result["data"].attrs["feature_metadata"][feature] == meta
    assert tree.feature_metadata["x_joint_posterior"]["notes"] == {
        "compound_states": [list(pair) for pair in fit.compound_states],
    }
    assert result["data"].attrs["compound_states"] == fit.compound_states


def test_simulated_feature_preserves_unobserved_categories(tree):
    """Zero-rate simulations still declare states absent from their tips."""
    params = {"observed_rates": np.zeros((2, 2, 2)), "hidden_rates": np.zeros((2, 2))}
    tree.pcm.simulate_discrete_hidden_trait(
        2, params=params, root_prior=[1, 0, 0, 0], state_labels=["B", "A"],
        hidden_names=["fast", "slow"], tips_only=True, inplace=True, name="x", seed=1,
    )
    fit = tree.pcm.fit_discrete_hidden_ctmc("x", 2, fixed_rates=np.zeros((4, 4)))
    assert fit.state_labels == ("B", "A")
    assert tree.feature_metadata["x_hidden"]["state_labels"] == ("fast", "slow")


def test_simulated_hidden_column_uses_its_own_categories(tree):
    """A selected column must not inherit the other component's state order."""
    params = {"observed_rates": np.zeros((2, 2, 2)), "hidden_rates": np.zeros((2, 2))}
    frame = tree.pcm.simulate_discrete_hidden_trait(
        2, params=params, root_prior=[1, 0, 0, 0], state_labels=["B", "A"],
        hidden_names=["fast", "slow"], name="x", seed=1,
    )
    fit = tree.pcm.fit_discrete_hidden_ctmc(
        frame.x_hidden.iloc[:tree.ntips], 2, fixed_rates=np.zeros((4, 4)),
    )
    assert fit.state_labels == ("fast", "slow")


@pytest.mark.parametrize("bad_values", [[np.nan] * 3, [np.inf] * 3, [1000.] * 3, [0.]])
def test_invalid_optimizer_parameters_do_not_displace_valid_start(tree, observations, bad_values):
    """A finite claimed score cannot make an invalid returned Q usable."""
    from scipy.optimize import OptimizeResult
    calls = []

    def optimizer(fun, x, **kwargs):
        first = not calls
        calls.append(1)
        return OptimizeResult(
            x=np.array(bad_values) if first else x,
            fun=-1e6 if first else fun(x), success=True,
            message="controlled result", nit=1, nfev=1,
        )

    with patch("toytree.pcm.src.discrete._ctmc_fit.minimize", optimizer):
        fit = tree.pcm.fit_discrete_hidden_ctmc(observations, 2, nstarts=2)
    assert fit.converged
    assert np.isfinite(fit.qmatrix).all()
    assert fit.optimizer_starts.iloc[0].log_likelihood == -np.inf
    assert "invalid" in fit.optimizer_starts.iloc[0].optimizer_message


def test_optimizer_objective_is_verified_at_returned_rates(tree, observations):
    """A stale finite objective must not be reported for a different Q."""
    from scipy.optimize import OptimizeResult

    def optimizer(fun, x, **kwargs):
        return OptimizeResult(x=x, fun=-12345., success=True, message="stale", nit=1, nfev=1)

    with patch("toytree.pcm.src.discrete._ctmc_fit.minimize", optimizer):
        fit = tree.pcm.fit_discrete_hidden_ctmc(observations, 2, nstarts=1)
    reference = tree.pcm.fit_discrete_hidden_ctmc(
        observations, 2, fixed_rates=fit.qmatrix, root_prior=fit.root_prior,
    )
    assert fit.log_likelihood == pytest.approx(reference.log_likelihood)
    assert fit.optimizer_nfev == 2

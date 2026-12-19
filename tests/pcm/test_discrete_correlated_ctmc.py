"""Independent enumeration and contracts for paired binary CTMC models."""

from itertools import product

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import expm

import toytree
from toytree.pcm.src.discrete._ctmc_fit import RateConstraints
from toytree.pcm.src.discrete.fit_discrete_correlated_ctmc import _correlated_groups
from toytree.utils import ToytreeError


@pytest.fixture
def tree():
    """Use an asymmetric tree to expose direction and time conventions."""
    return toytree.tree("((a:.2,b:.3):.4,c:.5);")


@pytest.fixture
def observations():
    """Retain two complete binary character orders in a small dataset."""
    return pd.DataFrame(
        {"habitat": ["dry", "wet", "dry"], "form": [0, 1, 1]}, index=["a", "b", "c"]
    )


def direct_q(independent=False):
    """Specify all eight allowed rates independently of the group constructor."""
    q = np.array(
        [[0, 0.2, 0.4, 0], [0.5, 0, 0, 0.8], [0.7, 0, 0, 0.9], [0, 0.3, 0.6, 0.0]]
    )
    if independent:
        q[1, 3], q[3, 1], q[2, 3], q[3, 2] = q[0, 2], q[2, 0], q[0, 1], q[1, 0]
    np.fill_diagonal(q, -q.sum(axis=1))
    return q


def enumerate_joint(tree, frame, q, prior, orders):
    """Sum all node assignments, including missing components and internal evidence."""
    frame = frame.copy()
    frame.index = [
        tree.get_nodes(i)[0].idx if isinstance(i, str) else i for i in frame.index
    ]
    states = list(product(*orders))
    transitions = {n.idx: expm(q * n.dist) for n in tree[:-1]}
    total, mass = 0.0, np.zeros((tree.nnodes, 4))
    for assignment in product(range(4), repeat=tree.nnodes):
        if any(
            not pd.isna(value) and states[assignment[idx]][k] != value
            for idx, row in frame.iterrows()
            for k, value in enumerate(row)
        ):
            continue
        prob = prior[assignment[-1]]
        for node in tree[:-1]:
            prob *= transitions[node.idx][assignment[node.up.idx], assignment[node.idx]]
        total += prob
        for i, state in enumerate(assignment):
            mass[i, state] += prob
    return np.log(total), mass / total


@pytest.mark.parametrize("missing", [False, True])
@pytest.mark.parametrize("internal", [False, True])
def test_joint_and_component_posteriors_match_enumeration(
    tree, observations, missing, internal
):
    """Every joint/marginal node probability matches exhaustive independent sums."""
    if missing:
        observations.loc["b", "form"] = np.nan
    if internal:
        observations.loc[3] = ["wet", np.nan]
    prior = np.array([0.1, 0.2, 0.3, 0.4])
    q = direct_q()
    names = {"habitat": ["dry", "wet"], "form": [0, 1]}
    if internal:
        with pytest.warns(UserWarning, match="internal"):
            rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
                observations, fixed_rates=q, root_prior=prior, state_labels=names
            )
    else:
        rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
            observations, fixed_rates=q, root_prior=prior, state_labels=names
        )
    ll, joint = enumerate_joint(tree, observations, q, prior, list(names.values()))
    fit = rec["model_fit"]
    assert fit.log_likelihood == pytest.approx(ll, abs=1e-12)
    assert fit.nparams == 0 and fit.converged
    np.testing.assert_allclose(rec["joint_posterior"], joint, atol=1e-12)
    for name, p in zip(
        names,
        [joint.reshape(-1, 2, 2).sum(axis=2), joint.reshape(-1, 2, 2).sum(axis=1)],
    ):
        np.testing.assert_allclose(
            rec["data"][name + "_anc_posterior"].tolist(), p, atol=1e-12
        )
    assert list(rec["joint_posterior"].columns) == list(product(*names.values()))
    assert rec["joint_posterior"].columns.names == list(names)


def test_independent_process_and_product_root_factorize(tree, observations):
    """Match two ordinary directional CTMCs at the same fixed Q and root priors."""
    root1, root2 = np.array([0.3, 0.7]), np.array([0.8, 0.2])
    pair = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        observations,
        model="independent",
        fixed_rates=direct_q(True),
        root_prior=np.kron(root1, root2),
    )
    singles = []
    for name, q, prior in [
        ("habitat", [[0, 0.4], [0.7, 0]], root1),
        ("form", [[0, 0.2], [0.5, 0]], root2),
    ]:
        singles.append(
            tree.pcm.infer_ancestral_states_discrete_ctmc(
                observations[name],
                2,
                model="ARD",
                state_labels=pair["model_fit"].state_labels[name],
                fixed_rates=np.array(q),
                root_prior=prior,
            )
        )
    assert pair["model_fit"].log_likelihood == pytest.approx(
        sum(s["model_fit"].log_likelihood for s in singles), abs=1e-12
    )
    p1 = np.array(singles[0]["data"].habitat_anc_posterior.tolist())
    p2 = np.array(singles[1]["data"].form_anc_posterior.tolist())
    np.testing.assert_allclose(
        pair["joint_posterior"],
        (p1[:, :, None] * p2[:, None, :]).reshape(-1, 4),
        atol=1e-12,
    )
    dependent_root = tree.pcm.fit_discrete_correlated_ctmc(
        observations,
        "independent",
        fixed_rates=direct_q(True),
        root_prior=[0.5, 0, 0, 0.5],
    )
    assert not np.isclose(
        dependent_root.log_likelihood, pair["model_fit"].log_likelihood
    )


@pytest.mark.parametrize("model,count", [("independent", 4), ("dependent", 8)])
def test_rate_group_parameter_counts_and_interpretation(
    tree, observations, model, count
):
    """Count independently estimated rates and expose all conditional transitions."""
    groups = _correlated_groups(model)
    assert RateConstraints(groups).nparams == count
    fixed = np.full((4, 4), np.nan)
    fixed[0, 1] = 0.0
    assert RateConstraints(groups, fixed).nparams == count - 1
    fit = tree.pcm.fit_discrete_correlated_ctmc(observations, model, nstarts=1, seed=2)
    assert fit.nparams == count and len(fit.parameter_table) == 8
    assert fit.nobs == 3 and fit.nobserved_by_trait == {"habitat": 3, "form": 3}
    assert (
        fit.qmatrix[
            np.array(
                [
                    [False, False, False, True],
                    [False, False, True, False],
                    [False, True, False, False],
                    [True, False, False, False],
                ]
            )
        ]
        == 0
    ).all()
    for row in fit.parameter_table.itertuples():
        k = fit.trait_names.index(row.character)
        origin = [None, None]
        destination = [None, None]
        origin[k], destination[k] = row.from_state, row.to_state
        origin[1 - k] = destination[1 - k] = row.conditioning_state
        i, j = (
            fit.compound_states.index(tuple(origin)),
            fit.compound_states.index(tuple(destination)),
        )
        assert row.rate == fit.qmatrix[i, j]


def test_reuse_alignment_and_feature_input(tree, observations):
    """Resolve rows by identity and reject mismatched evidence or configuration."""
    fit = tree.pcm.fit_discrete_correlated_ctmc(observations, fixed_rates=direct_q())
    rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        observations.iloc[::-1], model_fit=fit, inplace=True
    )
    for name in observations:
        tree.set_node_data(name, observations[name], inplace=True)
    other = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        ["habitat", "form"], model_fit=fit
    )
    pd.testing.assert_frame_equal(rec["joint_posterior"], other["joint_posterior"])
    assert "habitat_anc" in tree.features
    for data in [
        observations[["form", "habitat"]],
        observations.assign(form=[1, 0, 0]),
    ]:
        with pytest.raises(ToytreeError, match="do not match"):
            tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
                data, model_fit=fit
            )
    with pytest.raises(ToytreeError, match="root_prior"):
        tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
            observations, root_prior=[1, 0, 0, 0], model_fit=fit
        )


def test_structural_and_equality_constraints(tree, observations):
    """Reject impossible direct events and contradictory independent equalities."""
    with pytest.raises(ToytreeError, match="conflict"):
        tree.pcm.fit_discrete_correlated_ctmc(
            observations, "independent", fixed_rates=direct_q()
        )
    bad = direct_q()
    bad[0, 3] = 0.1
    with pytest.raises(ToytreeError, match="Simultaneous"):
        tree.pcm.fit_discrete_correlated_ctmc(observations, fixed_rates=bad)
    with pytest.raises(ToytreeError, match="Simultaneous"):
        tree.pcm.simulate_discrete_correlated_trait(params=bad)


def test_generator_order_rng_and_metadata(tree):
    """Preserve complete label metadata, exact zero edges and reproducible streams."""
    names = {"first": ["yes|no", "yes"], "second": [8, 9]}
    kwargs = dict(
        model="independent",
        params=direct_q(True),
        names=tuple(names),
        state_labels=names,
    )
    a = tree.pcm.simulate_discrete_correlated_trait(**kwargs, seed=31)
    b = tree.pcm.simulate_discrete_correlated_trait(
        **kwargs, seed=31, tips_only=True, inplace=True
    )
    pd.testing.assert_frame_equal(a.iloc[: tree.ntips], b)
    assert a.attrs["compound_states"] == tuple(product(*names.values()))
    fit = tree.pcm.fit_discrete_correlated_ctmc(
        b, "independent", fixed_rates=a.attrs["qmatrix"]
    )
    assert fit.state_labels == {k: tuple(v) for k, v in names.items()}
    rng = np.random.default_rng(2)
    before = repr(rng.bit_generator.state)
    tree.pcm.simulate_discrete_correlated_trait(**kwargs, seed=rng)
    assert repr(rng.bit_generator.state) != before
    tree[0]._dist = 0.0
    c = tree.pcm.simulate_discrete_correlated_trait(**kwargs, seed=31)
    np.testing.assert_array_equal(c.loc[0], c.loc[tree[0].up.idx])


def test_impossible_evidence_is_not_clipped(tree, observations):
    """Fixed zero rates cannot explain changing observed joint states."""
    fit = tree.pcm.fit_discrete_correlated_ctmc(
        observations, fixed_rates=np.zeros((4, 4))
    )
    assert np.isneginf(fit.log_likelihood) and not fit.converged
    with pytest.raises(ToytreeError, match="posterior mass"):
        tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
            observations, model_fit=fit
        )
    with pytest.raises(ToytreeError, match="unique stationary"):
        tree.pcm.simulate_discrete_correlated_trait(
            params=np.zeros((4, 4)), root_prior="stationary"
        )


@pytest.mark.parametrize(
    "case,match",
    [
        ("duplicate", "unique"),
        ("alias", "same node"),
        ("bool", "Boolean"),
        ("fractional", "integers"),
        ("columns", "two binary"),
        ("missing_state", "state_labels"),
    ],
)
def test_input_hardening(tree, observations, case, match):
    """Reject identity collisions and ambiguous categorical inputs explicitly."""
    if case == "duplicate":
        observations.index = ["a", "a", "c"]
    if case == "alias":
        observations.loc[0] = ["dry", 0]
    if case == "bool":
        observations["form"] = [True, False, True]
    if case == "fractional":
        observations["form"] = [0.0, 0.5, 1.0]
    if case == "columns":
        observations["third"] = 0
    if case == "missing_state":
        observations["form"] = 1
    with pytest.raises(ToytreeError, match=match):
        tree.pcm.fit_discrete_correlated_ctmc(observations)


def test_all_missing_and_partial_missing_masks(tree):
    """Retain unit likelihood and unconditional marginals for missing evidence."""
    data = pd.DataFrame(np.nan, index=range(tree.ntips), columns=["x", "y"])
    names = {"x": [0, 1], "y": [0, 1]}
    q = direct_q()
    prior = np.array([0.1, 0.2, 0.3, 0.4])
    rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        data, state_labels=names, fixed_rates=q, root_prior=prior
    )
    assert rec["model_fit"].log_likelihood == pytest.approx(0.0, abs=1e-12)
    assert rec["model_fit"].nobs == 0
    np.testing.assert_allclose(rec["joint_posterior"].iloc[-1], prior)
    for node in tree[: tree.ntips]:
        t = sum(n.dist for n in [node, *node.iter_ancestors()] if not n.is_root())
        np.testing.assert_allclose(
            rec["joint_posterior"].iloc[node.idx], prior @ expm(q * t), atol=1e-12
        )
    with pytest.raises(ToytreeError, match="observed state"):
        tree.pcm.fit_discrete_correlated_ctmc(data, state_labels=names)


def test_large_polytomy_with_partial_components_is_log_stable():
    """Compare a below-underflow likelihood and root posterior with a closed sum."""
    from scipy.special import logsumexp

    n = 1200
    tree = toytree.tree("(" + ",".join(f"t{i}:.8" for i in range(n)) + ");")
    data = pd.DataFrame({"x": np.arange(n) % 2, "y": (np.arange(n) // 2) % 2})
    data.loc[::3, "y"] = np.nan
    q, prior = direct_q(), np.array([0.1, 0.2, 0.3, 0.4])
    P = expm(q * 0.8)
    root_log = np.log(prior)
    for row in data.itertuples(index=False):
        mask = [
            i
            for i, (a, b) in enumerate(product([0, 1], repeat=2))
            if a == row.x and (pd.isna(row.y) or b == row.y)
        ]
        root_log += np.log(P[:, mask].sum(axis=1))
    rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        data, fixed_rates=q, root_prior=prior, state_labels={"x": [0, 1], "y": [0, 1]}
    )
    assert rec["model_fit"].log_likelihood < -745
    assert rec["model_fit"].log_likelihood == pytest.approx(
        logsumexp(root_log), abs=1e-8
    )
    np.testing.assert_allclose(
        rec["joint_posterior"].iloc[-1],
        np.exp(root_log - logsumexp(root_log)),
        atol=1e-10,
    )
    np.testing.assert_allclose(rec["joint_posterior"].sum(axis=1), 1.0, atol=1e-12)


def test_label_permutation_and_time_rescaling(tree, observations):
    """Permuting a component's order or changing branch units preserves conditioning."""
    q, prior = direct_q(), np.array([0.1, 0.2, 0.3, 0.4])
    rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        observations, fixed_rates=q, root_prior=prior
    )
    perm = [2, 3, 0, 1]
    alternate = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        observations,
        fixed_rates=q[np.ix_(perm, perm)],
        root_prior=prior[perm],
        state_labels={"habitat": ["wet", "dry"], "form": [0, 1]},
    )
    np.testing.assert_allclose(
        rec["joint_posterior"], alternate["joint_posterior"].iloc[:, perm], atol=1e-12
    )
    scaled = tree.copy()
    for node in scaled[:-1]:
        node._dist *= 10
    scaled._update()
    other = scaled.pcm.infer_ancestral_states_discrete_correlated_ctmc(
        observations, fixed_rates=q / 10, root_prior=prior
    )
    assert rec["model_fit"].log_likelihood == pytest.approx(
        other["model_fit"].log_likelihood, abs=1e-12
    )
    np.testing.assert_allclose(
        rec["joint_posterior"], other["joint_posterior"], atol=1e-12
    )


@pytest.mark.parametrize(
    "kwargs,match",
    [
        ({"model": "ER"}, "independent or dependent"),
        ({"nstarts": 0}, "nstarts"),
        ({"max_iter": False}, "max_iter"),
        ({"bounds_rates": (0.0, 1.0)}, "positive"),
        ({"bounds_rates": (2.0, 1.0)}, "bounds_rates"),
        ({"root_prior": [0.1] * 4}, "summing"),
        ({"state_labels": {"habitat": ["dry", "wet"]}}, "each trait"),
    ],
)
def test_control_validation(tree, observations, kwargs, match):
    """Reject unsupported model families, malformed orders and numeric controls."""
    with pytest.raises(ToytreeError, match=match):
        tree.pcm.fit_discrete_correlated_ctmc(observations, **kwargs)


def test_matched_phytools_likelihood_and_joint_posteriors():
    """Reevaluate fitPagel Q and compare separate ancr.fitMk marginal references."""
    from pathlib import Path

    folder = Path(__file__).resolve().parents[2] / "validation/pcm_inference/fixtures"
    cases = pd.read_csv(folder / "r_correlated_cases.csv")
    rates = pd.read_csv(folder / "r_correlated_rates.csv")
    traits = pd.read_csv(folder / "r_correlated_traits.csv")
    posterior = pd.read_csv(folder / "r_correlated_posteriors.csv")
    assert len(cases) == 24
    for case in cases.itertuples():
        tree = toytree.tree(case.newick)
        for node in tree[:-1]:
            node._dist *= case.units
        tree._update()
        rate = rates[rates.case == case.case]
        q = rate.pivot(index="from", columns="to", values="rate").to_numpy()
        prior = rate[rate["to"] == 0].sort_values("from").root_prior.to_numpy()
        data = traits[traits.case == case.case].set_index("tip")[["X1", "X2"]]
        rec = tree.pcm.infer_ancestral_states_discrete_correlated_ctmc(
            data, case.model, fixed_rates=q, root_prior=prior
        )
        assert rec["model_fit"].log_likelihood == pytest.approx(
            case.log_likelihood, abs=1e-8
        ), case.case
        expected = posterior[posterior.case == case.case]
        for node in tree[tree.ntips :]:
            key = "|".join(sorted(node.get_leaf_names()))
            p = (
                expected[expected.node == key]
                .sort_values("compound_state")
                .probability.to_numpy()
            )
            np.testing.assert_allclose(
                rec["joint_posterior"].loc[node.idx], p, atol=1e-8, err_msg=case.case
            )


def test_all_zero_tree_allows_fixed_evaluation_but_not_rate_estimation():
    """Zero durations supply no information about transition rates."""
    tree = toytree.tree("(a:0,b:0);")
    data = pd.DataFrame({"x": [0, 0], "y": [0, 0]})
    names = {"x": [0, 1], "y": [0, 1]}
    with pytest.raises(ToytreeError, match="Positive branch duration"):
        tree.pcm.fit_discrete_correlated_ctmc(data, state_labels=names)
    fixed = tree.pcm.fit_discrete_correlated_ctmc(
        data, state_labels=names, fixed_rates=direct_q()
    )
    assert fixed.log_likelihood == pytest.approx(-np.log(4)) and fixed.converged

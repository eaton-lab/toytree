#!/usr/bin/env python

"""Tests for discrete CTMC stochastic character mapping."""

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.simulation.sim_stochastic_mapping import (
    _sample_branch_history_rejection,
    _sample_branch_history_uniformized,
)
from toytree.utils import ToytreeError


@pytest.fixture
def tree_data_fit(
    make_unittree,
    simulate_discrete_tips,
    add_feature_from_tip_series,
):
    """Create a reproducible tree, tip data series, and fitted MK model."""
    tree = make_unittree(ntips=7, treeheight=1.0, seed=123)
    data = simulate_discrete_tips(
        tree=tree,
        nstates=2,
        model="ER",
        seed=123,
        as_int=True,
        set_tip_index=True,
        state_labels=range(2),
    )
    tree = add_feature_from_tip_series(
        tree=tree,
        feature="X",
        series=data,
        default=np.nan,
    )
    fit = toytree.pcm.fit_discrete_ctmc(
        tree=tree,
        data=data,
        nstates=2,
        model="ER",
    )
    return tree, data, fit


def test_feature_name_input_and_schema(tree_data_fit):
    """Accept feature-name input and return expected segment schema."""
    tree, _, fit = tree_data_fit
    out = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=2,
        seed=1,
    )
    assert isinstance(out, toytree.pcm.PCMStochasticMapResult)
    for col in [
        "map_id",
        "edge_id",
        "child",
        "parent",
        "state",
        "state_idx",
        "t_start",
        "t_end",
        "duration",
        "time_abs_start",
        "time_abs_end",
    ]:
        assert col in out.segments.columns
    assert sorted(out.segments["map_id"].unique().tolist()) == [0, 1]


def test_series_input(tree_data_fit):
    """Accept direct Series input for tip-level trait states."""
    tree, data, fit = tree_data_fit
    out = toytree.pcm.simulate_stochastic_map(
        tree=tree,
        data=data,
        model_fit=fit,
        nreplicates=1,
        seed=2,
    )
    assert isinstance(out, toytree.pcm.PCMStochasticMapResult)
    assert out.segments["map_id"].nunique() == 1


def test_duration_sums_match_edge_lengths(tree_data_fit):
    """Ensure segment durations sum to branch lengths per edge/map."""
    tree, _, fit = tree_data_fit
    out = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=2,
        seed=3,
    )
    dists = tree.get_node_data("dist").to_numpy(dtype=float)
    sums = out.segments.groupby(["map_id", "edge_id"], as_index=False)["duration"].sum()
    edges = tree.get_edges("idx")
    for _, row in sums.iterrows():
        edge_id = int(row["edge_id"])
        child = int(edges[edge_id, 0])
        assert float(row["duration"]) == pytest.approx(float(dists[child]), abs=1e-6)


def test_segments_run_from_sampled_parent_to_sampled_child(tree_data_fit):
    """Segment endpoints and times follow evolutionary direction."""
    tree, _, fit = tree_data_fit
    out = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=2,
        seed=4,
    )
    states = out.node_states.set_index(["map_id", "node"])["state_idx"]
    heights = tree.get_node_data("height").to_numpy(dtype=float)
    edge_table = out.edge_table.set_index("edge_id")
    for (map_id, edge_id), frame in out.segments.groupby(["map_id", "edge_id"]):
        frame = frame.sort_values("t_start")
        edge = edge_table.loc[edge_id]
        parent = int(edge["parent"])
        child = int(edge["child"])
        length = float(edge["length"])
        assert int(frame.iloc[0]["state_idx"]) == int(states.loc[(map_id, parent)])
        assert int(frame.iloc[-1]["state_idx"]) == int(states.loc[(map_id, child)])
        assert float(frame.iloc[0]["t_start"]) == pytest.approx(0.0)
        assert float(frame.iloc[-1]["t_end"]) == pytest.approx(length)
        assert float(frame.iloc[0]["time_abs_start"]) == pytest.approx(heights[parent])
        assert float(frame.iloc[-1]["time_abs_end"]) == pytest.approx(heights[child])


def test_seed_reproducibility(tree_data_fit):
    """Return identical maps for repeated calls with the same seed."""
    tree, _, fit = tree_data_fit
    a = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=2,
        seed=11,
    )
    b = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=2,
        seed=11,
    )
    pd.testing.assert_frame_equal(
        a.segments.reset_index(drop=True),
        b.segments.reset_index(drop=True),
    )
    pd.testing.assert_frame_equal(
        a.node_states.reset_index(drop=True),
        b.node_states.reset_index(drop=True),
    )


def test_uniformization_and_rejection_engines(tree_data_fit):
    """Support both branch-history samplers and preserve schema."""
    tree, _, fit = tree_data_fit
    uni = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=1,
        seed=22,
        engine="uniformization",
    )
    rej = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=1,
        seed=22,
        engine="rejection",
    )
    assert isinstance(uni, toytree.pcm.PCMStochasticMapResult)
    assert isinstance(rej, toytree.pcm.PCMStochasticMapResult)
    assert set(uni.segments.columns) == set(rej.segments.columns)


def test_uniformization_and_rejection_match_conditioned_moments():
    """Both branch engines sample the same endpoint-conditioned CTMC law."""
    qmatrix = np.array([[-1.0, 1.0], [1.0, -1.0]])
    uni_rng = np.random.default_rng(123)
    rej_rng = np.random.default_rng(456)
    uni_stats = []
    rej_stats = []
    for _ in range(3000):
        uni = _sample_branch_history_uniformized(
            qmatrix,
            length=1.0,
            start_state=0,
            end_state=0,
            rng=uni_rng,
            omega_buffer=0.05,
            max_terms=5000,
            tol=1e-12,
        )
        rejection = _sample_branch_history_rejection(
            qmatrix,
            length=1.0,
            start_state=0,
            end_state=0,
            rng=rej_rng,
            max_attempts=10_000,
        )
        uni_stats.append(
            (len(uni) - 1, sum(end - start for state, start, end in uni if state == 1))
        )
        rej_stats.append(
            (
                len(rejection) - 1,
                sum(end - start for state, start, end in rejection if state == 1),
            )
        )
    difference = np.abs(
        np.mean(uni_stats, axis=0) - np.mean(rej_stats, axis=0)
    )
    assert difference[0] < 0.07
    assert difference[1] < 0.025


def test_irreversible_maps_follow_q_and_carry_root_prior():
    """Joint maps preserve an explicit root and forbid reverse transitions."""
    tree = toytree.rtree.unittree(ntips=4, treeheight=2.0, seed=12)
    data = pd.Series(
        [0, 1, 1, 1],
        index=tree.get_tip_labels(),
        name="X",
    )
    rates = np.array([[0.0, 2.0], [0.0, 0.0]])
    fit = tree.pcm.fit_discrete_ctmc(
        data=data,
        nstates=2,
        model="ARD",
        fixed_rates=rates,
        state_labels=[0, 1],
        root_prior=[1.0, 0.0],
    )
    out = tree.pcm.simulate_stochastic_map(
        data=data,
        model_fit=fit,
        nreplicates=10,
        seed=19,
    )
    root_idx = tree.treenode.idx
    root_states = out.node_states.loc[out.node_states["node"] == root_idx, "state_idx"]
    assert root_states.eq(0).all()
    assert not (
        out.events["from_state_idx"].eq(1) & out.events["to_state_idx"].eq(0)
    ).any()
    for tip_idx, observed in enumerate(data.to_numpy()):
        mapped = out.node_states.loc[out.node_states["node"] == tip_idx, "state_idx"]
        assert mapped.eq(int(observed)).all()


def test_summary_tables(tree_data_fit):
    """Return result summary tables with consistent dwell and segment totals."""
    tree, _, fit = tree_data_fit
    out = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=3,
        seed=12,
    )
    total_seg = float(out.segments["duration"].sum())
    total_dwell = float(out.dwell["total_time"].sum())
    assert total_seg == pytest.approx(total_dwell, abs=1e-6)
    assert set(out.events.columns) >= {"from_state", "to_state", "time_from_parent"}
    assert set(out.edge_dwell.columns) >= {"edge_id", "state", "prop_edge_time"}
    assert set(out.edge_transitions.columns) >= {"edge_id", "count", "any_transition"}
    assert set(out.dwell_stats.columns) >= {"mean_total_time", "q975_total_time"}
    assert set(out.transition_stats.columns) >= {"mean", "prob_nonzero"}
    assert set(out.edge_transition_stats.columns) >= {"edge_id", "mean"}


def test_event_direction_from_segments():
    """Events should be reported in parent-to-child evolutionary direction."""
    segments = pd.DataFrame(
        {
            "map_id": [0, 0],
            "edge_id": [0, 0],
            "child": [0, 0],
            "parent": [1, 1],
            "state_idx": [0, 1],
            "state": ["ancestral", "derived"],
            "t_start": [0.0, 0.4],
            "t_end": [0.4, 1.0],
            "duration": [0.4, 0.6],
            "time_abs_start": [1.0, 0.6],
            "time_abs_end": [0.6, 0.0],
        }
    )
    node_states = pd.DataFrame(
        {
            "map_id": [0, 0],
            "node": [0, 1],
            "state_idx": [1, 0],
            "state": ["derived", "ancestral"],
        }
    )
    edge_table = pd.DataFrame(
        {"edge_id": [0], "child": [0], "parent": [1], "length": [1.0]}
    )
    out = toytree.pcm.PCMStochasticMapResult(
        segments=segments,
        node_states=node_states,
        edge_table=edge_table,
        state_labels=("ancestral", "derived"),
        model="ER",
        engine="uniformization",
        nreplicates=1,
    )
    event = out.events.iloc[0]
    assert event["from_state"] == "ancestral"
    assert event["to_state"] == "derived"
    assert float(event["time_from_child"]) == pytest.approx(0.6)
    assert float(event["time_from_parent"]) == pytest.approx(0.4)
    assert out.transition_probability("ancestral", "derived", edge_id=0) == 1.0
    assert out.transition_probability("derived", "ancestral", edge_id=0) == 0.0


def test_node_state_probabilities(tree_data_fit):
    """Return sampled node state frequencies that sum to one per node."""
    tree, _, fit = tree_data_fit
    out = tree.pcm.simulate_stochastic_map(
        data="X",
        model_fit=fit,
        nreplicates=4,
        seed=33,
    )
    assert out.node_states.shape[0] == tree.nnodes * 4
    probs = out.node_state_probs
    sums = probs.groupby("node")["probability"].sum()
    assert np.allclose(sums, 1.0)


def test_reject_non_discrete_state_values():
    """Reject non-discrete floating-point state values."""
    tree = toytree.rtree.unittree(ntips=5, treeheight=1.0, seed=2)
    series = pd.Series(
        np.linspace(0.1, 0.5, tree.ntips),
        index=tree.get_tip_labels(),
        name="X",
    )
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_stochastic_map(
            data=series,
            model_fit=toytree.pcm.fit_discrete_ctmc(
                tree=tree,
                data=pd.Series(
                    np.where(np.arange(tree.ntips) % 2 == 0, 0, 1),
                    index=tree.get_tip_labels(),
                ),
                nstates=2,
                model="ER",
            ),
        )


def test_invalid_max_branch_attempts(tree_data_fit):
    """Reject invalid non-positive rejection-attempt limits."""
    tree, _, fit = tree_data_fit
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_stochastic_map(
            data="X",
            model_fit=fit,
            max_branch_attempts=0,
        )


@pytest.mark.parametrize("value", [0, -1, 1.5, True])
def test_strict_positive_integer_controls(tree_data_fit, value):
    """Replicate and rejection limits reject coercive numeric inputs."""
    tree, _, fit = tree_data_fit
    with pytest.raises(ToytreeError, match="nreplicates"):
        tree.pcm.simulate_stochastic_map(data="X", model_fit=fit, nreplicates=value)
    with pytest.raises(ToytreeError, match="max_branch_attempts"):
        tree.pcm.simulate_stochastic_map(
            data="X", model_fit=fit, max_branch_attempts=value
        )


def test_seedsequence_is_reproducible(tree_data_fit):
    """Equivalent SeedSequences reproduce node states and branch histories."""
    tree, _, fit = tree_data_fit
    first = tree.pcm.simulate_stochastic_map(
        "X", fit, nreplicates=2, seed=np.random.SeedSequence(123)
    )
    second = tree.pcm.simulate_stochastic_map(
        "X", fit, nreplicates=2, seed=np.random.SeedSequence(123)
    )
    pd.testing.assert_frame_equal(first.node_states, second.node_states)
    pd.testing.assert_frame_equal(first.segments, second.segments)


def test_invalid_engine(tree_data_fit):
    """Reject unknown engine names."""
    tree, _, fit = tree_data_fit
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_stochastic_map(
            data="X",
            model_fit=fit,
            engine="bad",
        )


def test_requires_model_fit(tree_data_fit):
    """Require a pre-fitted Markov model result object."""
    tree, _, _ = tree_data_fit
    with pytest.raises(ToytreeError):
        tree.pcm.simulate_stochastic_map(data="X", model_fit=None)


@pytest.mark.parametrize("engine", ["uniformization", "rejection"])
def test_mapping_uses_canonical_qmatrix(tree_data_fit, engine):
    """Reusing the fitted generator preserves maps without a second rate field."""
    tree, data, fit = tree_data_fit
    fixed_fit = tree.pcm.fit_discrete_ctmc(
        data, nstates=fit.nstates, model=fit.model,
        state_labels=fit.state_labels, fixed_rates=fit.qmatrix,
        root_prior=fit.root_prior,
    )
    assert not hasattr(fit, "relative_rates")
    assert not hasattr(fixed_fit, "relative_rates")
    np.testing.assert_allclose(fixed_fit.qmatrix, fit.qmatrix)
    assert fixed_fit.log_likelihood == pytest.approx(fit.log_likelihood)
    expected = tree.pcm.simulate_stochastic_map(
        data=data, model_fit=fit, seed=31, engine=engine,
    )
    actual = tree.pcm.simulate_stochastic_map(
        data=data, model_fit=fixed_fit, seed=31, engine=engine,
    )
    pd.testing.assert_frame_equal(actual.segments, expected.segments)
    pd.testing.assert_frame_equal(actual.node_states, expected.node_states)

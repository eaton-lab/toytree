"""Independent density, posterior, and execution checks for joint threshold moves."""

import warnings

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad_vec
from scipy.special import ndtr
from scipy.stats import norm

import toytree
from tests.pcm.test_threshold_execution import assert_identical, fit_case
from toytree.pcm.src.threshold._threshold_model import (
    ThresholdTreeModel,
    cuts_from_log_gaps,
)
from toytree.pcm.src.threshold._threshold_sampler import (
    TruncatedNormal,
    _joint_shift,
    _scale_candidate,
    sample_chains,
)
from toytree.utils import ToytreeError


@pytest.mark.parametrize("fixed", [None, 0.0, 0.7])
def test_scale_ratio_matches_independent_edge_density_and_jacobian(fixed):
    """Check the log-coordinate determinant against explicit Normal densities."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float), 4, root_state=fixed)
    x = np.array([-0.8, 1.3, 0.4, 0.7, 0.2 if fixed is None else fixed])
    h = np.log([0.8, 0.6])
    step = 0.23
    y, j, ratio = _scale_candidate(model, x, h, step)

    def independent(values, logs):
        value = sum(
            norm.logpdf(values[n.idx], loc=values[n.up.idx], scale=np.sqrt(n.dist))
            for n in tree[:-1]
        )
        if fixed is None:
            value += norm.logpdf(values[-1], scale=2)
        return value + norm.logpdf(logs).sum()

    expected = (
        independent(y, j)
        - independent(x, h)
        + (tree.nnodes - (fixed is not None)) * step
    )
    assert ratio == pytest.approx(expected, abs=2e-13)
    original, logs, reverse = _scale_candidate(model, y, j, -step)
    np.testing.assert_allclose(original, x, atol=1e-15)
    np.testing.assert_allclose(logs, h, atol=1e-15)
    assert reverse == pytest.approx(-ratio, abs=2e-13)
    if fixed is not None:
        assert y[-1] == fixed


def test_scale_rejects_fixed_cut_support_and_overflow():
    """Reject proposals outside fixed intervals or representable coordinates."""
    tree = toytree.tree("(a:1,b:1);")
    model = ThresholdTreeModel(tree, pd.Series([1, 2]), 3, thresholds=[0, 1])
    _, _, ratio = _scale_candidate(model, np.array([0.8, 2.0, 0.5]), np.array([]), 1.0)
    assert ratio == -np.inf
    _, _, ratio = _scale_candidate(
        model, np.array([0.8, 2.0, 0.5]), np.array([]), 10000.0
    )
    assert ratio == -np.inf


def test_joint_shift_acceptance_contains_log_gap_jacobian():
    """Controlled uniforms distinguish the correct ratio from a missing Jacobian."""
    tree = toytree.tree("(a:1,b:1);")
    model = ThresholdTreeModel(tree, pd.Series([1, 2]), 3)
    values = np.array([0.5, 2.0, 0.2])
    logs = np.array([0.0])
    cuts = np.array([0.0, 1.0])

    # gap 1 -> 2: log ratio = -.5*log(2)^2 - log(2), acceptance ~.393.
    class Controlled:
        shift_proposals = shift_accepts = 0

        def __init__(self, uniform):
            self.rng = self
            self.uniform = uniform

        def sample(self, *args):
            return 1.0

        def random(self, size):
            return np.full(size, self.uniform)

    rejected = _joint_shift(model, values, logs, cuts, Controlled(0.5))
    np.testing.assert_array_equal(rejected, cuts)
    np.testing.assert_array_equal(values, [0.5, 2.0, 0.2])
    accepted = _joint_shift(model, values, logs, cuts, Controlled(0.3))
    np.testing.assert_allclose(accepted, [0, 2])
    np.testing.assert_allclose(values, [1.5, 3.0, 1.2])


def test_shift_proposal_obeys_detailed_balance_on_translation_orbit():
    """Use an independently normalized root proposal and joint density in gap units."""
    from scipy.stats import truncnorm

    tree = toytree.tree("(a:1,b:1);")
    model = ThresholdTreeModel(tree, pd.Series([0, 1]), 3)
    x = np.array([-0.8, 0.4, 0.1])
    h = np.array([np.log(0.9)])
    y = x + 0.2
    j = np.array([np.log(1.1)])

    def proposal(start, gap, endroot):
        lower = max(-gap, -start[1])
        upper = -start[0]
        return truncnorm.logpdf(
            endroot, (start[-1] + lower) / 2, (start[-1] + upper) / 2, scale=2
        )

    forward = proposal(x, 0.9, y[-1])
    backward = proposal(y, 1.1, x[-1])
    ratio = (
        model.joint_log_density(y, j)
        - model.joint_log_density(x, h)
        + backward
        - forward
        - (j[0] - h[0])
    )
    expected = norm.logpdf(j[0]) - norm.logpdf(h[0]) - (j[0] - h[0])
    assert ratio == pytest.approx(expected, abs=1e-14)


def test_joint_free_root_and_gap_posterior_matches_two_dimensional_quadrature():
    """Check the free root and cut against independent integrated tip events."""
    durations = np.array([0.3, 0.7, 1.2])

    # Observed states are (0, 1, 2); prior root N(0,1), log-gap N(0,.6^2).
    def outer(h):
        gap = np.exp(h)

        def inner(root):
            z0 = -root / np.sqrt(durations)
            z1 = (gap - root) / np.sqrt(durations)
            likelihood = ndtr(z0[0]) * (ndtr(z1[1]) - ndtr(z0[1])) * ndtr(-z1[2])
            return (
                norm.pdf(root)
                * norm.pdf(h, scale=0.6)
                * likelihood
                * np.array([1, root, h, gap])
            )

        return quad_vec(inner, -8, 8, epsabs=2e-10)[0]

    mass = quad_vec(outer, -5, 5, epsabs=2e-9)[0]
    truth = mass[1:] / mass[0]
    tree = toytree.tree("(a:.3,b:.7,c:1.2);")
    fit = tree.pcm.fit_discrete_threshold_mcmc(
        pd.Series([0, 1, 2]),
        3,
        priors={"root_sd": 1.0, "log_gap_sd": 0.6},
        sampler="blocked",
        nchains=4,
        nsteps=5000,
        burnin=1000,
        seed=182,
    )
    assert fit.complete
    for name, target in zip(["root_liability", "log_gap[0]", "threshold[1]"], truth):
        row = fit.summary.loc[name]
        assert row.rhat < 1.03
        assert abs(row["mean"] - target) < 6 * row.mcse_mean + 2e-6
    assert (fit.chain_diagnostics.shift_accepts > 0).all()


@pytest.mark.parametrize(
    "fixed,cuts", [(None, None), (0.0, None), (0.7, None), (None, [0.0, 0.8])]
)
def test_blocked_support_for_missing_internal_zero_edges_and_fixed_inputs(fixed, cuts):
    """Preserve all hard constraints under the added joint moves."""
    tree = toytree.tree("((a:0,b:.3):.7,c:1);")
    model = ThresholdTreeModel(
        tree, pd.Series([1, 2], index=["a", "c"]), 3, root_state=fixed, thresholds=cuts
    )
    result = sample_chains(
        model, sampler="blocked", nsteps=150, burnin=50, nchains=2, seed=3
    )
    assert all(row["error"] is None for row in result["chain_diagnostics"])
    for values, thresholds in zip(
        result["group_liability_draws"].reshape(-1, model.ngroups),
        result["threshold_draws"].reshape(-1, 2),
    ):
        lo, hi = model.intervals(thresholds)
        assert np.all((values >= lo) & (values < hi))
        if fixed is not None:
            assert values[model.root] == fixed


def test_blocked_parallel_checkpoint_replay_and_sampler_mismatch(tmp_path):
    """Resume the same joint sampler exactly and reject an algorithm change."""
    expected = fit_case(sampler="blocked")
    first = fit_case(
        sampler="blocked", storage_path=tmp_path, nsteps=83, checkpoint_interval=7
    )
    assert first.complete
    with pytest.raises(ToytreeError, match="differs"):
        fit_case(storage_path=tmp_path, seed=None, resume=True)
    actual = fit_case(
        sampler="blocked", storage_path=tmp_path, seed=None, resume=True, njobs=2
    )
    assert_identical(expected, actual)
    assert actual.execution_provenance["sampler"] == "threshold-blocked-v1"
    assert actual.sampler_settings["sampler"] == "blocked"


@pytest.mark.parametrize("value", [None, True, 1, [], "unknown"])
def test_invalid_sampler_is_rejected(value):
    """Reject invalid sampler choices before executing any chains."""
    with pytest.raises(ToytreeError, match="sampler must"):
        fit_case(sampler=value)


def test_blocked_reconstruction_can_fit_directly():
    """Forward the joint sampler option through the reconstruction wrapper."""
    tree = toytree.tree("(a:.3,b:.7,c:1.2);")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        result = tree.pcm.infer_ancestral_states_discrete_threshold(
            pd.Series([0, 1, 2]),
            3,
            sampler="blocked",
            nchains=2,
            nsteps=80,
            burnin=20,
            seed=33,
        )
    assert result["model_fit"].sampler_settings["sampler"] == "blocked"


def test_one_joint_step_preserves_independently_generated_prior():
    """Check joint stationary moments across independent draws, including two gaps."""
    from toytree.pcm.src.threshold._threshold_sampler import _joint_moves

    tree = toytree.tree("(a:.3,b:.7);")
    model = ThresholdTreeModel(tree, pd.Series(dtype=float), 4)
    rng = np.random.default_rng(20891)
    sampler = TruncatedNormal(rng)
    draws = []
    for _ in range(6000):
        # Generate the exact unconditioned joint prior without the production
        # initialization or simulation path, then apply only the proposed moves.
        root = rng.normal(scale=2)
        values = np.array(
            [
                root + rng.normal(scale=np.sqrt(0.3)),
                root + rng.normal(scale=np.sqrt(0.7)),
                root,
            ]
        )
        logs = rng.normal(size=2)
        _joint_moves(model, values, logs, cuts_from_log_gaps(logs), sampler)
        draws.append([*values, *logs])
    draws = np.asarray(draws)
    covariance = np.zeros((5, 5))
    covariance[:3, :3] = 4
    covariance[0, 0] += 0.3
    covariance[1, 1] += 0.7
    covariance[3, 3] = covariance[4, 4] = 1
    variance = np.diag(covariance)
    assert np.all(np.abs(draws.mean(axis=0)) < 6 * np.sqrt(variance / len(draws)))
    mcse = np.sqrt(
        (variance[:, None] * variance[None, :] + covariance**2) / (len(draws) - 1)
    )
    assert np.all(np.abs(np.cov(draws, rowvar=False) - covariance) < 6 * mcse)


def test_blocked_checkpoint_rejects_corrupted_move_counters(tmp_path):
    """Counters are part of durable chain state and cannot silently reset."""
    import json

    fit_case(sampler="blocked", storage_path=tmp_path)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    path = tmp_path / manifest["generation"] / "chain-0.npz"
    with np.load(path, allow_pickle=False) as archive:
        arrays = {key: archive[key].copy() for key in archive.files}
    metadata = json.loads(str(arrays["metadata"]))
    metadata["scale_accepts"] = metadata["scale_proposals"] + 1
    arrays["metadata"] = np.asarray(json.dumps(metadata))
    np.savez(path, **arrays)
    with pytest.raises(ToytreeError, match="Invalid blocked move counters"):
        fit_case(sampler="blocked", storage_path=tmp_path, resume=True, seed=None)

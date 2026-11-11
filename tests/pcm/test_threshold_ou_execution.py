"""OU public API, paired parameters, exact continuation and reconstruction reuse."""

import json
import warnings

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.utils import ToytreeError


def case():
    """Return a small non-ultrametric tree and three ordered tip observations."""
    tree = toytree.tree("((a:.4,b:.5)i:.2,c:1)r;")
    data = pd.Series({"a": 0, "b": 1, "c": 2})
    return tree, data


def fit(tree, data, **kwargs):
    """Fit the shared short-run OU case with explicit reproducible controls."""
    settings = dict(model="OU", nchains=2, nsteps=160, burnin=40, seed=371)
    settings.update(kwargs)
    return tree.pcm.fit_discrete_threshold_mcmc(data, 3, **settings)


@pytest.mark.parametrize(
    "settings",
    [
        {},
        dict(alpha=0.8, optimum=0.3),
        dict(root_model="prior"),
        dict(root_state=0.2),
        dict(regime=pd.Series([2, 3, 3, 2, 2]), optimum={2: None, 3: -0.2}),
    ],
)
@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_serial_resume_exact_and_parameter_metadata(tmp_path, settings, sampler):
    """Check serial resume exact and parameter metadata."""
    tree, data = case()
    settings = dict(settings, sampler=sampler)
    whole = fit(tree, data, **settings)
    short = fit(tree, data, nsteps=100, storage_path=tmp_path, **settings)
    extended = fit(
        tree, data, storage_path=tmp_path, resume=True, seed=None, **settings
    )
    for name in ["group_liability_draws", "threshold_draws", "process_draws"]:
        np.testing.assert_array_equal(getattr(whole, name), getattr(extended, name))
    np.testing.assert_array_equal(short.process_draws, whole.process_draws[:, :60])
    assert whole.complete and extended.complete
    assert "model='threshold-OU'" in repr(whole)
    assert whole.alpha_draws.shape == (2, 120)
    assert whole.optimum_draws.shape == (2, 120, len(whole.regime_labels))
    assert whole.prior_version == "threshold-ou-v1"
    if whole.root_model == "optimum":
        root_regime = whole.regime_codes[-1]
        np.testing.assert_array_equal(
            whole.root_draws, whole.optimum_draws[:, :, root_regime]
        )
    if settings.get("alpha"):
        assert whole.parameter_summary.loc["alpha", "status"] == "fixed"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        output = tree.pcm.infer_ancestral_states_discrete_threshold(
            data, 3, model_fit=extended
        )
    assert output["model_fit"] is extended
    assert output["data"].attrs["feature_metadata"]["X_anc_posterior"][
        "state_labels"
    ] == (0, 1, 2)
    np.testing.assert_allclose(
        np.array(output["data"].X_anc_posterior.tolist()).sum(1), 1, atol=1e-12
    )


@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_parallel_exact_and_no_cross_chain_mutation(tmp_path, sampler):
    """Check parallel exact and no cross chain mutation."""
    tree, data = case()
    serial = fit(tree, data, sampler=sampler)
    parallel = fit(tree, data, njobs=2, storage_path=tmp_path, sampler=sampler)
    np.testing.assert_array_equal(serial.process_draws, parallel.process_draws)
    np.testing.assert_array_equal(
        serial.group_liability_draws, parallel.group_liability_draws
    )
    np.testing.assert_array_equal(serial.threshold_draws, parallel.threshold_draws)


@pytest.mark.parametrize(
    "kwargs",
    [
        dict(model="OU", alpha=0),
        dict(model="OU", alpha=True),
        dict(model="OU", optimum=np.inf),
        dict(model="OU", root_model="stationary"),
        dict(model="OU", root_state=0.1, root_model="prior"),
        dict(model="BM", alpha=0.1),
        dict(model="BM", root_model="optimum"),
        dict(model="OU", priors={"log_alpha_sd": 0}),
        dict(model="OU", priors={"optimum_sd": False}),
        dict(model="OU", priors={"bogus": 1}),
        dict(model="OU", regime=pd.Series([0, 1, 1, 0], index=[0, 1, 2, 3])),
    ],
)
def test_model_inputs_fail_explicitly(kwargs):
    """Check model inputs fail explicitly."""
    tree, data = case()
    with pytest.raises(ToytreeError):
        fit(tree, data, **kwargs)


def test_reuse_detects_regime_and_configuration_changes():
    """Check reuse detects regime and configuration changes."""
    tree, data = case()
    regimes = pd.Series([2, 3, 3, 2, 2])
    result = fit(tree, data, regime=regimes)
    bad = regimes.copy()
    bad.iloc[0] = 3
    for settings in [
        dict(regime=bad),
        dict(alpha=0.8),
        dict(optimum={2: 0, 3: 1}),
        dict(root_model="prior"),
        dict(priors={"optimum_sd": 1}),
    ]:
        with pytest.raises(ToytreeError, match="conflict|differ"):
            tree.pcm.infer_ancestral_states_discrete_threshold(
                data, 3, model_fit=result, **settings
            )
    # Mutating the original Series does not change the saved scientific model.
    regimes.iloc[:] = 7
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        inferred = tree.pcm.infer_ancestral_states_discrete_threshold(
            data, 3, model_fit=result
        )
    assert inferred["model_fit"] is result


def test_process_draw_checksum_is_verified(tmp_path):
    """Check process draw checksum is verified."""
    tree, data = case()
    fit(tree, data, storage_path=tmp_path)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    array = np.load(tmp_path / manifest["generation"] / "process.npy", mmap_mode="r+")
    array[0, 0, 0] += 0.1
    array.flush()
    with pytest.raises(ToytreeError, match="checksum"):
        fit(tree, data, storage_path=tmp_path, resume=True, seed=None, nsteps=200)


def test_bounded_probability_history_includes_process_checks(tmp_path):
    """Check bounded probability history includes process checks."""
    tree, data = case()
    with pytest.warns(UserWarning, match="max_steps_reached"):
        result = fit(
            tree,
            data,
            nsteps=100,
            max_steps=160,
            extension_steps=60,
            max_probability_mcse=0.02,
            storage_path=tmp_path,
        )
    assert result.complete
    assert result.run_history.nsteps.tolist() == [100, 160]
    assert "alpha" in result.diagnostics.index
    assert result.probability_diagnostics is not None


@pytest.mark.parametrize("failure_step", [12, 58])
@pytest.mark.parametrize("sampler", ["gibbs", "blocked"])
def test_ou_interruption_replays_parameters_and_tuning(
    tmp_path, monkeypatch, failure_step, sampler
):
    """Warmup and retained-sample failures resume all process and latent state."""
    from toytree.pcm.src.threshold import _threshold_ou_sampler as kernel

    tree, data = case()
    original = kernel._sweep
    calls = 0

    def fail(*args, **kwargs):
        nonlocal calls
        calls += 1
        if calls == failure_step:
            args[0].optima[:] = 12345
            args[1][:] = 12345
            raise ToytreeError("interrupted OU update")
        return original(*args, **kwargs)

    monkeypatch.setattr(kernel, "_sweep", fail)
    partial = fit(
        tree, data, storage_path=tmp_path, checkpoint_interval=10, sampler=sampler
    )
    assert not partial.complete
    monkeypatch.setattr(kernel, "_sweep", original)
    resumed = fit(
        tree, data, storage_path=tmp_path, resume=True, seed=None, sampler=sampler
    )
    whole = fit(tree, data, sampler=sampler)
    for name in ["group_liability_draws", "threshold_draws", "process_draws"]:
        np.testing.assert_array_equal(getattr(resumed, name), getattr(whole, name))
    pd.testing.assert_frame_equal(resumed.chain_diagnostics, whole.chain_diagnostics)


@pytest.mark.parametrize("nstates", [2, 3])
def test_centered_missing_tip_has_exact_half_probability(nstates):
    """Unknown attraction changes spread but not a zero-centered binary probability."""
    tree = toytree.tree("(a:.3,b:.6,missing:1);")
    data = pd.Series({"a": 0, "b": nstates - 1})
    fitted = tree.pcm.fit_discrete_threshold_mcmc(
        data,
        nstates,
        model="OU",
        optimum=0.0,
        root_state=0.0,
        nchains=2,
        nsteps=160,
        burnin=40,
        seed=531,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        asr = tree.pcm.infer_ancestral_states_discrete_threshold(
            data, nstates, model_fit=fitted
        )
    diagnostic = asr["probability_diagnostics"].loc[(2, 0)]
    assert diagnostic["mean"] == 0.5
    assert diagnostic.fixed
    assert diagnostic.mcse_mean == 0.0
    if nstates == 2:
        assert asr["probability_diagnostics"].loc[(2, 1)].fixed
    else:
        assert not asr["probability_diagnostics"].loc[(2, 1)].fixed


def test_fixed_means_skip_joint_moves_without_consuming_randomness():
    """A blocked call with no free mean parameters is exactly the Gibbs kernel."""
    tree, data = case()
    settings = dict(alpha=0.8, optimum=0.3, root_state=-0.1)
    gibbs = fit(tree, data, **settings)
    blocked = fit(tree, data, sampler="blocked", **settings)
    for name in ("group_liability_draws", "threshold_draws", "process_draws"):
        np.testing.assert_array_equal(getattr(gibbs, name), getattr(blocked, name))
    for name in ("optimum_joint_updates", "root_joint_updates", "shared_joint_updates"):
        assert blocked.chain_diagnostics[name].eq(0).all()
    assert blocked.execution_provenance["sampler"] == "threshold-ou-blocked-v2"


@pytest.mark.parametrize("damage", ["counter", "sampler"])
def test_joint_checkpoint_rejects_changed_kernel_or_counters(tmp_path, damage):
    """Replay requires the same transition kernel and consistent update counts."""
    tree, data = case()
    fit(tree, data, storage_path=tmp_path, sampler="blocked")
    sampler = "gibbs" if damage == "sampler" else "blocked"
    if damage == "counter":
        manifest = json.loads((tmp_path / "manifest.json").read_text())
        path = tmp_path / manifest["generation"] / "chain-0.npz"
        with np.load(path) as archive:
            items = {key: archive[key].copy() for key in archive.files}
        metadata = json.loads(str(items["metadata"]))
        metadata["optimum_joint_updates"] -= 1
        items["metadata"] = np.asarray(json.dumps(metadata))
        np.savez(path, **items)
    with pytest.raises(ToytreeError, match="checkpoint|provenance|environment"):
        fit(tree, data, storage_path=tmp_path, resume=True, seed=None, sampler=sampler)

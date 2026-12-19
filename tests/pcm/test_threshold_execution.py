"""Parallel, durable, and resumed threshold sampling must preserve every draw."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import toytree
from toytree.pcm.src.threshold import _threshold_sampler as kernel
from toytree.pcm.src.threshold._threshold_execution import _writer_lock, provenance
from toytree.utils import ToytreeError


def fit_case(**kwargs):
    """Use a small ordered case with missing data and nonuniform branch times."""
    tree = toytree.tree("((a:.3,b:.7):.4,c:1.2);")
    controls = dict(nchains=2, nsteps=110, burnin=21, thin=3, seed=17)
    controls.update(kwargs)
    nstates = controls.pop("nstates", 3)
    return tree.pcm.fit_discrete_threshold_mcmc(
        pd.Series([0, nstates - 1, None], index=["a", "b", "c"]), nstates, **controls
    )


def assert_identical(left, right):
    """Compare draws, diagnostics, counters and ordering, excluding execution config."""
    np.testing.assert_array_equal(
        left.group_liability_draws, right.group_liability_draws
    )
    np.testing.assert_array_equal(left.threshold_draws, right.threshold_draws)
    np.testing.assert_array_equal(left.sample_steps, right.sample_steps)
    pd.testing.assert_frame_equal(left.chain_diagnostics, right.chain_diagnostics)
    pd.testing.assert_frame_equal(left.summary, right.summary)
    assert left.chain_seeds == right.chain_seeds
    assert (left.complete, left.converged) == (right.complete, right.converged)


@pytest.mark.parametrize("nstates", [2, 3])
def test_default_matches_pre_refactor_draws(nstates):
    """Frozen draws predate the runner/storage refactor, protecting RNG order."""
    path = (
        Path(__file__).parents[2]
        / "validation/pcm_inference/fixtures/threshold_gibbs_v1.npz"
    )
    reference = json.loads(path.with_suffix(".json").read_text())
    versions = ("python", "numpy", "scipy")
    message = (
        "Exact frozen-draw replay uses the recorded numerical environment. "
        f"Reference: { {key: reference[key] for key in versions} }; "
        f"current: { {key: provenance()[key] for key in versions} }. "
        "See validation/pcm_inference/README-threshold.md."
    )
    if any(provenance()[key] != reference[key] for key in versions):
        if os.environ.get("TOYTREE_REQUIRE_FROZEN_REPLAY") == "1":
            pytest.fail(message)
        pytest.skip(message)
    with np.load(path, allow_pickle=False) as expected:
        fit = fit_case(nstates=nstates)
        np.testing.assert_array_equal(
            fit.group_liability_draws,
            expected[f"liabilities{nstates}"],
            err_msg=message,
        )
        np.testing.assert_array_equal(
            fit.threshold_draws,
            expected[f"cuts{nstates}"],
            err_msg=message,
        )


@pytest.mark.parametrize("njobs", [1, 2, 8])
def test_persistent_and_parallel_match_memory(tmp_path, njobs):
    """Scheduling and storage do not affect chain identity or numerical results."""
    expected = fit_case()
    actual = fit_case(njobs=njobs, storage_path=tmp_path, checkpoint_interval=17)
    assert_identical(actual, expected)
    assert isinstance(actual.group_liability_draws, np.memmap)
    assert not actual.group_liability_draws.flags.writeable
    assert actual.storage_path == str(tmp_path)
    assert actual.execution_provenance["sampler"] == "threshold-gibbs-v1"
    np.testing.assert_array_equal(
        actual.get_liability_draws([4, 0, 4]), expected.liability_draws[:, :, [4, 0, 4]]
    )
    assert actual.get_liability_draws([]).shape[-1] == 0


def test_parallel_memory_returns_ordinary_arrays():
    """Temporary shared storage leaves a self-contained result after cleanup."""
    result = fit_case(njobs=2)
    assert_identical(result, fit_case())
    assert type(result.group_liability_draws) is np.ndarray
    assert result.storage_path is None


def test_extension_preserves_old_result_and_rng(tmp_path):
    """An extended run equals one long run and keeps old mapped views immutable."""
    original = fit_case(storage_path=tmp_path, nsteps=83, checkpoint_interval=7)
    before = original.group_liability_draws.copy()
    result = fit_case(storage_path=tmp_path, resume=True, seed=None, njobs=2)
    assert_identical(result, fit_case())
    np.testing.assert_array_equal(original.group_liability_draws, before)
    assert original.group_liability_draws.shape[1] == 21


@pytest.mark.parametrize("failure_step", [12, 38, 77])
def test_resume_replays_uncommitted_tail(tmp_path, monkeypatch, failure_step):
    """Both warmup and saved-draw interruptions restart from the committed state."""
    original = kernel._sweep
    calls = 0

    def fail(*args):
        nonlocal calls
        calls += 1
        if calls == failure_step:
            # Mimic a failed update that has already mutated its working state.
            args[1][:] = 12345
            raise ToytreeError("interrupted update")
        return original(*args)

    monkeypatch.setattr(kernel, "_sweep", fail)
    partial = fit_case(storage_path=tmp_path, checkpoint_interval=10)
    assert not partial.complete
    assert partial.summary["mean"].isna().all()
    monkeypatch.setattr(kernel, "_sweep", original)
    resumed = fit_case(storage_path=tmp_path, resume=True, seed=None)
    assert_identical(resumed, fit_case())


def test_completed_resume_does_not_sample(tmp_path, monkeypatch):
    """Reading a completed target regenerates summaries without another sweep."""
    expected = fit_case(storage_path=tmp_path)
    monkeypatch.setattr(kernel, "_sweep", lambda *a: pytest.fail("resampled"))
    actual = fit_case(storage_path=tmp_path, resume=True, seed=None)
    assert_identical(actual, expected)


@pytest.mark.parametrize(
    "change",
    [
        dict(burnin=20),
        dict(thin=2),
        dict(nchains=3),
        dict(priors={"root_sd": 3}),
        dict(nsteps=100),
    ],
)
def test_resume_rejects_changed_contract(tmp_path, change):
    """Only execution controls and an increased total target may change."""
    fit_case(storage_path=tmp_path)
    with pytest.raises(ToytreeError, match="Cannot resume"):
        fit_case(storage_path=tmp_path, resume=True, seed=None, **change)


def test_checkpoint_corruption_and_writer_lock(tmp_path):
    """Detect changed draws and refuse a second writer without overwriting data."""
    fit_case(storage_path=tmp_path)
    with _writer_lock(tmp_path), pytest.raises(ToytreeError, match="active writer"):
        fit_case(storage_path=tmp_path, resume=True, seed=None)
    manifest = json.loads((tmp_path / "manifest.json").read_text())
    array = np.load(
        tmp_path / manifest["generation"] / "liabilities.npy", mmap_mode="r+"
    )
    array[0, 0, 0] += 1
    array.flush()
    with pytest.raises(ToytreeError, match="checksum"):
        fit_case(storage_path=tmp_path, resume=True, seed=None)


def test_existing_directory_is_not_overwritten(tmp_path):
    """Persistent runs must not overwrite unrelated files or previous runs."""
    (tmp_path / "user-data.txt").write_text("keep")
    with pytest.raises(ToytreeError, match="empty"):
        fit_case(storage_path=tmp_path)
    assert (tmp_path / "user-data.txt").read_text() == "keep"


@pytest.mark.parametrize(
    "options",
    [
        dict(njobs=0),
        dict(njobs=True),
        dict(checkpoint_interval=0),
        dict(resume=True),
        dict(storage_path=9),
        dict(resume=1),
    ],
)
def test_invalid_execution_options(options):
    """Execution errors are explicit, including booleans passed as integers."""
    with pytest.raises((ToytreeError, ValueError)):
        fit_case(**options)


@pytest.mark.parametrize("nodes", [[-1], [5], [True], [True, 1], [1.0], [[1]], "a"])
def test_invalid_draw_selection(nodes):
    """Node selection uses explicit valid integer node indices."""
    with pytest.raises(ToytreeError, match="nodes"):
        fit_case().get_liability_draws(nodes)


def test_ancestral_wrapper_execution_controls(tmp_path):
    """Reconstruction can run persistent chains and reuse their result."""
    tree = toytree.tree("(a:.3,b:.7);")
    data = pd.Series([0, 1], index=["a", "b"])
    with pytest.warns(UserWarning, match="mixing"):
        result = tree.pcm.infer_ancestral_states_discrete_threshold(
            data, 2, nchains=2, nsteps=40, burnin=0, seed=5, storage_path=tmp_path
        )
    with pytest.warns(UserWarning, match="mixing"):
        repeated = tree.pcm.infer_ancestral_states_discrete_threshold(
            data, 2, model_fit=result["model_fit"]
        )
    pd.testing.assert_frame_equal(result["data"], repeated["data"])


def _crash_after_checkpoint(*args):
    """Exit a real spawned worker after committing earlier draws."""
    import os

    from toytree.pcm.src.threshold import _threshold_execution as execution

    if args[1] == 0:
        original = kernel._sweep
        calls = 0

        def crash(*sweep_args):
            nonlocal calls
            calls += 1
            if calls == 35:
                os._exit(17)
            return original(*sweep_args)

        kernel._sweep = crash
    return execution._run_chain(*args)


def test_abrupt_spawned_worker_death_is_resumable(tmp_path, monkeypatch):
    """Process failure preserves committed prefixes rather than inventing success."""
    from toytree.pcm.src.threshold import _threshold_execution as execution

    original = execution._run_chain
    monkeypatch.setattr(execution, "_run_chain", _crash_after_checkpoint)
    partial = fit_case(storage_path=tmp_path, njobs=2, checkpoint_interval=10)
    assert not partial.complete
    assert partial.chain_diagnostics.error.notna().any()
    monkeypatch.setattr(execution, "_run_chain", original)
    assert_identical(
        fit_case(storage_path=tmp_path, resume=True, seed=None), fit_case()
    )


def test_orphan_worker_lock_prevents_resume(tmp_path):
    """Workers retain their own OS locks if a coordinating process disappears."""
    fit_case(storage_path=tmp_path)
    generation = json.loads((tmp_path / "manifest.json").read_text())["generation"]
    with _writer_lock(tmp_path / generation, "chain-0.lock"):
        with pytest.raises(ToytreeError, match="active writer"):
            fit_case(storage_path=tmp_path, resume=True, seed=None)


@pytest.mark.parametrize("damage", ["checkpoint", "shape", "environment"])
def test_rejects_damaged_or_incompatible_storage(tmp_path, damage):
    """A malformed store cannot silently start a statistically different run."""
    fit_case(storage_path=tmp_path)
    path = tmp_path / "manifest.json"
    manifest = json.loads(path.read_text())
    directory = tmp_path / manifest["generation"]
    if damage == "checkpoint":
        (directory / "chain-0.npz").write_bytes(b"broken")
    elif damage == "shape":
        np.save(directory / "liabilities.npy", np.zeros((1, 2, 3)))
    else:
        manifest["environment"]["sampler"] = "different-sampler"
        path.write_text(json.dumps(manifest))
    with pytest.raises(ToytreeError, match="Cannot resume"):
        fit_case(storage_path=tmp_path, resume=True, seed=None)


def test_keyboard_interrupt_releases_workers_and_store(tmp_path, monkeypatch):
    """An interrupted coordinator stops workers and leaves replayable checkpoints."""
    from toytree.pcm.src.threshold import _threshold_execution as execution

    original = execution.as_completed

    def interrupted(_):
        raise KeyboardInterrupt

    monkeypatch.setattr(execution, "as_completed", interrupted)
    with pytest.raises(KeyboardInterrupt):
        fit_case(storage_path=tmp_path, njobs=2, checkpoint_interval=10)
    monkeypatch.setattr(execution, "as_completed", original)
    assert_identical(
        fit_case(storage_path=tmp_path, resume=True, seed=None), fit_case()
    )


def test_mapped_selection_releases_pages_between_row_blocks(tmp_path, monkeypatch):
    """Protect bounded page residency when selecting widely spaced columns."""
    from toytree.pcm.src.threshold import _threshold_execution as execution

    mapped = np.lib.format.open_memmap(
        tmp_path / "draws.npy", mode="w+", dtype=float, shape=(2, 600, 3000)
    )
    for row in range(600):
        mapped[:, row, :] = row + np.arange(3000) / 1000
    mapped.flush()
    original = execution._release_pages
    calls = []

    def release(array):
        calls.append(array.shape)
        original(array)

    monkeypatch.setattr(execution, "_release_pages", release)
    selected = execution.read_draw_columns(mapped, [2999, 0, 2999])
    expected = np.broadcast_to(
        np.arange(600)[None, :, None] + np.array([2.999, 0, 2.999]), (2, 600, 3)
    )
    np.testing.assert_array_equal(selected, expected)
    assert len(calls) >= 6

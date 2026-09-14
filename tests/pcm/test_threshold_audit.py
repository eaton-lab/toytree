"""Independent posterior archive audit catches evidence and summary changes."""

import copy

import numpy as np
import pytest

import toytree
from validation.pcm_inference.analysis.audit_threshold import audit_record
from validation.pcm_inference.threshold_validation import threshold_task


@pytest.fixture
def record(tmp_path):
    """Cache a short complete two-chain posterior for checking the audit itself."""
    tree = toytree.tree("((a:.3,b:.8):.4,c:1.2);")
    task = dict(
        path=str(tmp_path / "fit.json"),
        threshold_sampling=dict(nchains=2, nsteps=30, burnin=0, thin=1),
    )
    return threshold_task(tree, 1.0, "ordered_sbc", np.random.default_rng(44), 72, task)


def test_archive_audit_reproduces_summary_and_coarse_ranks(record):
    """Independent interval masks and quantiles agree without importing the fitter."""
    result = audit_record(record)
    assert result["n_posterior_fits"] == 1
    assert result["n_ancestral_nodes"] == 2
    assert result["n_scalar_liability_draws"] == 300
    assert result["max_mean_difference"] < 1e-12
    assert result["max_probability_difference"] == 0
    assert result["max_interval_difference"] == 0


def test_audit_rejects_changed_archive_checksum(record):
    """A task must point to the exact numerical draws that were originally scored."""
    corrupted = copy.deepcopy(record)
    corrupted["draw_archive"]["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="checksum"):
        audit_record(corrupted)


def test_audit_rejects_changed_posterior_summary(record):
    """A plausible but incorrect reported ancestral mean fails independent review."""
    corrupted = copy.deepcopy(record)
    corrupted["posterior"]["ancestral"][0]["mean"] += 0.1
    with pytest.raises(ValueError, match="Saved summary differs"):
        audit_record(corrupted)


def test_audit_rejects_changed_observation_interval(record):
    """Even with an updated checksum, incompatible archived category evidence fails."""
    import hashlib
    from pathlib import Path

    path = Path(record["draw_archive"]["path"])
    with np.load(path) as data:
        arrays = {key: data[key].copy() for key in data}
    arrays["observed"][0] = (arrays["observed"][0] + 1) % 3
    np.savez_compressed(path, **arrays)
    record["draw_archive"]["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="category interval"):
        audit_record(record)

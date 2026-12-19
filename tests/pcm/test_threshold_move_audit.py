"""Archive auditing detects altered probabilities and unsupported liabilities."""

import hashlib
import json

import numpy as np
import pytest

from validation.pcm_inference.audit_threshold_moves import audit
from validation.pcm_inference.threshold_move_study import digest


@pytest.mark.parametrize(
    "corruption", [None, "support", "probability", "parameter", "checksum"]
)
def test_archive_audit_checks_draws_and_recomputes_probabilities(tmp_path, corruption):
    """Check independent predicates using a manually constructed posterior archive."""
    task = dict(
        case=dict(id="manual", labels=[0, 1, 2], observed=[0, 2, None], root_fixed=0.0),
        variant="gibbs",
    )
    task["key"] = digest(task)
    task["path"] = str(tmp_path / "record.json")
    archive = tmp_path / "record.npz"
    draws = np.tile([-1.0, 1.0, 0.0], (2, 2, 1))
    if corruption == "support":
        draws[0, 0, 0] = 0.1
    np.savez(
        archive,
        liabilities=draws,
        thresholds=np.tile([0.0, 0.5], (2, 2, 1)),
        node_groups=np.arange(3),
    )
    record = dict(
        key=task["key"],
        task=task,
        draw_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
        ancestral=[dict(node=2, probability=[0.0, 1.0, 0.0])],
        parameters={"threshold[1]": dict(mean=0.5, lower=0.5, upper=0.5)},
    )
    if corruption == "probability":
        record["ancestral"][0]["probability"] = [0.0, 0.0, 1.0]
    if corruption == "parameter":
        record["parameters"]["threshold[1]"]["mean"] = 0.6
    if corruption == "checksum":
        record["draw_sha256"] = "incorrect"
    (tmp_path / "record.json").write_text(json.dumps(record))
    if corruption:
        with pytest.raises((AssertionError, ValueError)):
            audit([task])
    else:
        result = audit([task])
        assert result["passed"]
        assert result["scalar_observation_checks"] == 8
        assert result["scalar_liabilities"] == 12
        assert result["max_probability_error"] == 0

"""Audit estimator-study archives using independent star-tree Gaussian formulas."""

import ast
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from toytree.pcm.src.traits._threshold_diagnostics import chain_diagnostics
from validation.pcm_inference.run_validation import StripDocstrings
from validation.pcm_inference.threshold_probability_study import SPEC

HERE = Path(__file__).resolve().parent


def audit(cache):
    """Recompute means and scalar MCSEs without the production probability helper."""
    count = observations = 0
    max_mean_error = max_mcse_error = 0.0
    for index in range(SPEC["replicates"]):
        path = cache / f"{index:02d}.json"
        row = json.loads(path.read_text())
        if (
            row["spec"] != SPEC
            or row["draw_sha256"]
            != hashlib.sha256(path.with_suffix(".npz").read_bytes()).hexdigest()
        ):
            raise ValueError("Changed configuration or corrupted draw archive.")
        if not row["complete"]:
            raise ValueError("Estimator reference experiment has an incomplete fit.")
        with np.load(path.with_suffix(".npz"), allow_pickle=False) as saved:
            liabilities, cuts = saved["liabilities"], saved["thresholds"]
        if not np.isfinite(liabilities).all():
            raise ValueError("Nonfinite liabilities in completed archive.")
        np.testing.assert_array_equal(cuts, np.broadcast_to(SPEC["cuts"], cuts.shape))
        categories = (liabilities[..., None] >= cuts[:, :, None, :]).sum(axis=-1)
        np.testing.assert_array_equal(
            categories[..., :3],
            np.broadcast_to(SPEC["observed"], categories[..., :3].shape),
        )
        observations += categories[..., :3].size
        # Independent precision addition for a star root given its three tips.
        durations = np.array([0.2, 0.7, 1.4])
        precision = 1 / SPEC["root_sd"] ** 2 + np.sum(1 / durations)
        mean = (
            SPEC["root_mean"] / SPEC["root_sd"] ** 2
            + np.sum(liabilities[..., :3] / durations, axis=-1)
        ) / precision
        bounds = np.array([-np.inf, *SPEC["cuts"], np.inf])
        conditional = np.diff(
            ndtr((bounds - mean[..., None]) * np.sqrt(precision)), axis=-1
        )
        for method in ("conditional", "indicator"):
            values = (
                conditional
                if method == "conditional"
                else (categories[..., -1, None] == np.arange(3)).astype(float)
            )
            expected = row["estimators"][method]
            means = values.mean(axis=(0, 1))
            errors = np.array(
                [chain_diagnostics(values[..., s])["mcse_mean"] for s in range(3)]
            )
            max_mean_error = max(
                max_mean_error, float(np.max(np.abs(means - expected["probabilities"])))
            )
            max_mcse_error = max(
                max_mcse_error, float(np.max(np.abs(errors - expected["mcse"])))
            )
            np.testing.assert_allclose(
                means, expected["probabilities"], rtol=0, atol=3e-14
            )
            np.testing.assert_allclose(errors, expected["mcse"], rtol=3e-11, atol=1e-14)
            count += 3
    syntax = ast.dump(
        StripDocstrings().visit(
            ast.parse((HERE / "threshold_probability_study.py").read_text())
        )
    )
    return dict(
        fits=SPEC["replicates"],
        checked_category_summaries=count,
        checked_observations=observations,
        max_mean_error=max_mean_error,
        max_mcse_error=max_mcse_error,
        study_ast_sha256=hashlib.sha256(syntax.encode()).hexdigest(),
    )


if __name__ == "__main__":
    result = audit(HERE / "cache-v1-threshold-probability")
    (HERE / "results-threshold-probability-audit.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(json.dumps(result, indent=2))

"""Independently check saved threshold study draws and ancestral probabilities.

This audit reads archives without fitting or using production threshold helpers.
It checks every retained observation interval, fixed root, ordered cut, and saved
ancestral category probability. Failed mixing fits remain in the audit.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from validation.pcm_inference.threshold_move_study import clean, read_records


def audit(tasks):
    """Audit all draws in bounded row blocks; return compact per-fit evidence."""
    rows = []
    for record in read_records(tasks):
        task = record["task"]
        case = task["case"]
        # Use the caller's relocated manifest paths, not the historical host path.
        entry = next(t for t in tasks if t["key"] == task["key"])
        path = Path(entry["path"]).with_suffix(".npz")
        if hashlib.sha256(path.read_bytes()).hexdigest() != record["draw_sha256"]:
            raise ValueError(f"Draw checksum mismatch: {path}")
        with np.load(path, allow_pickle=False) as archive:
            values = archive["liabilities"]
            cuts = archive["thresholds"]
            groups = archive["node_groups"]
        assert np.isfinite(values).all() and np.isfinite(cuts).all()
        assert np.all(cuts[:, :, 0] == 0)
        assert np.all(np.diff(cuts, axis=2) > 0)
        if case["root_fixed"] is not None:
            assert np.all(values[:, :, groups[-1]] == case["root_fixed"])
        # Reconstruct parameter coordinates without production summary helpers.
        # This also checks the interval endpoints used by the recovery scorer.
        quantities = {"root_liability": values[:, :, groups[-1]]}
        for index in range(cuts.shape[-1]):
            quantities[f"threshold[{index}]"] = cuts[:, :, index]
            if index:
                quantities[f"log_gap[{index - 1}]"] = np.log(
                    cuts[:, :, index] - cuts[:, :, index - 1]
                )
        parameter_error = 0.0
        for name, summary in record.get("parameters", {}).items():
            draws = quantities[name]
            mean = float(np.mean(draws))
            endpoints = np.quantile(draws, [0.025, 0.975])
            error = abs(mean - summary["mean"])
            assert np.isclose(mean, summary["mean"], rtol=1e-12, atol=2e-13)
            np.testing.assert_allclose(
                endpoints,
                [summary["lower"], summary["upper"]],
                rtol=1e-12,
                atol=2e-13,
            )
            parameter_error = max(parameter_error, error)
        checked = 0
        maximum = 0.0
        for node, state in enumerate(case["observed"]):
            if state is None:
                continue
            liability = values[:, :, groups[node]]
            if state > 0:
                assert np.all(liability >= cuts[:, :, state - 1])
            if state < len(case["labels"]) - 1:
                assert np.all(liability < cuts[:, :, state])
            checked += liability.size
        for saved in record["ancestral"]:
            counts = np.zeros(len(case["labels"]), dtype=np.int64)
            for first in range(0, values.shape[1], 256):
                liability = values[:, first : first + 256, groups[saved["node"]]]
                local = cuts[:, first : first + 256, :]
                category = np.zeros(liability.shape, dtype=int)
                for index in range(local.shape[-1]):
                    category += liability >= local[:, :, index]
                counts += np.bincount(category.ravel(), minlength=len(counts))
            probability = counts / (values.shape[0] * values.shape[1])
            error = np.max(np.abs(probability - saved["probability"]))
            assert error < 2e-14
            maximum = max(maximum, float(error))
        rows.append(
            dict(
                key=task["key"],
                draw_sha256=record["draw_sha256"],
                id=case["id"],
                variant=task["variant"],
                scalar_observation_checks=checked,
                scalar_liabilities=values.size,
                parameters=len(record.get("parameters", {})),
                max_parameter_mean_error=parameter_error,
                ancestors=len(record["ancestral"]),
                max_probability_error=maximum,
            )
        )
    return clean(
        dict(
            passed=True,
            audit_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            numpy_version=np.__version__,
            nfits=len(rows),
            scalar_observation_checks=sum(r["scalar_observation_checks"] for r in rows),
            scalar_liabilities=sum(r["scalar_liabilities"] for r in rows),
            parameters=sum(r["parameters"] for r in rows),
            max_parameter_mean_error=max(r["max_parameter_mean_error"] for r in rows),
            ancestors=sum(r["ancestors"] for r in rows),
            max_probability_error=max(r["max_probability_error"] for r in rows),
            rows=rows,
        )
    )


def main():
    """Read a frozen manifest and save an audit without resampling."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    tasks = json.loads(args.manifest.read_text())
    for task in tasks:
        task["path"] = str(args.manifest.parent / (task["key"] + ".json"))
    result = audit(tasks)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()

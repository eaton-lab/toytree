"""Replay trial zero in each scenario on final code and verify saved results."""

import hashlib
import json
import runpy
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent


def main():
    """Audit deterministic replay without counting it as extra calibration."""
    study = runpy.run_path(str(ROOT / "study.py"))
    source = ROOT.parents[2] / "toytree/pcm/src/regression/pgls_threshold.py"
    reference = json.loads((ROOT / "results.json").read_text())["records"]
    report = {
        "model_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "records": [],
        "matched": [],
    }
    for name in study["MANIFEST"]["scenarios"]:
        record = study["trial"](name, 0)
        expected = next(
            r for r in reference if r["scenario"] == name and r["trial"] == 0
        )
        for key in ["statistic", "pvalue", "interval", "linear_lambda", "step_lambda"]:
            np.testing.assert_allclose(record[key], expected[key], rtol=0, atol=1e-10)
        for key in ["success", "partition_count", "failed_bootstraps", "one_clade"]:
            assert record[key] == expected[key], (name, key)
        report["records"].append(record)
        report["matched"].append(name)
        (ROOT / "final-source-replay.json").write_text(
            json.dumps(report, indent=2) + "\n"
        )
        print(name, "matched", flush=True)


if __name__ == "__main__":
    main()

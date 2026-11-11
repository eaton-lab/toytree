"""Measure restart-neighborhood construction in two post-study fixed replays.

These replays diagnose overhead and never replace frozen comparison outcomes.
"""

import json
import subprocess
import sys
import time
import warnings
from pathlib import Path

import study

from toytree.infer.src.search import sequence_perturb

BASE = Path(__file__).parent


def worker(config):
    """Time the production neighborhood iterator without changing its order."""
    _, alignment, mixture, starts = study.prior.data(
        config["n"], config["scenario"], config["seed"]
    )
    original = sequence_perturb.iter_nni_n
    calls = []

    def measured(*args, **kwargs):
        begin = time.perf_counter()
        count = 0
        try:
            for tree in original(*args, **kwargs):
                count += 1
                yield tree
        finally:
            calls.append(dict(seconds=time.perf_counter() - begin, trees=count))

    sequence_perturb.iter_nni_n = measured
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = study.search_run(
                starts[config["start"]], alignment, mixture, config
            )
    finally:
        sequence_perturb.iter_nni_n = original
    result["neighborhood_calls"] = calls
    result["neighborhood_seconds"] = sum(c["seconds"] for c in calls)
    result["other_seconds"] = (
        result["search_seconds"] - result["refit_seconds"]
        - result["local_seconds"] - result["neighborhood_seconds"]
    )
    return result


def main():
    """Preserve both successful and failed diagnostic replays."""
    rows = []
    for scenario, seed in (("short_internal", 73), ("unequal_gamma", 97)):
        original = json.loads(
            (BASE / f"work-100-{scenario}-{seed}-bionj-fixed-0.json").read_text()
        )
        config = original["config"]
        try:
            done = subprocess.run(
                [sys.executable, __file__, "worker", json.dumps(config)],
                capture_output=True, text=True, timeout=150, check=True,
            )
            row = json.loads(done.stdout)
            row["config"] = config
            row["matches_original"] = (
                abs(row["score"] - original["score"]) < 1e-7
                and row["topology"] == original["topology"]
                and row["proposals"] == original["proposals"]
                and row["full_refits"] == original["full_refits"]
            )
        except Exception as error:
            row = dict(config=config, error=str(error))
        rows.append(row)
        (BASE / "restart-profile.json").write_text(json.dumps(rows, indent=2))
        print(scenario, row.get("error", row.get("matches_original")), flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(worker(json.loads(sys.argv[2]))))
    else:
        main()

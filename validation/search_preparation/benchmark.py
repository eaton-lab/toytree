"""Measure combined compilation and observation reuse in fresh processes."""

import argparse
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

BASE = Path(__file__).resolve().parent


def worker(case, mode):
    """Keep search work and numerical acceptance unchanged in each comparison."""
    os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
    os.environ["TOYTREE_NNI_BACKEND"] = "numpy" if mode == "pruning" else "numba"
    from toytree.infer.src.likelihood import sequence_tree
    from validation.empirical_search.study import run

    original = sequence_tree.pruning_data
    if mode != "reuse":
        sequence_tree.pruning_data = lambda alignment, codes, labels, names: original(
            None, codes, labels, names
        )
    before = time.perf_counter()
    run(("woodmouse", "distance", "small"))
    warm_seconds = time.perf_counter() - before
    row = run(
        (
            case,
            "distance" if case == "woodmouse" else "73",
            "small" if case == "woodmouse" else "large",
        )
    )
    row.update(
        mode=mode,
        warm_seconds=warm_seconds,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    return row


def main():
    """Interleave three configurations with three repetitions and bounded workers."""
    p = argparse.ArgumentParser()
    p.add_argument("--worker", nargs=2)
    args = p.parse_args()
    if args.worker:
        print(json.dumps(worker(*args.worker)))
        return
    output = BASE / "runs"
    output.mkdir(exist_ok=True)
    for rep in range(3):
        modes = ["pruning", "combined", "reuse"]
        modes = modes[rep:] + modes[:rep]
        for case in ["woodmouse", "laurasiatherian"]:
            for mode in modes:
                target = output / f"{case}-{mode}-{rep}.json"
                if target.exists():
                    continue
                try:
                    result = subprocess.run(
                        [
                            sys.executable,
                            "-m",
                            "validation.search_preparation.benchmark",
                            "--worker",
                            case,
                            mode,
                        ],
                        text=True,
                        capture_output=True,
                        timeout=300,
                        check=True,
                    )
                    row = json.loads(result.stdout.strip().splitlines()[-1])
                except (subprocess.SubprocessError, ValueError) as exc:
                    row = {"status": "error", "error": str(exc)}
                target.write_text(json.dumps(row, indent=2) + "\n")
                print(target.name, row.get("seconds"), row.get("status"), flush=True)


if __name__ == "__main__":
    main()

"""Fresh-process, interleaved transition optimization measurements."""

import argparse
import json
import os
import resource
import subprocess
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent


def worker(case, mode):
    """Warm compilation before timing the same independently verified search."""
    os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
    os.environ["TOYTREE_NNI_BACKEND"] = "numba"
    if mode == "before":
        from toytree.infer.src.search import _sequence_nni
        from toytree.infer.src.likelihood import sequence_tree
        from toytree.infer.src.search._sequence_nni_backend import transitions
        from validation.inference_cleanup.import_snapshot import load_snapshot
        _SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

        sequence_tree._SequencePruning._transitions = _SequencePruning._transitions
        _sequence_nni.compiled_transitions = transitions
    from validation.empirical_search.study import run

    run(("woodmouse", "distance", "small"))
    row = run(
        (
            case,
            "distance" if case == "woodmouse" else "73",
            "small" if case == "woodmouse" else "large",
        )
    )
    row.update(
        mode=mode, peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    )
    return row


def main():
    """Alternate modes in fresh processes with a five-minute limit."""
    parser = argparse.ArgumentParser()
    parser.add_argument("--worker", nargs=2)
    args = parser.parse_args()
    if args.worker:
        print(json.dumps(worker(*args.worker)))
        return
    output = BASE / "runs"
    output.mkdir(exist_ok=True)
    for rep in range(3):
        for case in ["woodmouse", "laurasiatherian"]:
            for mode in ["before", "after"] if rep % 2 == 0 else ["after", "before"]:
                target = output / f"{case}-{mode}-{rep}.json"
                if target.exists():
                    continue
                result = subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "validation.inference_parity.benchmark",
                        "--worker",
                        case,
                        mode,
                    ],
                    capture_output=True,
                    text=True,
                    timeout=300,
                    check=True,
                )
                row = json.loads(result.stdout.strip().splitlines()[-1])
                target.write_text(json.dumps(row, indent=2) + "\n")
                print(target.name, row.get("seconds"), row.get("status"), flush=True)


if __name__ == "__main__":
    main()

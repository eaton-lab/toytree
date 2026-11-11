"""Finish an inactive trusted checkpoint by running its chains concurrently.

Stop its original writer first. Each worker uses the existing saved random stream;
no chain is reseeded. This is validation orchestration, not a different sampler.
"""

import argparse
import copy
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from toytree.pcm.src.regression.pgls_nonlinear_hierarchical import _run
from toytree.pcm.src.regression._nonlinear_checkpoint import load_checkpoint, save_checkpoint


def _chain(task):
    checkpoint, index, path = task
    checkpoint["chains"] = [checkpoint["chains"][index]]
    checkpoint["seconds"] = 0.0
    _run(checkpoint, path)
    return path


def finish(path, workers=4):
    """Continue disjoint saved chains, then recompute joint-chain diagnostics."""
    path = Path(path)
    original = load_checkpoint(path)
    work = path.with_suffix(".chains")
    work.mkdir(exist_ok=True)
    start = time.monotonic()
    tasks = [
        ({**original, "chains": [copy.deepcopy(record)]}, 0, work / f"chain-{i}.pkl")
        for i, record in enumerate(original["chains"])
    ]
    with ProcessPoolExecutor(workers) as pool:
        paths = list(pool.map(_chain, tasks))
    merged = copy.deepcopy(original)
    merged["chains"] = []
    prior_failures = len(original["failures"])
    for index, item in enumerate(paths):
        checkpoint = load_checkpoint(item)
        merged["chains"].extend(checkpoint["chains"])
        for record in checkpoint["failures"][prior_failures:]:
            merged["failures"].append({**record, "chain": index})
    merged["seconds"] += time.monotonic() - start
    save_checkpoint(merged, path)
    # All completed chains skip simulation; failed chains retain failure records.
    return _run(merged, path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    result = finish(args.checkpoint, args.workers)
    result.diagnostics.to_csv(
        args.checkpoint.with_suffix(".diagnostics.csv"), index=False
    )
    print("complete:", result.complete, "converged:", result.converged, flush=True)


if __name__ == "__main__":
    main()

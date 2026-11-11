"""Compare scaled and log-domain likelihood paths at identical fixed CTMC Q."""

import argparse
import time
from pathlib import Path

import numpy as np

import toytree
from toytree.pcm.src.discrete._ctmc_pruning import CTMCPruning
from validation.pcm_inference.run_validation import ROOT, provenance, write_json


def main():
    """Measure repeated fixed-Q calculations, never using timing as a test gate."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repetitions", type=int, default=200)
    parser.add_argument(
        "--output",
        type=Path,
        default=ROOT
        / "validation/pcm_inference/results-compound-pruning-benchmark.json",
    )
    args = parser.parse_args()
    if args.repetitions < 1:
        parser.error("repetitions must be positive")
    results = []
    for ntips in [24, 64, 256]:
        tree = toytree.rtree.unittree(ntips, seed=701)
        q = np.array(
            [
                [0.0, 0.5, 0.7, 0.0],
                [0.4, 0.0, 0.0, 0.7],
                [0.6, 0.0, 0.0, 0.5],
                [0.0, 0.6, 0.4, 0.0],
            ]
        )
        np.fill_diagonal(q, -q.sum(axis=1))
        prior = np.full(4, 0.25)
        evidence = np.zeros((tree.nnodes, 4))
        evidence[:ntips] = -np.inf
        evidence[np.arange(ntips), np.arange(ntips) % 4] = 0.0
        engine = CTMCPruning(tree, evidence)
        row = dict(ntips=ntips, repetitions=args.repetitions)
        values = []
        for name, fn in [
            ("scaled", engine.log_likelihood),
            ("log_domain", engine._log_likelihood_log),
        ]:
            start = time.perf_counter()
            for _ in range(args.repetitions):
                value = fn(q, prior)
            row[name + "_seconds"] = time.perf_counter() - start
            values.append(value)
        row["log_likelihood_difference"] = values[0] - values[1]
        results.append(row)
    write_json(
        args.output,
        dict(
            provenance=provenance(),
            results=results,
            scope="Local fixed-Q path timing; no recovery or R speed comparison.",
        ),
    )


if __name__ == "__main__":
    main()

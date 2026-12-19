"""Reproduce local parsimony permutation timing without a pass/fail threshold."""

import argparse
import json
import platform
import subprocess
import time
from pathlib import Path

import numpy as np

import toytree
from validation.pcm_inference.run_validation import provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = []
    # Resolve lazy imports before measuring the numerical calls.
    fit = toytree.pcm.consistency_and_retention_indices
    for ntips in (100, 500):
        for nstates in (2, 4):
            tree = toytree.rtree.unittree(ntips, seed=42)
            trait = dict(zip(tree.get_tip_labels(), np.arange(ntips) % nstates))
            start = time.perf_counter()
            result = fit(tree, trait, npermutations=10000, rng=12)
            rows.append(
                dict(
                    ntips=ntips,
                    nstates=nstates,
                    npermutations=10000,
                    seconds=time.perf_counter() - start,
                    observed_score=float(
                        result.loc["fitch_parsimony_score", "observed"]
                    ),
                )
            )
    report = dict(
        git_commit=subprocess.check_output(
            ["git", "rev-parse", "HEAD"], text=True
        ).strip(),
        provenance=provenance(),
        platform=platform.platform(),
        design=(
            "unittree seed=42; cyclic tip states; "
            "permutation seed=12; one timing per case"
        ),
        limitations=(
            "Local workload measurement; no statistical or "
            "cross-language performance claim."
        ),
        measurements=rows,
    )
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(args.output)


if __name__ == "__main__":
    main()

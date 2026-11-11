"""Capture current end-to-end work before choosing an optimization."""

import argparse
import cProfile
import json
import os
import pstats
from pathlib import Path

from validation.empirical_search.study import run
from validation.pruning_workspace.benchmark import warm

parser = argparse.ArgumentParser()
parser.add_argument("--backend", choices=["numpy", "numba"], default="numpy")
parser.add_argument("--label", default="current")
args = parser.parse_args()
os.environ["TOYTREE_PRUNING_BACKEND"] = args.backend
os.environ["TOYTREE_NNI_BACKEND"] = "numpy"
warm()
base = Path(__file__).resolve().parent
for dataset, start, budget in [
    ("woodmouse", "distance", "small"),
    ("laurasiatherian", "73", "large"),
]:
    profiler = cProfile.Profile()
    result = profiler.runcall(run, (dataset, start, budget))
    profiler.dump_stats(str(base / f"{args.label}-{dataset}.prof"))
    with (base / f"{args.label}-{dataset}.txt").open("w") as stream:
        pstats.Stats(profiler, stream=stream).strip_dirs().sort_stats(
            "cumtime"
        ).print_stats(55)
    (base / f"{args.label}-{dataset}.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )

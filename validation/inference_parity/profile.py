"""Capture cumulative costs after warming the two compiled backends."""

import cProfile
import json
import os
import pstats
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_NNI_BACKEND"] = "numba"
from validation.empirical_search.study import run

base = Path(__file__).resolve().parent
run(("woodmouse", "distance", "small"))
profiler = cProfile.Profile()
profiler.enable()
row = run(("laurasiatherian", "73", "large"))
profiler.disable()
profiler.dump_stats(base / "after.prof")
with (base / "after.txt").open("w") as stream:
    pstats.Stats(profiler, stream=stream).sort_stats("cumulative").print_stats(70)
(base / "after.json").write_text(json.dumps(row, indent=2) + "\n")

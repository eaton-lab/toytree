"""Profile only the measured search of a primary case, after kernel warm-up.

Usage: python -m validation.fast_search.profile_complete CASE OUTPUT_STEM
Run separately from benchmarks: profiler times are not performance measurements.
"""

import cProfile
import io
import json
import pstats
import runpy
import sys
import time
from pathlib import Path
from unittest.mock import patch

import toytree
from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace

index, target = sys.argv[1], Path(sys.argv[2])
original = toytree.infer.search_sequence_tree_joint
profile = cProfile.Profile()
workspace_init = PruningWorkspace.__init__
phase_times = {}


def instrumented_init(self, context, forward, reverse):
    """Measure compiled forward/reverse intervals without overlapping callers."""
    def measured(name, function):
        def call(*args, **kwargs):
            start = time.perf_counter()
            try:
                return function(*args, **kwargs)
            finally:
                row = phase_times.setdefault(name, [0, 0.0])
                row[0] += 1
                row[1] += time.perf_counter() - start

        return call

    workspace_init(
        self, context, measured("forward", forward), measured("reverse", reverse)
    )


def profiled(tree, *args, **kwargs):
    """Exclude the small kernel warm-up and record complete-search work."""
    if tree.ntips < 100:
        return original(tree, *args, **kwargs)
    phase_times.clear()
    result = None
    profile.enable()
    try:
        result = original(tree, *args, **kwargs)
        return result
    finally:
        profile.disable()
        profile.dump_stats(str(target.with_suffix(".pstats")))
        report = io.StringIO()
        stats = pstats.Stats(profile, stream=report)
        stats.sort_stats("tottime").print_stats(45)
        stats.sort_stats("cumtime").print_stats(45)
        target.with_suffix(".txt").write_text(report.getvalue())
        target.with_suffix(".phases.json").write_text(
            json.dumps(phase_times, indent=2) + "\n"
        )
        if result is not None:
            work = [
                {
                    **{
                        key: search.get(key)
                        for key in (
                            "rounds",
                            "proposals",
                            "accepted_moves",
                            "stop_reason",
                            "local_likelihood_evaluations",
                            "full_refits",
                        )
                    },
                    "fast_diagnostics": search.get("fast_diagnostics"),
                }
                for search in result["searches"]
                if search is not None
            ]
            target.with_suffix(".work.json").write_text(
                json.dumps(work, indent=2) + "\n"
            )


sys.argv = ["complete_worker", index, "fast", str(target.with_suffix(".json"))]
with (
    patch.object(toytree.infer, "search_sequence_tree_joint", profiled),
    patch.object(PruningWorkspace, "__init__", instrumented_init),
):
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")

"""Alternate complete searches in one warmed process and record CPU time too.

Diagnostic confirmation of the source-bound fresh-process timing panel. Each
search reconstructs its inputs. Rotate all three mode orders between repetitions.
"""

import hashlib
import json
import os
from pathlib import Path
import runpy
import sys
import time
from unittest.mock import patch

from validation.fast_search.benchmark_snapshot import prepare_snapshot

index = int(sys.argv[1])
root = Path("validation/fast_search")
out = root / "local_point_comparison" / f"inprocess-{index}"
cache = prepare_snapshot(out, {
    "case_index": index, "repetitions": 5, "warmups": 1,
    "modes": ["original", "prepared", "blocked"],
    "experiment_sources": {
        str(p): hashlib.sha256(p.read_bytes()).hexdigest()
        for name in ("local_point_comparison", "prepared_local_point", "blocked_local_point")
        for p in (root / name).glob("*.py")
    },
})
os.environ["NUMBA_CACHE_DIR"] = cache
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
os.sched_setaffinity(0, {2})

import toytree
from toytree.infer.src.search import _sequence_fast_local_numba as module
from validation.fast_search.prepared_local_point.refine import refine as prepared
from validation.fast_search.blocked_local_point.refine import refine as blocked

functions = {"original": module.refine, "prepared": prepared, "blocked": blocked}
original_search = toytree.infer.search_sequence_tree_joint
cpu_seconds = []


def timed_search(tree, *args, **kwargs):
    if tree.ntips < 100:
        return original_search(tree, *args, **kwargs)
    started = time.process_time()
    try:
        return original_search(tree, *args, **kwargs)
    finally:
        cpu_seconds.append(time.process_time() - started)


for rep in range(-1, 5):
    modes = list(functions)
    shift = rep % 3
    modes = modes[shift:] + modes[:shift]
    for mode in modes:
        target = out / f"{mode}-{rep}.json"
        if target.exists():
            raise RuntimeError("Use a new output directory for a new process.")
        cpu_seconds.clear()
        sys.argv = ["complete_worker", str(index), "fast", str(target)]
        with patch.object(module, "refine", functions[mode]), patch.object(
            toytree.infer, "search_sequence_tree_joint", timed_search,
        ):
            runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
        record = json.loads(target.read_text())
        assert len(cpu_seconds) == 1
        record["search_cpu_seconds"] = cpu_seconds[0]
        record["experiment_mode"] = mode
        target.write_text(json.dumps(record, indent=2) + "\n")
        print(rep, mode, record["seconds"], record["search_cpu_seconds"], flush=True)

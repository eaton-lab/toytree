"""Source-bound full-search comparison of equivalent coordinate probes."""
import json
import runpy
import sys
import time
import toytree
from pathlib import Path
from unittest.mock import patch
from toytree.infer.src.search import _sequence_fast_local_numba as module
from .reference import refine as reference
from .refine import refine as candidate

index, mode, target = sys.argv[1:]
functions = {"original": reference, "candidate": candidate}
original_search = toytree.infer.search_sequence_tree_joint
cpu_seconds = []

def timed_search(tree, *args, **kwargs):
    if tree.ntips < 100:
        return original_search(tree, *args, **kwargs)
    before = time.process_time()
    try:
        return original_search(tree, *args, **kwargs)
    finally:
        cpu_seconds.append(time.process_time() - before)
sys.argv = ["complete_worker", index, "fast", target]
with patch.object(module, "refine", functions[mode]), patch.object(toytree.infer, "search_sequence_tree_joint", timed_search):
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
path = Path(target)
record = json.loads(path.read_text())
record["experiment_mode"] = mode
assert len(cpu_seconds) == 1
record["search_cpu_seconds"] = cpu_seconds[0]
path.write_text(json.dumps(record, indent=2) + "\n")

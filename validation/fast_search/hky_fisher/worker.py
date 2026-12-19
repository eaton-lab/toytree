"""Measure local Fisher proposals with ordinary whole-tree verification."""
import json
import runpy
import sys
from pathlib import Path
from contextlib import nullcontext
from unittest.mock import patch
from toytree.infer.src.search import _sequence_fast_local_numba as local
from validation.fast_search.hot_fisher.refine import refine

index, mode, target = sys.argv[1:]
if mode not in ("original", "candidate"):
    raise ValueError(mode)
configuration = patch.object(local, "refine", refine) if mode == "candidate" else nullcontext()
sys.argv = ["complete_worker", index, "fast", target]
with configuration:
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
path = Path(target)
record = json.loads(path.read_text())
record["experiment_mode"] = mode
path.write_text(json.dumps(record, indent=2) + "\n")

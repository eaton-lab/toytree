"""Source-bound full-search comparison of equivalent coordinate probes."""
import json
import runpy
import sys
from pathlib import Path
from unittest.mock import patch
from toytree.infer.src.search import _sequence_fast_local_numba as module
from validation.fast_search.prepared_local_point.refine import refine as prepared
from validation.fast_search.blocked_local_point.refine import refine as blocked

index, mode, target = sys.argv[1:]
functions = {"original": module.refine, "prepared": prepared, "blocked": blocked}
sys.argv = ["complete_worker", index, "fast", target]
with patch.object(module, "refine", functions[mode]):
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
path = Path(target)
record = json.loads(path.read_text())
record["experiment_mode"] = mode
path.write_text(json.dumps(record, indent=2) + "\n")

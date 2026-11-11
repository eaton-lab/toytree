"""Compare equivalent singleton-edge assignment and gradient indexing."""
import json
import runpy
import sys
from pathlib import Path
from contextlib import nullcontext
from unittest.mock import patch
from toytree.infer.src.likelihood import sequence_tree

index, mode, target = sys.argv[1:]
if mode not in ("original", "candidate"):
    raise ValueError(mode)
configuration = patch.object(sequence_tree, "_single_edge_indices", lambda groups: None) if mode == "original" else nullcontext()
sys.argv = ["complete_worker", index, "fast", target]
with configuration:
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
path = Path(target)
record = json.loads(path.read_text())
record["experiment_mode"] = mode
path.write_text(json.dumps(record, indent=2) + "\n")

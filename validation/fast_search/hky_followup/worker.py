"""Compare numerical kernels without changing search policy."""
import json
import runpy
import sys
from contextlib import ExitStack
from pathlib import Path
from unittest.mock import patch
from toytree.infer.src.likelihood import _sequence_pruning_bounded_numba as bounded
from toytree.infer.src.likelihood._sequence_pruning_backend import PruningWorkspace
from validation.fast_search.simd_reverse.kernel import reverse
from validation.fast_search.batched_model_scores.workspace import evaluate

index, mode, target = sys.argv[1:]
sys.argv = ["complete_worker", index, "fast", target]
with ExitStack() as stack:
    if mode == "candidate":
        stack.enter_context(patch.object(bounded, "reverse", reverse))
        stack.enter_context(patch.object(PruningWorkspace, "evaluate", evaluate))
    elif mode != "original":
        raise ValueError(mode)
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
path = Path(target)
record = json.loads(path.read_text())
record["experiment_mode"] = mode
path.write_text(json.dumps(record, indent=2) + "\n")

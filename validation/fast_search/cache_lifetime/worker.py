"""Fresh-process comparison of equivalent exploratory-cache lifetimes."""

import importlib.util
import json
import runpy
import sys
from pathlib import Path
from unittest.mock import patch

from toytree.infer.src.search import _sequence_fast_search as production

index, variant, output = sys.argv[1:]
name = "toytree.infer.src._cache_lifetime_reference"
spec = importlib.util.spec_from_file_location(
    name, Path(__file__).with_name("reference.py")
)
reference = importlib.util.module_from_spec(spec)
sys.modules[name] = reference
from validation.inference_cleanup.import_snapshot import exec_snapshot
exec_snapshot(spec, reference)
function = reference.fast_search if variant == "before" else production.fast_search
sys.argv = ["complete_worker", index, "fast", output]
with patch.object(production, "fast_search", function):
    runpy.run_module("validation.fast_search.complete_worker", run_name="__main__")
path = Path(output)
record = json.loads(path.read_text())
record["variant"] = variant
path.write_text(json.dumps(record, indent=2) + "\n")

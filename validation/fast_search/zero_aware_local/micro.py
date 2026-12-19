"""Source-bound local test with a fresh compiled cache."""
import hashlib
import os
import runpy
from pathlib import Path
from validation.fast_search.benchmark_snapshot import prepare_snapshot
root = Path("validation/fast_search/zero_aware_local")
os.environ["NUMBA_CACHE_DIR"] = prepare_snapshot(root / "micro-results", {
    "warmups": 2, "repetitions": 5,
    "experiment_sources": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in root.glob("*.py")},
})
runpy.run_module("validation.fast_search.zero_aware_local.check_and_time", run_name="__main__")

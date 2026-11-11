"""Source-bound benchmark snapshots and isolated compiled caches.

Numba does not invalidate a cached caller when only an imported helper changes.
A fresh process alone therefore does not establish correspondence to source.
"""

import hashlib
import importlib.metadata
import json
import sys
import zipfile
from pathlib import Path


def prepare_snapshot(out, settings):
    """Refuse mixed implementations and return a source-bound Numba cache path."""
    out = Path(out)
    files = sorted(Path("toytree").rglob("*.py"))
    files += [
        Path("validation/fast_search") / name
        for name in (
            "benchmark_snapshot.py",
            "complete_benchmark.py",
            "complete_worker.py",
            "reference_worker.R",
        )
    ]
    snapshot = {
        "python": sys.version,
        **settings,
        "cache_policy": "isolated-source-snapshot-v1",
        "versions": {
            name: importlib.metadata.version(name)
            for name in (
                "numpy",
                "scipy",
                "numba",
                "llvmlite",
            )
        },
        "files": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
    }
    # Normalize tuples before comparing to a saved JSON record.
    snapshot = json.loads(json.dumps(snapshot))
    record = out / "implementation.json"
    if record.exists():
        if json.loads(record.read_text()) != snapshot:
            raise ValueError("Benchmark snapshot changed; use a new output directory.")
    else:
        out.mkdir(parents=True, exist_ok=True)
        if any(out.iterdir()):
            raise ValueError("New benchmark output directory must be empty.")
        record.write_text(json.dumps(snapshot, indent=2) + "\n")
        with zipfile.ZipFile(
            out / "implementation.zip", "w", zipfile.ZIP_DEFLATED
        ) as archive:
            for path in files:
                archive.write(path, str(path))
    cache = out / ".numba-cache"
    cache.mkdir(exist_ok=True)
    (cache / ".gitignore").write_text("*\n")
    return str(cache.resolve())

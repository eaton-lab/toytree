"""Record one fresh-cache first search followed by a warmed search."""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

with tempfile.TemporaryDirectory(prefix="toytree-search-cold-") as cache:
    env = os.environ.copy()
    env["NUMBA_CACHE_DIR"] = cache
    result = subprocess.run(
        [
            sys.executable,
            "-m",
            "validation.search_preparation.benchmark",
            "--worker",
            "woodmouse",
            "reuse",
        ],
        env=env,
        text=True,
        capture_output=True,
        check=True,
        timeout=300,
    )
    row = json.loads(result.stdout.strip().splitlines()[-1])
    row["measurement"] = (
        "One fresh-cache first search followed by one warmed search; "
        "illustrative, not a median."
    )
    Path(__file__).with_name("cold.json").write_text(json.dumps(row, indent=2) + "\n")
    print(row["warm_seconds"], row["seconds"], row["status"])

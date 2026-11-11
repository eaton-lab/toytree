"""Record the remaining cost of repeated child-tuple rebuilding."""

import json
import subprocess
import sys
from pathlib import Path

root = Path(__file__).parent
rows = []
for size in (1000, 10000):
    for mode in ("before", "after"):
        args = [mode, "star", str(size), "prune_half"]
        try:
            text = subprocess.check_output(
                [sys.executable, str(root / "benchmark.py"), *args],
                text=True,
                timeout=300,
            )
            rows.append(json.loads(text))
        except subprocess.TimeoutExpired:
            rows.append(
                dict(
                    mode=mode,
                    shape="star",
                    size=size,
                    operation="prune_half",
                    error="300-second workload timeout",
                )
            )
        (root / "wide.json").write_text(json.dumps(rows, indent=2) + "\n")

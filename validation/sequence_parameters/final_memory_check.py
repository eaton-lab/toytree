"""Fresh-process memory investigation after removing duplicate leaf buffers."""

import json
from pathlib import Path
import subprocess
import sys

root = Path(__file__).parent
with (root / "final_memory_check.jsonl").open("w") as handle:
    # Reference memory diagnostic, followed by final-code warm-up and three fits.
    for version, rep in [
        ("reference", 0),
        ("current", -1),
        ("current", 0),
        ("current", 1),
        ("current", 2),
    ]:
        try:
            process = subprocess.run(
                [sys.executable, str(root / "fit_memory.py"), version],
                capture_output=True,
                text=True,
                timeout=300,
                check=True,
            )
            row = json.loads(process.stdout)
            row["repetition"] = rep
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
            row = dict(version=version, repetition=rep, unfinished=True, error=str(exc))
        handle.write(json.dumps(row) + "\n")
        handle.flush()

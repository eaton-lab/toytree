"""Generate comparison tables from saved benchmark measurements."""

import json
from pathlib import Path

root = Path(__file__).parent
rows = json.loads((root / "results.json").read_text())
lookup = {(r["shape"], int(r["size"]), r["operation"], r["mode"]): r for r in rows}
lines = [
    "# Measured update, rooting, and pruning performance",
    "",
    "Times are median milliseconds; positive reduction means faster.",
    "",
    "| Shape | Tips | Operation | Before ms | After ms | Reduction |",
    "|---|---:|---|---:|---:|---:|",
]
for row in rows:
    if row["mode"] != "after":
        continue
    before = lookup[row["shape"], int(row["size"]), row["operation"], "before"]
    prefix = f"| {row['shape']} | {row['size']} | {row['operation']} |"
    if "error" in before or "error" in row:
        lines.append(prefix + " timeout | timeout | unavailable |")
    else:
        b, a = before["seconds"], row["seconds"]
        lines.append(prefix + f" {1000*b:.3f} | {1000*a:.3f} | {100*(1-a/b):.1f}% |")
(root / "measurements.md").write_text("\n".join(lines) + "\n")

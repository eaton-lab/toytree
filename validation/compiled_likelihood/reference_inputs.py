"""Export the exact measured starts for independently timed R searches."""

import csv
import json
from pathlib import Path

base = Path(__file__).resolve().parent / "results"
with (base / "reference-inputs.tsv").open("w") as stream:
    writer = csv.DictWriter(
        stream, fieldnames=["dataset", "start", "start_tree"], delimiter="\t"
    )
    writer.writeheader()
    for name, start, budget in (
        ("woodmouse", "distance", "small"),
        ("laurasiatherian", "73", "large"),
    ):
        row = json.loads(
            (base / f"{name}-{start}-{budget}-reference-0.json").read_text()
        )
        writer.writerow(dict(dataset=name, start=start, start_tree=row["start_tree"]))

"""Compare original, full-check, and reduced-check update implementations."""

import json
import statistics
import time
from pathlib import Path

from reference import functions

import toytree

root = Path(__file__).parent
namespace = dict(toytree.ToyTree._update.__globals__)
exec(json.loads((root / "full_checks_reference.json").read_text())["source"], namespace)
methods = {
    "original": functions()["update"],
    "full_checks": namespace["_update"],
    "parent_checks": toytree.ToyTree._update,
}
rows = []
for size in (100, 1000, 10000):
    for shape in ("baltree", "unittree", "imbtree"):
        kwargs = {"seed": 41} if shape == "unittree" else {}
        tree = getattr(toytree.rtree, shape)(size, **kwargs)
        for fn in methods.values():
            fn(tree)
        samples = {key: [] for key in methods}
        for repeat in range(12):
            order = list(methods) if repeat % 2 else list(reversed(methods))
            for key in order:
                start = time.perf_counter()
                methods[key](tree)
                samples[key].append(time.perf_counter() - start)
        rows.append(
            dict(
                size=size,
                shape=shape,
                samples=samples,
                medians={key: statistics.median(v) for key, v in samples.items()},
            )
        )
(root / "check-reduction.json").write_text(json.dumps(rows, indent=2) + "\n")

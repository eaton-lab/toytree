"""Alternate warmed timings to isolate the intentional structural-check cost."""

import json
import statistics
import time
from pathlib import Path

from reference import functions

import toytree

# Retain this historical experiment against the former full-check version.
source = json.loads(Path(__file__).with_name("full_checks_reference.json").read_text())[
    "source"
]
namespace = dict(toytree.ToyTree._update.__globals__)
exec(source, namespace)
checked = namespace["_update"]
blocks = [
    (
        "    if not isinstance(root, Node) or root._up is not None:\n"
        '        raise ToytreeError("Tree root must be a Node with no parent.")\n'
    ),
    ("    seen = set()\n"),
    (
        "        identity = id(node)\n"
        "        if identity in seen:\n"
        '            raise ToytreeError("Tree con'
        'tains a cycle or repeated child Node.")\n'
        "        seen.add(identity)\n"
    ),
    (
        "            if not isinstance(child, Node) or child._up is not node:\n"
        '                raise ToytreeError("Tree'
        ' child has an inconsistent parent pointer.")\n'
    ),
]
for block in blocks:
    assert block in source
    source = source.replace(block, "")
env = dict(checked.__globals__)
exec(source, env)
methods = {
    "reference": functions()["update"],
    "checked": checked,
    "unchecked_diagnostic_only": env["_update"],
}
rows = []
for shape in ("baltree", "unittree", "imbtree"):
    kwargs = {"seed": 41} if shape == "unittree" else {}
    tree = getattr(toytree.rtree, shape)(10000, **kwargs)
    for fn in methods.values():
        fn(tree)
    samples = {key: [] for key in methods}
    for rep in range(12):
        order = list(methods) if rep % 2 else list(reversed(methods))
        for key in order:
            start = time.perf_counter()
            methods[key](tree)
            samples[key].append(time.perf_counter() - start)
    rows.append(
        dict(
            shape=shape,
            size=10000,
            samples=samples,
            medians={key: statistics.median(v) for key, v in samples.items()},
        )
    )
Path(__file__).with_name("update-recheck.json").write_text(
    json.dumps(rows, indent=2) + "\n"
)

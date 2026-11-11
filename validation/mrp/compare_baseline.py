"""Compare first-pass and compact search defaults on the same sources."""

import importlib.util
import json
import warnings
from pathlib import Path
from time import perf_counter

import toytree
from validation.mrp.study import make_sources

spec = importlib.util.spec_from_file_location(
    "baseline", "validation/mrp/first_pass_reference.py"
)
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
sources = make_sources(30, 52)
rows = []
for name, fun, opts in [
    ("first_pass", old.mrp_supertree, {}),
    (
        "compact_random",
        toytree.infer.mrp_supertree,
        dict(start_method="random", ratchet_iterations=0, spr_candidates=0),
    ),
    ("new_default", toytree.infer.mrp_supertree, {}),
]:
    start = perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fit = fun(sources, nstarts=10, seed=13, full=True, **opts)
    row = dict(
        method=name,
        score=fit["score"],
        seconds=perf_counter() - start,
        evaluations=fit["evaluations"],
        completed=fit["completed_starts"],
    )
    rows.append(row)
    print(row, flush=True)
Path("validation/mrp/baseline_comparison.json").write_text(
    json.dumps(rows, indent=2) + "\n"
)

"""Attribute pruning time without mixing profiling and benchmark timings."""

import cProfile
import json
import pstats
import time
from contextlib import nullcontext
from pathlib import Path

from reference import baseline

import toytree
from toytree.mod._src.mod_topo import prune

rows = []
for shape in ("unittree", "imbtree"):
    kwargs = {"seed": 41} if shape == "unittree" else {}
    tree = getattr(toytree.rtree, shape)(1000, **kwargs)
    for mode in ("before", "after"):
        with baseline() if mode == "before" else nullcontext() as refs:
            func = refs["prune"] if refs else prune
            for kind in ("name", "index", "node"):
                nodes = tree[: tree.ntips : 2]
                query = {
                    "name": [n.name for n in nodes],
                    "index": [n.idx for n in nodes],
                    "node": nodes,
                }[kind]
                profiler = cProfile.Profile()
                start = time.perf_counter()
                profiler.enable()
                func(tree, *query)
                profiler.disable()
                total = time.perf_counter() - start
                stats = pstats.Stats(profiler).stats
                phases = {}
                for method, label in [
                    ("get_nodes", "selection"),
                    ("__deepcopy__", "copy"),
                    ("_delete", "deletion"),
                    ("_update", "refresh"),
                ]:
                    values = [
                        v
                        for (path, line, name), v in stats.items()
                        if name == method
                        and (method != "__deepcopy__" or path.endswith("/core/tree.py"))
                    ]
                    phases[label] = sum(v[3] for v in values)
                rows.append(
                    dict(shape=shape, mode=mode, selector=kind, total=total, **phases)
                )
Path(__file__).with_name("phases.json").write_text(json.dumps(rows, indent=2) + "\n")

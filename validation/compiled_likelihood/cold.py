"""Measure first JIT calls in a fresh cache; compilation is excluded from searches."""

import json
import os
import tempfile
import time
from pathlib import Path

with tempfile.TemporaryDirectory(prefix="toytree-numba-cold-") as directory:
    os.environ["NUMBA_CACHE_DIR"] = directory
    import numpy as np

    import toytree
    from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache
    from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

    from .adapters import backend

    tree = toytree.tree("((a:.1,b:.2):.1,c:.2,d:.3);")
    alignment = toytree.Alignment.from_string(
        ">a\nACGT\n>b\nATGT\n>c\nTCGA\n>d\nCCAT\n"
    )
    context = _SequencePruning(tree, alignment, None, "likelihood", None)
    lengths = np.array([n.dist for n in tree])
    local = next(EdgeLikelihoodCache(tree, alignment).neighborhoods())
    results = {}
    with backend("combined"):
        for name, callback in (
            ("pruning", lambda: context.evaluate(lengths, True)),
            ("nni", lambda: local.evaluate(local.start)),
        ):
            begin = time.perf_counter()
            callback()
            results[name + "_first_call_seconds"] = time.perf_counter() - begin
            begin = time.perf_counter()
            callback()
            results[name + "_warm_call_seconds"] = time.perf_counter() - begin
    Path("validation/compiled_likelihood/results/cold.json").write_text(
        json.dumps(results, indent=2)
    )

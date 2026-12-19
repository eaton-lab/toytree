"""Isolate repeated context preparation from optimizers and compiled evaluation."""

import json
import time
from pathlib import Path

import toytree
from toytree.infer.src._shared._prepared_alignment import PreparedAlignment
from toytree.infer.src.distance.sequence_distance import _alignment
from toytree.infer.src.likelihood.sequence_tree import _SequencePruning

rows = []
for ntips, nsites in [(30, 2000), (100, 10000)]:
    tree = toytree.rtree.unittree(ntips, seed=1)
    data = tree.pcm.simulate_sequence_alignment(nsites, seed=2, return_type="alignment")
    codes, labels = _alignment(data, "fractional")
    prepared = PreparedAlignment(codes, labels)
    _SequencePruning(tree, prepared, None, "likelihood")
    for mode in ["public", "prepared"]:
        times = []
        for repeat in range(3):
            start = time.perf_counter()
            for _ in range(10):
                _SequencePruning(
                    tree, data if mode == "public" else prepared, None, "likelihood"
                )
            times.append((time.perf_counter() - start) / 10)
        rows.append(dict(ntips=ntips, nsites=nsites, mode=mode, seconds=times))
Path(__file__).with_name("preparation.json").write_text(
    json.dumps(rows, indent=2) + "\n"
)
print(json.dumps(rows, indent=2))

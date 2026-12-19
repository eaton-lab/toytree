"""Measure a single fitter without retaining a separate kernel context."""

import json
import resource
import sys
import time
from pathlib import Path

import toytree
from toytree.infer import NucleotideModel
from toytree.infer.src.likelihood import sequence_tree
from toytree.pcm import simulate_sequence_alignment
from benchmark import reference

version = sys.argv[1]
module = reference() if version == "reference" else sequence_tree
tree = toytree.rtree.baltree(100, treeheight=0.3, seed=42)
model = NucleotideModel("HKY85", kappa=3, base_frequencies=[0.35, 0.15, 0.2, 0.3])
alignment = simulate_sequence_alignment(
    tree, nsites=5000, model=model, seed=42, return_type="alignment"
)
start = time.perf_counter()
fit = module.fit_sequence_tree(tree, alignment, model=model, full=True)
result = dict(
    version=version,
    seconds=time.perf_counter() - start,
    peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    log_likelihood=fit["log_likelihood"],
    taxa=100,
    sites=5000,
    retained_extra_context=False,
)
print(json.dumps(result))

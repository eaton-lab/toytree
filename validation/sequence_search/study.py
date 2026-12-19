"""Small reproducible recovery experiment; truth is not an optimality oracle."""

import json
import warnings
from pathlib import Path

import toytree
from toytree.infer.src.search._sequence_nni import EdgeLikelihoodCache

rows = []
for n in (5, 10):
    for seed in (11, 22, 33):
        truth = toytree.rtree.baltree(n, treeheight=0.4, seed=seed).unroot()
        alignment = truth.pcm.simulate_sequence_alignment(
            1000, seed=seed, return_type="alignment"
        )
        cache = EdgeLikelihoodCache(truth, alignment)
        local = list(cache.neighborhoods())[seed % (2 * (n - 3))]
        start = cache.materialize(local, local.start)
        with warnings.catch_warnings(record=True) as caught:
            result = toytree.infer.search_sequence_tree(start, alignment, full=True)
        rows.append(
            dict(
                taxa=n,
                seed=seed,
                stop_reason=result["stop_reason"],
                accepted_moves=result["accepted_moves"],
                proposals=result["proposals"],
                log_likelihood=result["log_likelihood"],
                initial_log_likelihood=result["initial_log_likelihood"],
                recovered=result["tree"].get_topology_id() == truth.get_topology_id(),
                warnings=[str(x.message) for x in caught],
            )
        )
Path(__file__).with_name("study.json").write_text(json.dumps(rows, indent=2) + "\n")
print(json.dumps(rows, indent=2))

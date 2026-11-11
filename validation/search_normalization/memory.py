"""Measure bounded-search initialization peak memory in a fresh process."""

import json
import os
import resource
import sys
import time
import warnings

import toytree
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.search_normalization.reference_search').search_sequence_tree

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "checked"
mode, ntips, nsites = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
function = reference if mode == "reference" else toytree.infer.search_sequence_tree
# Warm compiled fitting on a tiny independent problem.
small = toytree.tree("((a:.1,b:.1):.1,c:.1,d:.1);")
aln = small.pcm.simulate_sequence_alignment(200, seed=8, return_type="alignment")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    function(small, aln, max_rounds=0, full=True)
tree = toytree.rtree.unittree(ntips, seed=19).unroot()
for node in tree:
    node._dist = 0.03
tree._update()
aln = tree.pcm.simulate_sequence_alignment(nsites, seed=19, return_type="alignment")
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
begin = time.perf_counter()
with warnings.catch_warnings(record=True) as caught:
    result = function(tree, aln, max_rounds=0, full=True)
seconds = time.perf_counter() - begin
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
score = toytree.infer.sequence_tree_loglikelihood(result["tree"], aln)
assert abs(score - result["log_likelihood"]) < 1e-7
print(
    json.dumps(
        dict(
            mode=mode,
            ntips=ntips,
            nsites=nsites,
            seconds=seconds,
            baseline_peak_mib=before,
            peak_mib=peak,
            score=score,
            topology=result["tree"].get_topology_id(),
            full_refits=result["full_refits"],
            stop=result["stop_reason"],
            warnings=[str(w.message) for w in caught],
        )
    )
)

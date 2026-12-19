"""Fresh-process peak resident memory for one warmed 300-tip branch fit."""

import json
import os
import resource
import sys
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import toytree

mode = sys.argv[1]
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)


def run(tree, alignment):
    """Measure only the selected implementation in this process."""
    os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
    if mode == "before":
        from toytree.infer.src.likelihood import _sequence_coordinate
        from validation.inference_cleanup.import_snapshot import load_snapshot
        coordinate_candidate = load_snapshot('validation.coordinate_preparation.reference').coordinate_candidate

        _sequence_coordinate.coordinate_candidate = coordinate_candidate
    return toytree.infer.fit_sequence_tree(tree, alignment, model=model)


small = toytree.rtree.unittree(8, seed=1).unroot()
observed = small.pcm.simulate_sequence_alignment(
    200, model=model, seed=8, return_type="alignment"
)
run(small, observed)
tree = toytree.tree(Path("validation/direct_branch/inputs/300.nwk").read_text())
alignment = toytree.io.read_alignment("validation/direct_branch/inputs/300.fasta")
run(tree, alignment)
row = dict(
    mode=mode, peak_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
)
print(json.dumps(row))
Path(__file__).with_name("memory-" + mode + ".json").write_text(
    json.dumps(row, indent=2) + "\n"
)

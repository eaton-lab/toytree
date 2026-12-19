"""Capture complete workflow reports across the private-package migration.

The exporter is reached relative to its owning workflow so this script also
runs in the saved flat-layout checkout. Use the same script in both checkouts.
"""

import importlib
import json
import sys
import warnings
from pathlib import Path

import toytree

export_module = (
    toytree.infer.infer_distance_tree.__module__.rsplit(".", 1)[0] + "._result_json"
)
encode = importlib.import_module(export_module)._encode
reference = toytree.tree("((a:.08,b:.15):.03,c:.20,d:.10);")
alignment = reference.pcm.simulate_sequence_alignment(
    200,
    model=toytree.infer.NucleotideModel("K80", kappa=3),
    seed=21,
    return_type="alignment",
)
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    distance = toytree.infer.infer_distance_tree(
        alignment,
        distance_method="likelihood",
        branch_lengths="likelihood",
        model="K80",
        nreplicates=3,
        seed=12,
        support_method="fbp,tbe",
        full=True,
    )
    likelihood = toytree.infer.infer_likelihood_tree(
        alignment,
        model="K80",
        nreplicates=3,
        seed=12,
        support_method="fbp,tbe",
        on_failure="report",
        full=True,
    )
Path(sys.argv[1]).write_text(
    json.dumps(
        encode({"distance": distance, "likelihood": likelihood}),
        sort_keys=True,
        indent=2,
        allow_nan=False,
    )
    + "\n"
)

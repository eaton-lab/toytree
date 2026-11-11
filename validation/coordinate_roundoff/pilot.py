"""Compare scalar backtracking policies with unchanged full-tree verification."""

import json
import os
import time
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
import toytree
from validation.direct_branch import prototype, kernel
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.coordinate_roundoff.reference')

rows = []
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
for size in [30, 100, 300]:
    alignment = toytree.io.read_alignment(
        f"validation/direct_branch/inputs/{size}.fasta"
    )
    tree = toytree.tree(Path(f"validation/direct_branch/inputs/{size}.nwk").read_text())
    for mode, method in [("strict", reference.optimize), ("roundoff", kernel.optimize)]:
        prototype.optimize = method
        prototype.fit(tree, alignment, model)
    for rep in range(3):
        for mode, method in (
            [("strict", reference.optimize), ("roundoff", kernel.optimize)]
            if rep % 2 == 0
            else [("roundoff", kernel.optimize), ("strict", reference.optimize)]
        ):
            prototype.optimize = method
            start = time.perf_counter()
            result, report = prototype.fit(tree, alignment, model)
            row = dict(
                size=size,
                mode=mode,
                rep=rep,
                seconds=time.perf_counter() - start,
                report=report,
            )
            rows.append(row)
            Path(__file__).with_suffix(".json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
            print(row, flush=True)

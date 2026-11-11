"""Alternate old/new cache preparation inside complete verified public fits."""

import json
import os
import signal
import time
from pathlib import Path

os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
import toytree
from toytree.infer.src.likelihood import _sequence_coordinate as current
from validation.inference_cleanup.import_snapshot import load_snapshot
reference = load_snapshot('validation.coordinate_preparation.reference')


def timeout(signum, frame):
    """Fail explicitly if one warm-up or measured fit exceeds five minutes."""
    raise TimeoutError("Fixed-fit repetition exceeded five minutes")


signal.signal(signal.SIGALRM, timeout)
BASE = Path(__file__).resolve().parent
new = current.coordinate_candidate
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
rows = []
for size in (30, 100, 300):
    tree = toytree.tree(Path(f"validation/direct_branch/inputs/{size}.nwk"))
    alignment = toytree.io.read_alignment(
        f"validation/direct_branch/inputs/{size}.fasta"
    )
    for mode, function in [("before", reference.coordinate_candidate), ("after", new)]:
        current.coordinate_candidate = function
        signal.alarm(300)
        toytree.infer.fit_sequence_tree(tree, alignment, model=model)
        signal.alarm(0)
    for rep in range(3):
        for mode in ("before", "after") if rep % 2 == 0 else ("after", "before"):
            current.coordinate_candidate = (
                new if mode == "after" else reference.coordinate_candidate
            )
            signal.alarm(300)
            start = time.perf_counter()
            result = toytree.infer.fit_sequence_tree(
                tree, alignment, model=model, full=True
            )
            signal.alarm(0)
            row = dict(
                size=size,
                mode=mode,
                rep=rep,
                seconds=time.perf_counter() - start,
                score=result["log_likelihood"],
                solver=result["solver"],
                tree=result["tree"].write(dist_formatter="%.17g"),
            )
            rows.append(row)
            (BASE / "fixed.json").write_text(
                json.dumps(rows, indent=2, default=str) + "\n"
            )
            print(size, mode, row["seconds"], flush=True)

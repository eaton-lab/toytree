"""Compare public verified fixed-model fitting with identical stored inputs."""

import json
import os
import signal
import time
from pathlib import Path

import toytree


def time_limit(signum, frame):
    """Bound each measured or warm-up fit to five minutes."""
    raise TimeoutError("Fixed-fit repetition exceeded five minutes")


signal.signal(signal.SIGALRM, time_limit)
BASE = Path(__file__).resolve().parent
os.environ["TOYTREE_PRUNING_BACKEND"] = "numba"
model = toytree.infer.NucleotideModel(
    "HKY85", kappa=3, base_frequencies=[0.3, 0.2, 0.2, 0.3]
)
rows = []
for size in (30, 100, 300):
    tree = toytree.tree(Path(f"validation/direct_branch/inputs/{size}.nwk"))
    alignment = toytree.io.read_alignment(
        f"validation/direct_branch/inputs/{size}.fasta"
    )
    original = tree.write(dist_formatter="%.17g")
    for mode in ("scipy", "coordinate"):
        os.environ["TOYTREE_BRANCH_BACKEND"] = mode
        signal.alarm(300)
        toytree.infer.fit_sequence_tree(tree, alignment, model=model)
        signal.alarm(0)
    for rep in range(3):
        for mode in (
            ("scipy", "coordinate") if rep % 2 == 0 else ("coordinate", "scipy")
        ):
            os.environ["TOYTREE_BRANCH_BACKEND"] = mode
            signal.alarm(300)
            start = time.perf_counter()
            result = toytree.infer.fit_sequence_tree(
                tree, alignment, model=model, full=True
            )
            elapsed = time.perf_counter() - start
            signal.alarm(0)
            assert tree.write(dist_formatter="%.17g") == original
            assert result["tree"].get_topology_id() == tree.get_topology_id()
            row = dict(
                size=size,
                mode=mode,
                rep=rep,
                seconds=elapsed,
                score=result["log_likelihood"],
                solver=result["solver"],
                tree=result["tree"].write(dist_formatter="%.17g"),
            )
            rows.append(row)
            (BASE / "fixed.json").write_text(
                json.dumps(rows, indent=2, default=str) + "\n"
            )
            print(size, mode, elapsed, flush=True)

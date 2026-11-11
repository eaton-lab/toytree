"""Run bounded, serial, warmed complete searches on saved scaling inputs."""

import json
import os
import subprocess
import sys
import time
import warnings
from pathlib import Path

import toytree

base = Path(__file__).parent
for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
os.environ["TOYTREE_JOINT_STARTS"] = "first_verified"


def run(index):
    """Time only inference, recording actual incomplete/failure outcomes."""
    case = json.loads((base / "inputs.json").read_text())[index]
    tree = toytree.tree(case["start"])
    aln = toytree.io.read_alignment(base / f"{case['dataset']}.fasta")
    before = tree.write(dist_formatter="%.17g")
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    rows = []
    for rep in range(-1, 3):
        with warnings.catch_warnings(record=True) as caught:
            begin = time.perf_counter()
            result = toytree.infer.search_sequence_tree_joint(
                tree,
                aln,
                model=model,
                fit_parameters=("kappa", "base_frequencies"),
                max_evaluations=10000,
                max_refits=1000,
                max_cycles=10,
                max_rounds=30,
                verify_neighbors=False,
                full=True,
            )
            elapsed = time.perf_counter() - begin
        assert tree.write(dist_formatter="%.17g") == before
        if rep >= 0:
            fitted = result["fitted_model"]
            rows.append(
                dict(
                    dataset=case["dataset"],
                    rep=rep,
                    seconds=elapsed,
                    score=result["log_likelihood"],
                    tree=result["tree"].write(
                        dist_formatter="%.17g", internal_labels=None
                    ),
                    frequencies=fitted.base_frequencies.tolist(),
                    exchangeabilities=fitted.exchangeabilities.tolist(),
                    complete=result["complete"],
                    stop=result["stop_reason"],
                    errors=result["errors"],
                    proposals=result["proposals"],
                    full_refits=result["full_refits"],
                    neighborhood_verified=result["neighborhood_verified"],
                    joint_neighborhood_verified=result["joint_neighborhood_verified"],
                    rf_to_truth=result["tree"].distance.get_treedist_rf(
                        toytree.tree(case["truth"])
                    ),
                    warnings=[str(w.message) for w in caught],
                )
            )
            (base / f"{case['dataset']}-toytree.json").write_text(
                json.dumps(rows, indent=2) + "\n"
            )
            print(
                case["dataset"],
                rep,
                elapsed,
                result["log_likelihood"],
                result["stop_reason"],
                flush=True,
            )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        run(int(sys.argv[1]))
    else:
        for index in (0, 1):
            try:
                subprocess.run(
                    [
                        sys.executable,
                        "-m",
                        "validation.parity_scaling.benchmark",
                        str(index),
                    ],
                    check=True,
                    timeout=300,
                )
            except subprocess.TimeoutExpired:
                (base / f"timeout-{index}.json").write_text(
                    json.dumps({"status": "timeout", "seconds": 300}) + "\n"
                )

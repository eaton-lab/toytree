"""Compare verified-fit reuse on saved matched 30/100-tip search inputs."""

import json
import os
import time
from contextlib import nullcontext
from pathlib import Path

import numpy as np

import toytree
from validation.initial_fit_reuse.prototype import reuse_initial
from validation.inference_cleanup.import_snapshot import load_snapshot
_SequencePruning = load_snapshot('validation.pruning_workspace.reference')._SequencePruning

reference = toytree.infer.search_sequence_tree_joint

for key in ("TOYTREE_PRUNING_BACKEND", "TOYTREE_NNI_BACKEND"):
    os.environ[key] = "numba"
os.environ["TOYTREE_BRANCH_BACKEND"] = "coordinate"
os.environ["TOYTREE_NNI_STRATEGY"] = "screen"
os.environ["TOYTREE_NNI_BATCHING"] = "compatible"
os.environ["TOYTREE_JOINT_STARTS"] = "first_verified"
base = Path(__file__).parent
inputs = Path("validation/parity_scaling")
rows = []
for case in json.loads((inputs / "inputs.json").read_text()):
    tree = toytree.tree(case["start"])
    aln = toytree.io.read_alignment(inputs / f"{case['dataset']}.fasta")
    model = toytree.infer.NucleotideModel(
        "HKY85", base_frequencies=[0.3, 0.2, 0.2, 0.3]
    )
    for rep in range(-1, 3):
        for mode in ("reference", "reuse") if rep % 2 else ("reuse", "reference"):
            function = (
                reference
                if mode == "reference"
                else toytree.infer.search_sequence_tree_joint
            )
            begin = time.perf_counter()
            with reuse_initial() if mode == "reuse" else nullcontext():
                result = function(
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
            seconds = time.perf_counter() - begin
            fitted = result["tree"]
            fitted_model = result["fitted_model"]
            ctx = _SequencePruning(fitted, aln, fitted_model, "likelihood")
            score = ctx.evaluate(np.array([n.dist for n in fitted]))[0] @ ctx.counts
            np.testing.assert_allclose(
                score, result["log_likelihood"], rtol=0, atol=1e-7
            )
            if rep >= 0:
                rows.append(
                    dict(
                        dataset=case["dataset"],
                        mode=mode,
                        rep=rep,
                        seconds=seconds,
                        score=score,
                        topology=fitted.get_topology_id(),
                        complete=result["complete"],
                        errors=result["errors"],
                        stop=result["stop_reason"],
                        proposals=result["proposals"],
                        full_refits=result["full_refits"],
                        reused=int(
                            (result["history"].status == "reused_verified").sum()
                        ),
                    )
                )
                (base / "scaling.json").write_text(json.dumps(rows, indent=2) + "\n")
                print(
                    case["dataset"],
                    mode,
                    seconds,
                    score,
                    result["full_refits"],
                    flush=True,
                )

"""Audit woodmouse's best endpoint with joint parameter fits on each NNI neighbor."""

import json
import time
import warnings
from pathlib import Path

import toytree

BASE = Path(__file__).resolve().parent
row = json.loads((BASE / "runs/woodmouse-distance-large.json").read_text())
a = toytree.io.read_alignment(BASE / "woodmouse.fasta", format="fasta")
model = toytree.infer.NucleotideModel(
    "HKY85", base_frequencies=row["frequencies"], kappa=row["exchangeabilities"][1]
)
begin = time.perf_counter()
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    try:
        result = toytree.infer.search_sequence_tree_joint(
            toytree.tree(row["tree"]),
            a,
            model=model,
            fit_parameters=("kappa", "base_frequencies"),
            verify_neighbors=True,
            verify_joint_neighbors=True,
            max_evaluations=1000,
            max_refits=300,
            max_cycles=10,
            max_rounds=30,
            full=True,
        )
        score = toytree.infer.sequence_tree_loglikelihood(
            result["tree"], a, model=result["fitted_model"]
        )
        assert abs(score - result["log_likelihood"]) < 1e-7
        out = {
            k: result[k]
            for k in (
                "log_likelihood",
                "complete",
                "stop_reason",
                "neighborhood_verified",
                "joint_neighborhood_verified",
                "proposals",
                "full_refits",
                "errors",
            )
        }
        out.update(
            rescored=score,
            tree=result["tree"].write(dist_formatter="%.17g", internal_labels=None),
            frequencies=result["fitted_model"].base_frequencies.tolist(),
            exchangeabilities=result["fitted_model"].exchangeabilities.tolist(),
        )
    except Exception as exc:
        out = dict(error=str(exc), status="error")
out.update(
    seconds=time.perf_counter() - begin, warnings=[str(w.message) for w in caught]
)
(BASE / "joint_audit.json").write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out, indent=2))

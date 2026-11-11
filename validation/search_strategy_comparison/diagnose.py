"""Post-study inspection of two largest returned adaptive-versus-single gaps.

This diagnostic does not tune or replace the frozen comparison outcomes.
"""

import json
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import study

import toytree

BASE = Path(__file__).parent


def inspect(config):
    """Replay a returned work-budget adaptive result and inspect pending history."""
    _, alignment, mixture, starts = study.prior.data(
        config["n"], config["scenario"], config["seed"]
    )
    p, f, _ = study.LIMITS[config["n"]]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = toytree.infer.search_sequence_tree_perturb(
            starts[config["start"]],
            alignment,
            rate_mixture=mixture,
            allocation="adaptive",
            n_perturbations=2,
            perturbation_steps=3,
            seed=config["seed"] + 300,
            max_rounds=30,
            max_evaluations=p,
            max_refits=f,
            verify_neighbors=True,
            full=True,
        )
    histories = [r["history"] for r in result["results"] if r is not None]

    def maximum(column):
        values = [
            float(value)
            for h in histories
            for value in h.loc[h.status != "failed", column]
            if np.isfinite(value)
        ]
        return max(values) if values else None

    return dict(
        config=config,
        score=result["log_likelihood"],
        max_local_score=maximum("local_log_likelihood"),
        max_verified_refitted_score=maximum("refitted_log_likelihood"),
        proposals=result["proposals"],
        full_refits=result["full_refits"],
        chunks=result["attempts"].reset_index().to_dict("records"),
    )


def main():
    """Save every diagnostic replay, including timeout or mismatch."""
    summary = json.loads((BASE / "summary.json").read_text())
    details = summary["comparisons"]["work-adaptive-vs-single"]["details"]
    candidates = []
    for entry in sorted(details, key=lambda x: x["difference"]):
        if entry["difference"] >= -1e-4:
            continue
        n, scenario, seed, start = entry["case"]
        path = BASE / f"work-{n}-{scenario}-{seed}-{start}-adaptive-0.json"
        original = json.loads(path.read_text())
        if original["status"] == "returned":
            candidates.append(original)
        if len(candidates) == 2:
            break
    rows = []
    for original in candidates:
        config = original["config"]
        try:
            done = subprocess.run(
                [sys.executable, __file__, "worker", json.dumps(config)],
                capture_output=True,
                text=True,
                timeout=150,
                check=True,
            )
            row = json.loads(done.stdout)
            assert abs(row["score"] - original["score"]) < 1e-7
        except Exception as error:
            row = dict(config=config, error=str(error))
        rows.append(row)
        (BASE / "boundary-diagnostics.json").write_text(json.dumps(rows, indent=2))
        print(config, row.get("error", "reproduced"), flush=True)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(inspect(json.loads(sys.argv[2]))))
    else:
        main()

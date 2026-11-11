"""Summarize saved runs without equating completion with a global optimum."""

import json
from pathlib import Path

import pandas as pd

import toytree

BASE = Path(__file__).resolve().parent


def summarize(runs):
    """Retain every status and compare successful endpoints within each dataset."""
    rows = []
    for run in runs:
        dataset, start, budget = run["case"]
        row = dict(
            dataset=dataset,
            start=start,
            budget=budget,
            status=run["status"],
            seconds=run["seconds"],
        )
        if run["status"] == "returned":
            peers = [
                x for x in runs if x["case"][0] == dataset and x["status"] == "returned"
            ]
            best = max(peers, key=lambda x: x["score"])
            row.update(
                score=run["score"],
                gap_to_best=best["score"] - run["score"],
                rf_to_best=toytree.distance.get_treedist_rf(
                    toytree.tree(run["tree"]),
                    toytree.tree(best["tree"]),
                    normalize=True,
                ),
                complete=run["complete"],
                stop=run["stop"],
                proposals=run["proposals"],
                full_refits=run["full_refits"],
                neighborhood_verified=run["neighborhood_verified"],
                joint_neighborhood_verified=run["joint_neighborhood_verified"],
                kappa=run["exchangeabilities"][1] / run["exchangeabilities"][0],
                frequencies=run["frequencies"],
                non_acgt_fraction=run["non_acgt_fraction"],
            )
        rows.append(row)
    return rows


if __name__ == "__main__":
    rows = summarize(
        [json.loads(p.read_text()) for p in sorted((BASE / "runs").glob("*.json"))]
    )
    (BASE / "summary.json").write_text(json.dumps(rows, indent=2) + "\n")
    print(
        pd.DataFrame(rows)
        .drop(columns=["frequencies"], errors="ignore")
        .to_string(index=False)
    )

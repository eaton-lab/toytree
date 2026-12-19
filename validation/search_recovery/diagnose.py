"""Classify small-tree search gaps using independent neighbor refits."""

import json
import warnings
from pathlib import Path

from study import data, prior

import toytree

BASE = Path(__file__).parent
MARGIN = 1e-4
rows = []
for path in sorted(BASE.glob("6-*-screened.json")):
    run = json.loads(path.read_text())
    c = run["config"]
    if "error" in run:
        rows.append(dict(file=path.name, classification="worker_failure"))
        continue
    ref = json.loads(
        (BASE / f"6-{c['scenario']}-{c['seed']}-reference-exhaustive.json").read_text()
    )
    by_topology = {
        r["topology"]: max(
            (f["score"] for f in r["fits"] if "score" in f), default=float("-inf")
        )
        for r in ref["topologies"]
    }
    reference = max(by_topology.values())
    gap = reference - run["score"]
    row = dict(
        file=path.name,
        reference_gap=gap,
        reference_matched=abs(gap) <= MARGIN,
        coverage=sum(v > float("-inf") for v in by_topology.values()),
        stop=run["stop"],
        errors=run["errors"],
    )
    if run["errors"]:
        row["classification"] = "numerical_failure"
    elif run["stop"] in ("max_evaluations", "max_refits", "max_rounds"):
        row["classification"] = "budget_limited"
    elif gap < -MARGIN:
        row["classification"] = "reference_improved"
    elif gap <= MARGIN:
        row["classification"] = "reference_matched"
    else:
        _, alignment, mixture, _ = data(c["n"], c["scenario"], c["seed"])
        tree = toytree.tree(run["tree"])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            checks = prior.audit_neighbors(tree, alignment, run["score"], mixture)
        row["neighbors"] = checks
        if any("error" in n for n in checks):
            row["classification"] = "neighbor_fit_failure"
        elif any(n["missed_improvement"] and n["full_gain"] > MARGIN for n in checks):
            row["classification"] = "screening_miss"
        elif any(n["full_gain"] > MARGIN for n in checks):
            row["classification"] = "unaccepted_refitted_improvement"
        else:
            gains = [
                by_topology[t.get_topology_id()] - run["score"]
                for t in toytree.mod.iter_nni_n(tree, order="sorted")
            ]
            row["reference_neighbor_gain"] = max(gains)
            row["classification"] = (
                "branch_fit_start_sensitivity"
                if max(gains) > MARGIN
                else "inferior_nni_optimum"
            )
    rows.append(row)
(BASE / "diagnoses.json").write_text(json.dumps(rows, indent=2) + "\n")
print([(r["file"], r["classification"]) for r in rows])

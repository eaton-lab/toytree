"""Audit every neighbor of fitted random starts, independently of search screening."""

import json
import warnings
from pathlib import Path

import toytree
from reliability import audit_neighbors

base = Path(__file__).parent
rows = []
for line in (base / "reliability.jsonl").read_text().splitlines():
    case = json.loads(line)
    if case["taxa"] != 6 or "error" in case:
        continue
    alignment = toytree.Alignment(case["alignment"])
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.5)
        if case["scenario"] == "short_gamma"
        else None
    )
    for offset in (100, 200):
        tree = toytree.rtree.random_topology(
            6, names=sorted(alignment.names), seed=case["seed"] + offset
        ).unroot()
        for node in tree[:-1]:
            node._dist = 0.1
        tree._update()
        row = {k: case[k] for k in ("taxa", "shape", "scenario", "seed")}
        row["offset"] = offset
        with warnings.catch_warnings(record=True) as caught:
            try:
                fit = toytree.infer.fit_sequence_tree(
                    tree, alignment, rate_mixture=mixture, full=True
                )
                row.update(
                    tree=fit["tree"].write(),
                    log_likelihood=fit["log_likelihood"],
                    neighbors=audit_neighbors(
                        fit["tree"], alignment, fit["log_likelihood"], mixture
                    ),
                )
            except toytree.utils.ToytreeError as exc:
                row["error"] = str(exc)
        row["warnings"] = [str(w.message) for w in caught]
        rows.append(row)
        (base / "screening_audit.json").write_text(json.dumps(rows, indent=2) + "\n")
print("Audited", len(rows), "fitted random starts.")

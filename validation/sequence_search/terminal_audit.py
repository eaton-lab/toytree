"""Reproduce and audit a poor completed 12-tip search from the reliability study."""

import json
import warnings
from pathlib import Path

import toytree
from reliability import audit_neighbors

base = Path(__file__).parent
truth = toytree.rtree.baltree(12, treeheight=0.4).unroot()
mixture = toytree.infer.SiteRateMixture.discrete_gamma(0.5)
alignment = truth.pcm.simulate_sequence_alignment(
    200, seed=17, rate_mixture=mixture, return_type="alignment"
)
with warnings.catch_warnings(record=True) as caught:
    result = toytree.infer.search_sequence_tree_multistart(
        [], alignment, n_random=2, seed=17, rate_mixture=mixture, full=True
    )
rows = []
for i, fit in enumerate(result["results"]):
    if fit is not None and fit["search_complete"]:
        rows.append(
            dict(
                start=i,
                tree=fit["tree"].write(),
                log_likelihood=fit["log_likelihood"],
                neighbors=audit_neighbors(
                    fit["tree"], alignment, fit["log_likelihood"], mixture
                ),
            )
        )
with warnings.catch_warnings(record=True) as extended_warnings:
    extended = toytree.infer.search_sequence_tree_multistart(
        [],
        alignment,
        n_random=2,
        seed=17,
        rate_mixture=mixture,
        max_rounds=40,
        max_evaluations=2000,
        full=True,
    )
record = dict(
    extended_starts=extended["starts"].reset_index().to_dict("records"),
    original_starts=result["starts"].reset_index().to_dict("records"),
    extended_warnings=[str(w.message) for w in extended_warnings],
    truth=truth.write(),
    alignment=alignment.to_dict(),
    alpha=0.5,
    seed=17,
    audits=rows,
    warnings=[str(w.message) for w in caught],
)
(base / "terminal_audit.json").write_text(json.dumps(record, indent=2) + "\n")
print("Audited", len(rows), "completed endpoints.")

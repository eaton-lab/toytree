"""Alternating timing check for the study's largest apparent regression."""

import json
import time
import warnings

from study import BASE, load, sequence_search, sequence_tree

prior = load("recovery", BASE.parent / "search_recovery/study.py")
old = load(
    "toytree.infer.src._reference_branch_fit", BASE / "reference_sequence_tree.py"
)
_, alignment, mixture, starts = prior.data(30, "unequal_gamma", 41)
records = []
for repetition in range(4):
    order = [
        ("before", old.fit_sequence_tree),
        ("after", sequence_tree.fit_sequence_tree),
    ]
    if repetition % 2:
        order.reverse()
    for version, fitter in order:
        sequence_search.fit_sequence_tree = fitter
        begin = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            result = sequence_search.search_sequence_tree(
                starts["random"],
                alignment,
                rate_mixture=mixture,
                max_rounds=0,
                full=True,
            )["best_fit"]
        records.append(
            dict(
                version=version,
                warmup=repetition == 0,
                seconds=time.perf_counter() - begin,
                score=result["log_likelihood"],
                solver=result["solver"],
            )
        )
sequence_search.fit_sequence_tree = sequence_tree.fit_sequence_tree
(BASE / "timing-recheck.json").write_text(json.dumps(records, indent=2))

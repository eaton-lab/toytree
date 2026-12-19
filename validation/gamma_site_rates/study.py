"""Reproducible shape and length recovery; failures remain in the record."""

import json
import time
import warnings
from pathlib import Path

import numpy as np

import toytree
from toytree.infer import SiteRateMixture, fit_sequence_tree

truth = toytree.tree("((a:.15,b:.25):.15,c:.3,d:.2);")
rows = []
for alpha in [0.2, 0.5, 2, 10]:
    mixture = SiteRateMixture.discrete_gamma(alpha)
    for seed in [12, 24, 48]:
        data = truth.pcm.simulate_sequence_alignment(
            3000, rate_mixture=mixture, seed=seed, return_type="alignment"
        )
        for mode in ["homogeneous", "fixed", "estimated"]:
            row = dict(alpha=alpha, seed=seed, mode=mode, taxa=4, sites=3000)
            start = time.perf_counter()
            with warnings.catch_warnings(record=True) as caught:
                try:
                    fit = fit_sequence_tree(
                        truth,
                        data,
                        rate_mixture=None
                        if mode == "homogeneous"
                        else (
                            mixture
                            if mode == "fixed"
                            else SiteRateMixture.discrete_gamma(1)
                        ),
                        fit_alpha=mode == "estimated",
                        full=True,
                    )
                    row.update(
                        fitted_alpha=fit["rate_mixture"].alpha,
                        log_likelihood=fit["log_likelihood"],
                        mean_absolute_length_error=float(
                            np.mean(
                                [
                                    abs(a.dist - b.dist)
                                    for a, b in zip(truth[:-1], fit["tree"][:-1])
                                ]
                            )
                        ),
                        solver=fit["solver"],
                    )
                except Exception as exc:
                    row["failure"] = str(exc)
            row.update(
                seconds=time.perf_counter() - start,
                warnings=[str(w.message) for w in caught],
            )
            rows.append(row)
Path(__file__).with_name("study.json").write_text(json.dumps(rows, indent=2) + "\n")
print("Completed", len(rows), "fits;", sum("failure" in r for r in rows), "failures")

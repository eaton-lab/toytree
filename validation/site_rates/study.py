"""Three-seed length recovery with a supplied generating site-rate mixture."""

import json
from pathlib import Path

import numpy as np

import toytree
from toytree.infer import SiteRateMixture, fit_sequence_tree

rows = []
truth = toytree.tree("((a:.15,b:.25):.15,c:.30,d:.20);")
mixture = SiteRateMixture([0.1, 3], [0.7, 0.3])
for seed in [12, 24, 48]:
    data = truth.pcm.simulate_sequence_alignment(
        nsites=3000, seed=seed, rate_mixture=mixture, return_type="alignment"
    )
    for mode, mix in [("homogeneous", None), ("mixture", mixture)]:
        fit = fit_sequence_tree(truth, data, rate_mixture=mix, full=True)
        rows.append(
            dict(
                seed=seed,
                mode=mode,
                log_likelihood=fit["log_likelihood"],
                generating_lengths=[n.dist for n in truth],
                fitted_lengths=[n.dist for n in fit["tree"]],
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
        )
Path("validation/site_rates/study.json").write_text(json.dumps(rows, indent=2) + "\n")
print(
    json.dumps(
        [
            {
                k: r[k]
                for k in [
                    "seed",
                    "mode",
                    "log_likelihood",
                    "mean_absolute_length_error",
                ]
            }
            for r in rows
        ],
        indent=2,
    )
)

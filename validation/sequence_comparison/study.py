"""Reproducible candidate selection; retain failures, flags, and score tables."""

import json
import time
import warnings
from pathlib import Path

import toytree

names = [
    name + suffix
    for name in ["JC69", "K80", "F81", "HKY85", "TN93", "GTR"]
    for suffix in ("", "+G")
]
tree = toytree.tree("((a:.1,b:.15):.08,c:.2,d:.18);")
rows = []
for generating in ["JC69", "HKY85", "HKY85+G", "GTR+G"]:
    family = generating.removesuffix("+G")
    kwargs = {} if family == "JC69" else dict(base_frequencies=[0.3, 0.2, 0.2, 0.3])
    if family == "HKY85":
        kwargs["kappa"] = 3
    if family == "GTR":
        kwargs["exchangeabilities"] = [1, 4, 1.5, 0.5, 2, 0.8]
    model = toytree.infer.NucleotideModel(family, **kwargs)
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if generating.endswith("+G")
        else None
    )
    for seed in [12, 24, 48]:
        data = tree.pcm.simulate_sequence_alignment(
            1500, model=model, rate_mixture=mixture, seed=seed, return_type="alignment"
        )
        row = dict(generating=generating, seed=seed, taxa=4, sites=1500)
        start = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught:
            try:
                table = toytree.infer.compare_sequence_models(
                    tree, data, names, on_error="record"
                )
                row.update(
                    winners={
                        key: table[key].idxmin() for key in ["AIC", "AICc", "BIC"]
                    },
                    complete=table.attrs["complete"],
                    comparison=json.loads(
                        table.reset_index().to_json(orient="records")
                    ),
                )
            except Exception as exc:
                row["failure"] = str(exc)
        row.update(
            seconds=time.perf_counter() - start,
            warnings=[str(w.message) for w in caught],
        )
        rows.append(row)
        print(generating, seed, row.get("winners", row.get("failure")), flush=True)
Path(__file__).with_name("study.json").write_text(json.dumps(rows, indent=2) + "\n")

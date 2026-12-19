"""Small multi-seed parameter recovery study with all fit failures retained."""

import json
import time
import warnings
from pathlib import Path

import numpy as np

import toytree

rows = []
tree = toytree.tree("(((a:.1,b:.15):.08,c:.2):.12,d:.25,(e:.12,f:.18):.1);")
for mode in ["F81", "TN93", "GTR", "GTR_gamma"]:
    name = mode.split("_")[0]
    truth_kw = dict(base_frequencies=[0.32, 0.18, 0.22, 0.28])
    start_kw = dict(base_frequencies=[0.25] * 4)
    selected = ("base_frequencies",)
    if name == "TN93":
        truth_kw["kappa"] = (4, 2)
        start_kw["kappa"] = (2, 2)
        selected = ("kappa", "base_frequencies")
    if name == "GTR":
        truth_kw["exchangeabilities"] = [1, 4, 1.5, 0.5, 2, 0.8]
        start_kw["exchangeabilities"] = [1] * 6
        selected = ("exchangeabilities", "base_frequencies")
    generating = toytree.infer.NucleotideModel(name, **truth_kw)
    starting = toytree.infer.NucleotideModel(name, **start_kw)
    mixture = (
        toytree.infer.SiteRateMixture.discrete_gamma(0.7)
        if mode == "GTR_gamma"
        else None
    )
    for seed in [12, 24, 48]:
        data = tree.pcm.simulate_sequence_alignment(
            4000,
            model=generating,
            rate_mixture=mixture,
            seed=seed,
            return_type="alignment",
        )
        row = dict(
            mode=mode,
            seed=seed,
            sites=4000,
            taxa=6,
            generating_frequencies=generating.base_frequencies.tolist(),
            generating_rates=(
                generating.exchangeabilities / generating.exchangeabilities[-1]
            ).tolist(),
        )
        t = time.perf_counter()
        with warnings.catch_warnings(record=True) as caught:
            try:
                fit = toytree.infer.fit_sequence_tree(
                    tree,
                    data,
                    model=starting,
                    fit_parameters=selected,
                    rate_mixture=toytree.infer.SiteRateMixture.discrete_gamma(1)
                    if mixture
                    else None,
                    fit_alpha=mixture is not None,
                    full=True,
                )
                rates = fit["exchangeabilities"] / fit["exchangeabilities"][-1]
                row.update(
                    log_likelihood=fit["log_likelihood"],
                    fitted_frequencies=fit["base_frequencies"].tolist(),
                    fitted_rates=rates.tolist(),
                    fitted_alpha=fit["rate_mixture"].alpha,
                    frequency_mae=float(
                        np.abs(
                            fit["base_frequencies"] - generating.base_frequencies
                        ).mean()
                    ),
                    rate_mae=float(np.abs(rates - row["generating_rates"]).mean()),
                    length_mae=float(
                        np.mean(
                            [
                                abs(a.dist - b.dist)
                                for a, b in zip(tree[:-1], fit["tree"][:-1])
                            ]
                        )
                    ),
                    solver=fit["solver"],
                )
            except Exception as exc:
                row["failure"] = str(exc)
        row.update(
            seconds=time.perf_counter() - t, warnings=[str(w.message) for w in caught]
        )
        rows.append(row)
Path(__file__).with_name("study.json").write_text(json.dumps(rows, indent=2) + "\n")
print(len(rows), "fits;", sum("failure" in r for r in rows), "failures")

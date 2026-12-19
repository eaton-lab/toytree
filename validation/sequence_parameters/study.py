"""Reproducible multi-seed estimation, without exact-recovery claims."""

import json
from pathlib import Path
import time
import warnings
import toytree
from toytree.infer import NucleotideModel, fit_sequence_tree
from toytree.pcm import simulate_sequence_alignment

rows = []
tree = toytree.tree("((a:.1,b:.2):.15,c:.3,d:.2);")
for name in ("K80", "HKY85"):
    for seed in (12, 24, 48):
        for sites in (500, 5000):
            kwargs = (
                {} if name == "K80" else {"base_frequencies": [0.35, 0.15, 0.2, 0.3]}
            )
            generating = NucleotideModel(name, kappa=4, **kwargs)
            starting = NucleotideModel(
                name,
                kappa=1.5,
                **({} if name == "K80" else {"base_frequencies": [0.25] * 4}),
            )
            selected = ("kappa",) if name == "K80" else ("kappa", "base_frequencies")
            alignment = simulate_sequence_alignment(
                tree, nsites=sites, seed=seed, model=generating, return_type="alignment"
            )
            started = time.perf_counter()
            row = dict(
                model=name,
                seed=seed,
                sites=sites,
                true_kappa=4,
                true_frequencies=generating.base_frequencies.tolist(),
            )
            try:
                with warnings.catch_warnings(record=True) as captured:
                    fit = fit_sequence_tree(
                        tree,
                        alignment,
                        model=starting,
                        fit_parameters=selected,
                        full=True,
                    )
                row.update(
                    kappa=fit["parameters"].loc["kappa", "fitted"],
                    frequencies=fit["base_frequencies"].tolist(),
                    likelihood_gain=fit["log_likelihood"]
                    - fit["initial_log_likelihood"],
                    solver=fit["solver"],
                    warnings=[str(w.message) for w in captured],
                )
            except Exception as exc:
                row["failure"] = str(exc)
            row["seconds"] = time.perf_counter() - started
            rows.append(row)
Path(__file__).with_name("study.json").write_text(json.dumps(rows, indent=2) + "\n")

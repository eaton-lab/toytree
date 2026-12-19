"""Reproducible clock / nonclock / perturbed-distance recovery study."""

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

import toytree


def run():
    """Save all fits and print aggregate recovery statistics."""
    rows = []
    for seed in range(20):
        truth = toytree.rtree.unittree(ntips=10, seed=seed)
        for scenario in ["clock", "nonclock", "perturbed"]:
            source = truth.copy()
            rng = np.random.default_rng(seed + 500)
            if scenario != "clock":
                for node in source:
                    if node.up is not None:
                        node._dist *= rng.lognormal(0, 0.5)
                source._update()
            matrix = source.distance.get_tip_distance_matrix(df=True)
            if scenario == "perturbed":
                noise = rng.lognormal(0, 0.15, matrix.shape)
                matrix *= (noise + noise.T) / 2
            for method in ["matrix_to_nj", "matrix_to_bionj", "matrix_to_upgma"]:
                with warnings.catch_warnings(record=True) as alerts:
                    result = getattr(toytree.infer, method)(matrix)
                diagnostics = toytree.infer.distance_tree_diagnostics(result, matrix)
                rows.append(
                    dict(
                        seed=seed,
                        scenario=scenario,
                        method=method,
                        rf=float(source.distance.get_treedist_rf(result)),
                        rmse=diagnostics["rmse"],
                        negatives=diagnostics["negative_edge_count"],
                        warnings=len(alerts),
                    )
                )
    path = Path(__file__).with_name("results.json")
    path.write_text(json.dumps(rows, indent=2) + "\n")
    print(
        pd.DataFrame(rows)
        .groupby(["scenario", "method"])[["rf", "rmse", "negatives"]]
        .mean()
        .to_string()
    )


if __name__ == "__main__":
    run()

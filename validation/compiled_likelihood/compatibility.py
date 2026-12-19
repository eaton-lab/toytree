"""Verify endpoint compatibility independently of timed evaluation routing."""

import json
from pathlib import Path

import numpy as np

import toytree

base = Path(__file__).resolve().parent / "results"
checks = []
for dataset, start, budget in (
    ("woodmouse", "distance", "small"),
    ("laurasiatherian", "73", "large"),
):
    prefix = f"{dataset}-{start}-{budget}"
    reference = json.loads((base / f"{prefix}-reference-0.json").read_text())
    expected = toytree.tree(reference["tree"]).distance.get_tip_distance_matrix(df=True)
    for mode in ("reference", "batch", "combined"):
        for rep in range(3):
            result = json.loads((base / f"{prefix}-{mode}-{rep}.json").read_text())
            for key in (
                "status",
                "stop",
                "complete",
                "topology_id",
                "proposals",
                "full_refits",
            ):
                assert result[key] == reference[key], (mode, rep, key)
            actual = toytree.tree(result["tree"]).distance.get_tip_distance_matrix(
                df=True
            )
            actual = actual.loc[expected.index, expected.columns].to_numpy()
            np.testing.assert_allclose(actual, expected.to_numpy(), rtol=0, atol=1e-7)
            for key in ("score", "frequencies", "exchangeabilities"):
                np.testing.assert_allclose(
                    result[key], reference[key], rtol=0, atol=1e-7
                )
            checks.append(
                dict(
                    dataset=dataset,
                    mode=mode,
                    repetition=rep,
                    max_path_difference=float(
                        np.max(np.abs(actual - expected.to_numpy()))
                    ),
                    score_difference=abs(result["score"] - reference["score"]),
                )
            )
(base / "compatibility.json").write_text(json.dumps(checks, indent=2))

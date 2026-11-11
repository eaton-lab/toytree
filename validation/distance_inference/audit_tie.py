"""Audit the complementary final-four BIONJ tie in reference fixture 7.

A small independent array calculation records both double-precision and
ape-style single-precision Q choices. This is diagnostic, not a tree builder.
"""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def trace(matrix, dtype):
    """Record BIONJ joins with ape's retained-index convention."""
    distance = np.array(matrix, dtype=dtype)
    variance = distance.copy()
    groups = [[i] for i in range(len(distance))]
    records = []
    while len(groups) > 3:
        n = len(groups)
        sums = np.array([sum(row, dtype(0)) for row in distance], dtype=dtype)
        scores = []
        for i in range(n):
            for j in range(i):
                scores.append(
                    (i, j, dtype(dtype(n - 2) * distance[i, j] - sums[i] - sums[j]))
                )
        tolerance = (
            1e-6
            if dtype == np.float32
            else 32 * np.finfo(float).eps * float(distance.max())
        )
        best = np.inf
        for i, j, q in scores:
            if q < best - tolerance:
                a, b, best = i, j, q
        records.append(
            dict(
                n=n,
                pair=[groups[a], groups[b]],
                scores=[
                    dict(pair=[groups[i], groups[j]], q=float(q)) for i, j, q in scores
                ],
            )
        )
        la = dtype(0.5 * (distance[a, b] + (sums[a] - sums[b]) / (n - 2)))
        lb = dtype(0.5 * (distance[b, a] + (sums[b] - sums[a]) / (n - 2)))
        keep = [k for k in range(n) if k not in (a, b)]
        contrast = sum((variance[b, k] - variance[a, k] for k in keep), dtype(0))
        weight = (
            dtype(np.clip(0.5 + contrast / (2 * (n - 2) * variance[a, b]), 0, 1))
            if variance[a, b]
            else dtype(0.5)
        )
        newd, newv = distance.copy(), variance.copy()
        for k in keep:
            newd[a, k] = newd[k, a] = weight * (distance[a, k] - la) + (1 - weight) * (
                distance[b, k] - lb
            )
            newv[a, k] = newv[k, a] = (
                weight * variance[a, k]
                + (1 - weight) * variance[b, k]
                - weight * (1 - weight) * variance[a, b]
            )
        groups[a] = sorted(groups[a] + groups[b])
        retained = [k for k in range(n) if k != b]
        groups = [groups[k] for k in retained]
        distance = newd[np.ix_(retained, retained)]
        variance = newv[np.ix_(retained, retained)]
    return records


if __name__ == "__main__":
    matrix = json.loads((HERE / "references.json").read_text())["cases"][7]["matrix"]
    result = {
        name: trace(matrix, dtype)
        for name, dtype in [("float64", np.float64), ("float32", np.float32)]
    }
    (HERE / "tie-audit.json").write_text(json.dumps(result, indent=2) + "\n")
    for name, rows in result.items():
        print(name, [(r["n"], r["pair"]) for r in rows])

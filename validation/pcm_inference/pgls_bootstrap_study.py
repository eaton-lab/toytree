"""Exploratory bootstrap coverage; failures retained, no calibration claim."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.pcm_inference.pgls_study import covariance


def run(rep):
    """Simulate a dataset and assess refitted percentile intervals."""
    rng = np.random.default_rng(91200 + rep)
    tree = toytree.rtree.unittree(32, seed=rep + 100)
    V = covariance(tree)
    x = np.linalg.cholesky(V) @ rng.normal(size=32)
    x = (x - x.mean()) / x.std()
    truth = np.array([0.3, 0.8])
    y = (
        0.3
        + 0.8 * x
        + np.linalg.cholesky(0.5 * (0.6 * V + 0.4 * np.diag(np.diag(V))))
        @ rng.normal(size=32)
    )
    d = pd.DataFrame({"x": x, "y": y}, index=tree.get_tip_labels())
    try:
        f = tree.pcm.pgls("y~x", d)
        b = f.bootstrap(199, seed=92000 + rep)
        ci = b["intervals"]
        return dict(
            rep=rep,
            complete=b["complete"],
            failed=int((~b["replicates"].success).sum()),
            covered=None
            if ci is None
            else ((ci.lower <= truth) & (truth <= ci.upper)).tolist(),
        )
    except Exception as exc:
        return dict(rep=rep, complete=False, error=str(exc))


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as p:
        records = list(p.map(run, range(50)))
    good = [r["covered"] for r in records if r["complete"]]
    Path("validation/pcm_inference/results-pgls-bootstrap.json").write_text(
        json.dumps(
            dict(
                design="50 datasets, 199 parametric refits each; exploratory",
                coverage=np.mean(good, axis=0).tolist(),
                records=records,
            ),
            indent=2,
        )
        + "\n"
    )

"""Small prior-predictive SBC screen; not a confirmatory calibration study."""

import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

import toytree
from validation.pcm_inference.pgls_study import covariance


def run(rep):
    """Simulate one prior-predictive dataset and retain every chain outcome."""
    import torch

    torch.set_num_threads(1)
    rng = np.random.default_rng(94000 + rep)
    tree = toytree.rtree.unittree(12, seed=81)
    X = np.column_stack((np.ones(12), np.linspace(-1, 1, 12)))
    beta = rng.normal(size=2)
    sigma = abs(rng.normal())
    lam = rng.uniform()
    V = covariance(tree)
    C = sigma**2 * (lam * V + (1 - lam) * np.diag(np.diag(V)))
    y = X @ beta + np.linalg.cholesky(C) @ rng.normal(size=12)
    data = pd.DataFrame({"x": X[:, 1], "y": y}, index=tree.get_tip_labels())
    try:
        f = tree.pcm.pgls_bayesian(
            "y~x",
            data,
            beta_scale=1,
            sigma_scale=1,
            num_chains=2,
            num_samples=300,
            warmup_steps=200,
            seed=95000 + rep,
        )
        truth = np.r_[beta, sigma, lam]
        draws = np.column_stack(
            (
                f.draws["beta"].reshape(-1, 2),
                f.draws["sigma"].ravel(),
                f.draws["lambda"].ravel(),
            )
        )
        return dict(
            rep=rep,
            truth=truth.tolist(),
            complete=f.complete,
            converged=f.converged,
            posterior_quantile=(draws < truth).mean(0).tolist() if f.complete else None,
            diagnostics=f.diagnostics.to_dict(orient="records"),
            chains=f.sampler.chains.to_dict(orient="records"),
        )
    except Exception as exc:
        return dict(rep=rep, complete=False, error=str(exc))


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        records = list(pool.map(run, range(12)))
    Path("validation/pcm_inference/results-pgls-bayesian-sbc.json").write_text(
        json.dumps(
            dict(
                design=(
                    "12 prior-predictive datasets; 2 chains, 200 warmup, "
                    "300 retained each; exploratory ranks retain autocorrelation"
                ),
                records=records,
            ),
            indent=2,
            default=str,
        )
        + "\n"
    )

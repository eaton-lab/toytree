"""Independent integration of beta-marginalized Bayesian PGLS posterior.

Normal coefficient priors permit exact integration over beta. Gauss-Legendre
quadrature integrates sigma in (0, 6) and lambda in (0, 1); HalfNormal(1)
prior mass beyond sigma=6 is below 2e-9. Compare two resolutions explicitly.
"""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.special import logsumexp
from scipy.stats import beta as beta_distribution
from scipy.stats import halfnorm

from validation.pcm_inference.pgls_example import example
from validation.pcm_inference.pgls_study import covariance


def integrate(order=80, lambda_prior=(1, 1)):
    """Integrate covariance parameters after marginalizing coefficients."""
    tree, data = example()
    V = covariance(tree)
    X = np.column_stack((np.ones(len(data)), data.log_mass))
    y = data.log_rate.to_numpy()
    nodes, weights = np.polynomial.legendre.leggauss(order)
    lambdas = (nodes + 1) / 2
    lw = weights / 2
    sigmas = (nodes + 1) * 3
    sw = weights * 3
    rows = []
    logs = []
    for lam, wlam in zip(lambdas, lw):
        K = lam * V + (1 - lam) * np.diag(np.diag(V))
        for sd, wsd in zip(sigmas, sw):
            total = sd**2 * K + 4 * X @ X.T
            cf = cho_factor(total, lower=True)
            sol = cho_solve(cf, np.column_stack((y, X)))
            ll = -0.5 * (
                len(y) * np.log(2 * np.pi)
                + 2 * np.log(np.diag(cf[0])).sum()
                + y @ sol[:, 0]
            )
            mean = 4 * X.T @ sol[:, 0]
            variance = np.diag(4 * np.eye(2) - 16 * X.T @ sol[:, 1:])
            rows.append(np.r_[mean, sd, lam, variance + mean**2, sd**2, lam**2])
            logs.append(
                ll
                + halfnorm.logpdf(sd)
                + beta_distribution.logpdf(lam, *lambda_prior)
                + np.log(wlam * wsd)
            )
    w = np.exp(np.array(logs) - logsumexp(logs))
    mom = w @ np.array(rows)
    return dict(mean=mom[:4].tolist(), sd=np.sqrt(mom[4:] - mom[:4] ** 2).tolist())


if __name__ == "__main__":
    coarse = integrate(60)
    fine = integrate(100)
    sensitivity = integrate(100, (2, 2))
    result = dict(
        parameters=["Intercept", "log_mass", "sigma", "lambda"],
        order60=coarse,
        order100=fine,
        lambda_beta22=sensitivity,
        max_mean_resolution_change=float(
            np.max(abs(np.array(coarse["mean"]) - fine["mean"]))
        ),
    )
    Path("validation/pcm_inference/results-pgls-quadrature.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(result, flush=True)

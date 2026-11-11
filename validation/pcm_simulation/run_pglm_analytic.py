#!/usr/bin/env python
"""Independent distribution checks of the public latent PGLM generator.

The reference builds covariance by shared branch paths, evaluates observation
CDFs using SciPy distributions, and integrates over the latent Gaussian using
quadrature. No production simulation, family, covariance, or fitting helper is
used to construct a reference. Randomized probability integral transforms test
conditional distributions, independence across responses, and independence of
observation noise from latent variation.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.integrate import quad
from scipy.special import expit
from scipy.stats import beta, binom, chi2, gamma, nbinom, norm, poisson

import toytree

BASE_SEED = 20260919
FAMILY_ERROR = 1e-6
# This upper bound exceeds the actual total comparisons across all eight cases.
TAIL = FAMILY_ERROR / (2 * 2000)
TREE = "((a:0.2,b:0.7)ancestor:0.35,c:1.1)root;"
CASES = {
    "binomial_logit": dict(family="binomial", link="logit", sigma2=0.6, lambda_=0.8),
    "bernoulli_zero_edge": dict(
        family="bernoulli",
        link="logit",
        sigma2=0.6,
        lambda_=1.0,
        newick="(a:0,b:0.7,c:1.1)root;",
    ),
    "poisson_log": dict(family="poisson", link="log", sigma2=0.6, lambda_=0.8),
    "negative_binomial_log": dict(
        family="negative_binomial",
        link="log",
        family_params={"alpha": 0.7},
        sigma2=0.6,
        lambda_=0.8,
    ),
    "gamma_log": dict(
        family="gamma",
        link="log",
        family_params={"dispersion": 0.4},
        sigma2=0.6,
        lambda_=0.8,
    ),
    "beta_logit": dict(
        family="beta",
        link="logit",
        family_params={"phi": 12.0},
        sigma2=0.6,
        lambda_=0.8,
    ),
    "gamma_inverse": dict(
        family="gamma",
        link="inverse",
        family_params={"dispersion": 0.4},
        sigma2=0.0,
        lambda_=1.0,
    ),
    "poisson_zero_latent": dict(family="poisson", link="log", sigma2=0.0, lambda_=0.0),
}


def gaussian_reference(name):
    """Calculate fixed effects and covariance from independent shared paths."""
    case = CASES[name]
    tree = toytree.tree(case.get("newick", TREE))
    paths = [
        set(node.iter_ancestors(include_self=True)) - {tree.treenode}
        for node in tree[: tree.ntips]
    ]
    height = max(sum(node.dist for node in path) for path in paths)
    shared = np.array(
        [[sum(node.dist for node in p & q) / height for q in paths] for p in paths]
    )
    covariance = case["sigma2"] * (
        case["lambda_"] * shared + (1 - case["lambda_"]) * np.diag(np.diag(shared))
    )
    # The predictor table is deliberately reordered before calling the API.
    predictor = np.array([-0.7, 0.2, 1.1])
    mean = (1.5 if case["link"] == "inverse" else 0.3) + 0.4 * predictor
    return tree, mean, covariance


def inverse_link(eta, link):
    """Independent link implementation, without clipping reference values."""
    return (
        expit(eta) if link == "logit" else (np.exp(eta) if link == "log" else 1 / eta)
    )


def observation_cdf(y, mu, case):
    """Evaluate the specified conditional observation distribution."""
    family = case["family"]
    parameters = case.get("family_params", {})
    if family in {"binomial", "bernoulli"}:
        return binom.cdf(y, 1, mu)
    if family == "poisson":
        return poisson.cdf(y, mu)
    if family == "negative_binomial":
        alpha = parameters["alpha"]
        return nbinom.cdf(y, 1 / alpha, 1 / (1 + alpha * mu))
    if family == "gamma":
        dispersion = parameters["dispersion"]
        return gamma.cdf(y, 1 / dispersion, scale=dispersion * mu)
    phi = parameters["phi"]
    return beta.cdf(y, phi * mu, phi * (1 - mu))


def sample_case(name, nreplicates=3000, seed=BASE_SEED):
    """Return public API draws in response, eta, mu column order."""
    case = CASES[name]
    tree, _, _ = gaussian_reference(name)
    data = pd.DataFrame({"x": [-0.7, 0.2, 1.1]}, index=tree.get_tip_labels()).iloc[::-1]
    arguments = {k: v for k, v in case.items() if k != "newick"}
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.ntips, 3))
    for idx in range(nreplicates):
        frame = tree.pcm.simulate_pglm_trait(
            "y ~ x",
            betas={"Intercept": 1.5 if case["link"] == "inverse" else 0.3, "x": 0.4},
            data=data,
            return_latent=True,
            seed=rng,
            **arguments,
        )
        samples[idx] = frame.loc[tree.get_tip_labels(), ["y", "eta", "mu"]]
    return samples


def score_case(name, samples):
    """Score saved complete realizations using prespecified sampling bounds."""
    case = CASES[name]
    _, mean, covariance = gaussian_reference(name)
    samples = np.asarray(samples)
    n, ntips, _ = samples.shape
    y, eta, returned_mu = (samples[:, :, idx] for idx in range(3))
    mu = inverse_link(eta, case["link"])
    checks = []

    def deterministic(label, passed, error=0.0):
        checks.append(
            dict(
                check=label,
                passed=bool(passed),
                error=float(error),
                kind="deterministic",
            )
        )

    def probability(label, flags, probability, error=0.0):
        count = int(np.count_nonzero(flags))
        low = int(binom.ppf(TAIL, n, max(0.0, probability - error)))
        high = int(binom.ppf(1 - TAIL, n, min(1.0, probability + error)))
        checks.append(
            dict(
                check=label,
                passed=bool(low <= count <= high),
                count=count,
                expected_probability=float(probability),
                integration_error=float(error),
                bounds=[low, high],
                kind="statistical",
            )
        )

    deterministic("finite outputs", np.isfinite(samples).all())
    deterministic(
        "inverse link",
        np.allclose(mu, returned_mu, rtol=2e-14, atol=2e-14),
        np.max(abs(mu - returned_mu)),
    )
    discrete = case["family"] in {
        "binomial",
        "bernoulli",
        "poisson",
        "negative_binomial",
    }
    if discrete:
        deterministic(
            "integer nonnegative responses", np.all((y >= 0) & (y == np.floor(y)))
        )
    elif case["family"] == "beta":
        deterministic("proportion support", np.all((y > 0) & (y < 1)))
    else:
        deterministic("positive support", np.all(y > 0))

    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    positive = eigenvalues > 1e-14
    centered = eta - mean
    if np.any(~positive):
        residual = centered @ eigenvectors[:, ~positive]
        deterministic(
            "deterministic latent directions",
            np.max(abs(residual)) < 1e-13,
            np.max(abs(residual)),
        )
    z = (centered @ eigenvectors[:, positive]) / np.sqrt(eigenvalues[positive])
    # Coordinate and pairwise sum/difference projections detect covariance bugs.
    projections = [z[:, j] for j in range(z.shape[1])]
    for i in range(z.shape[1]):
        for j in range(i):
            projections.extend(
                [(z[:, i] + z[:, j]) / np.sqrt(2), (z[:, i] - z[:, j]) / np.sqrt(2)]
            )
    for idx, values in enumerate(projections):
        value = float(values.mean())
        bound = float(norm.ppf(1 - TAIL) / np.sqrt(n))
        checks.append(
            dict(
                check=f"latent mean projection {idx}",
                passed=abs(value) <= bound,
                observed=value,
                bounds=[-bound, bound],
                kind="statistical",
            )
        )
        square = float(values @ values)
        bounds = chi2.ppf([TAIL, 1 - TAIL], n).tolist()
        checks.append(
            dict(
                check=f"latent second moment projection {idx}",
                passed=bounds[0] <= square <= bounds[1],
                observed=square,
                bounds=bounds,
                kind="statistical",
            )
        )
        for cutoff in [-1.0, 0.0, 1.0]:
            probability(
                f"latent projection {idx} CDF {cutoff}",
                values <= cutoff,
                norm.cdf(cutoff),
            )
    if z.shape[1]:
        probability(
            "joint Gaussian radius",
            np.sum(z * z, axis=1) <= chi2.ppf(0.5, z.shape[1]),
            0.5,
        )

    # Randomization makes discrete PITs uniform too, with independent audit RNG.
    upper = observation_cdf(y, mu, case)
    lower = observation_cdf(y - 1, mu, case) if discrete else upper
    uniform = np.random.default_rng(BASE_SEED + list(CASES).index(name)).random(y.shape)
    pit = lower + uniform * (upper - lower) if discrete else upper
    for tip in range(ntips):
        for cutoff in [0.1, 0.25, 0.5, 0.75, 0.9]:
            probability(
                f"conditional PIT tip {tip} cutoff {cutoff}",
                pit[:, tip] <= cutoff,
                cutoff,
            )
        for latent in range(z.shape[1]):
            probability(
                f"observation/latent independence {tip}:{latent}",
                (pit[:, tip] <= 0.5) & (z[:, latent] <= 0),
                0.25,
            )
        for other in range(tip):
            probability(
                f"conditional observation independence {tip}:{other}",
                (pit[:, tip] <= 0.5) & (pit[:, other] <= 0.5),
                0.25,
            )

        # Marginal probabilities verify the complete latent-to-observation path.
        cutoffs = (
            [0, 2, 5]
            if discrete
            else ([0.2, 0.5, 0.8] if case["family"] == "beta" else [0.5, 1.5, 3.0])
        )
        for cutoff in cutoffs:
            variance = covariance[tip, tip]
            if variance == 0:
                target = float(
                    observation_cdf(cutoff, inverse_link(mean[tip], case["link"]), case)
                )
                error = 0.0
            else:
                target, error = quad(
                    lambda value: float(
                        observation_cdf(
                            cutoff,
                            inverse_link(
                                mean[tip] + np.sqrt(variance) * value, case["link"]
                            ),
                            case,
                        )
                    )
                    * norm.pdf(value),
                    -10,
                    10,
                    epsabs=1e-11,
                    epsrel=1e-11,
                )
                error += 2 * norm.sf(10)
            probability(
                f"integrated response CDF {tip}:{cutoff}",
                y[:, tip] <= cutoff,
                target,
                error,
            )

    return dict(
        case=name,
        nreplicates=n,
        passed=all(c["passed"] for c in checks),
        checks=checks,
        expected_eta=mean.tolist(),
        expected_covariance=covariance.tolist(),
        observed_eta=eta.mean(axis=0).tolist(),
        observed_covariance=np.cov(eta, rowvar=False).tolist(),
    )


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Combine public sampling and independent scoring for one fixed scenario."""
    return score_case(name, sample_case(name, nreplicates, seed))


def main():
    """Run selected analytic scenarios and write compact reproducible evidence."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["quick", "confirmation"], default="quick")
    parser.add_argument("--case", choices=CASES, action="append")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    nreplicates = 3000 if args.mode == "quick" else 20000
    started = time.time()
    streams = np.random.SeedSequence(BASE_SEED).spawn(len(CASES))
    results = [
        check_case(
            name,
            nreplicates,
            int(streams[list(CASES).index(name)].generate_state(1)[0]),
        )
        for name in args.case or CASES
    ]
    root = Path(__file__).resolve().parents[2]
    sources = [
        Path(__file__).resolve(),
        root / "toytree/pcm/src/simulation/sim_pglm.py",
        root / "toytree/pcm/src/simulation/_regression_sim_shared.py",
        root / "toytree/pcm/src/simulation/sim_continuous.py",
        root / "toytree/pcm/src/regression/_glm_families.py",
    ]
    report = dict(
        mode=args.mode,
        base_seed=BASE_SEED,
        family_error=FAMILY_ERROR,
        comparison_upper_bound=2000,
        scenarios=CASES,
        passed=all(r["passed"] for r in results),
        results=results,
        elapsed_seconds=time.time() - started,
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            toytree=toytree.__version__,
        ),
        source_sha256={
            str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sources
            if p.exists()
        },
    )
    if args.output:
        args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(
        json.dumps(
            dict(
                passed=report["passed"],
                realizations=nreplicates * len(results),
                checks=sum(len(r["checks"]) for r in results),
                elapsed_seconds=report["elapsed_seconds"],
            )
        )
    )
    raise SystemExit(0 if report["passed"] else 1)


if __name__ == "__main__":
    main()

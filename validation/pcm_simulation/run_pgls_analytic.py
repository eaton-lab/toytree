#!/usr/bin/env python
"""Independent public PGLS generator checks using shared ancestral paths.

No production covariance, lambda-transformation, simulation, or fitting kernels
are used to construct the reference. Fixed-effects expectations are written
explicitly, independently of the production Patsy design builder.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.stats import binom, chi2, norm

import toytree

BASE_SEED = 20260917
FAMILY_ERROR = 1e-6
BALANCED = "((a:0.5,b:0.5)left:0.5,(c:0.5,d:0.5)right:0.5)root;"
CASES = {
    "balanced_partial": dict(newick=BALANCED, lambda_=0.7, sigma2=0.4),
    "nonultrametric": dict(
        newick="((a:0.2,b:0.7)ancestor:0.35,c:1.1)root;", lambda_=1.0, sigma2=0.7
    ),
    "independent_residuals": dict(newick=BALANCED, lambda_=0.0, sigma2=0.7),
    "polytomy_zero_tip": dict(
        newick="(a:0,b:0.3,c:1,d:2)root;", lambda_=1.0, sigma2=0.7
    ),
    "categorical_filtered": dict(
        newick=BALANCED, lambda_=0.7, sigma2=0.4, drop="b", categorical=True
    ),
    "maximum_lambda": dict(newick=BALANCED, lambda_=2.0, sigma2=0.7),
    "deterministic_mean": dict(
        newick=BALANCED, lambda_=0.7, sigma2=0.0, categorical=True
    ),
}
REPO = Path(__file__).resolve().parents[2]
SOURCE_PATHS = [
    Path(__file__),
    REPO / "toytree/pcm/src/simulation/sim_pgls.py",
    REPO / "toytree/pcm/src/simulation/_regression_sim_shared.py",
    REPO / "toytree/pcm/src/simulation/sim_continuous.py",
    REPO / "toytree/pcm/src/_shared/continuous.py",
    REPO / "toytree/pcm/src/_shared/validation.py",
    REPO / "toytree/pcm/src/signal/phylosignal_lambda.py",
    REPO / "toytree/pcm/src/regression/pgls.py",
]


def inputs(name):
    """Make fixed predictors; deliberately reverse the supplied table order."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    labels = tree.get_tip_labels()
    data = pd.DataFrame({"x": np.linspace(-0.8, 1.1, tree.ntips)}, index=labels)
    data["group"] = pd.Categorical(
        ["A" if i % 2 == 0 else "B" for i in range(tree.ntips)], categories=["A", "B"]
    )
    # Data overrides an intentionally incorrect stored predictor.
    tree.set_node_data("x", {label: 99.0 for label in labels}, inplace=True)
    if "drop" in case:
        data.loc[case["drop"], "x"] = np.nan
    formula = "y ~ x"
    betas = {"Intercept": 0.5, "x": 1.2}
    if case.get("categorical"):
        formula += " + C(group)"
        betas["C(group)[T.B]"] = -0.4
    return (
        tree,
        data.iloc[::-1],
        dict(
            formula=formula, betas=betas, lambda_=case["lambda_"], sigma2=case["sigma2"]
        ),
    )


def reference(name):
    """Return retained labels, explicit means, and shared-path covariance."""
    case = CASES[name]
    tree, data, _ = inputs(name)
    labels = [
        label for label in tree.get_tip_labels() if pd.notna(data.loc[label, "x"])
    ]
    paths = {}
    for node in tree[: tree.ntips]:
        paths[node.name] = {
            ancestor.idx: ancestor.dist
            for ancestor in node.iter_ancestors(include_self=True)
            if not ancestor.is_root()
        }
    # Root normalization uses the longest root-to-tip distance, independently
    # of node heights or the production scale-to-root-height transformation.
    height = max(sum(path.values()) for path in paths.values())
    covariance = np.empty((len(labels), len(labels)))
    for i, first in enumerate(labels):
        for j, second in enumerate(labels):
            shared = sum(
                paths[first][idx] for idx in paths[first].keys() & paths[second].keys()
            )
            covariance[i, j] = case["sigma2"] * shared / height
            if i != j:
                covariance[i, j] *= case["lambda_"]
    mean = 0.5 + 1.2 * data.loc[labels, "x"].to_numpy()
    if case.get("categorical"):
        mean -= 0.4 * (data.loc[labels, "group"] == "B").to_numpy()
    return labels, mean, covariance


def sample_case(name, nreplicates=3000, seed=BASE_SEED):
    """Sample the complete public formula-to-response path in fixed tip order."""
    tree, data, kwargs = inputs(name)
    labels, _, _ = reference(name)
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, len(labels)))
    for i in range(nreplicates):
        result = tree.pcm.simulate_pgls_trait(**kwargs, data=data, seed=rng)
        if list(result.index) != labels or result.name != "y":
            raise AssertionError(
                "Response labels/order/name do not match retained formula rows"
            )
        samples[i] = result.to_numpy()
    return samples


def score_case(name, samples):
    """Test means, covariance projections, Gaussian shape, and joint radius.

    An eigendecomposition of the *independent reference* whitens positive
    variance directions and identifies deterministic directions. Bonferroni
    bounds cover all scenarios and checks, including singular boundaries.
    """
    samples = np.asarray(samples, dtype=float)
    labels, mean, covariance = reference(name)
    if samples.ndim != 2 or samples.shape[1] != len(mean) or len(samples) < 2:
        raise ValueError(
            "samples must have at least two rows and one column per retained tip"
        )
    if not np.isfinite(samples).all():
        raise ValueError("samples must be finite")
    n = len(samples)
    centered = samples - mean
    specs, deterministic = [], []

    def projection(label, values, variance, shape=False):
        if variance < 1e-14:
            deterministic.append((label, float(np.max(np.abs(values)))))
            return
        z = values / np.sqrt(variance)
        specs.extend(
            [
                (label + ":mean", "mean", float(z.mean()), 0.0),
                (label + ":second_moment", "second", float(z @ z), 1.0),
            ]
        )
        if shape:
            for cut in (-2, -1, 0, 1, 2):
                specs.append(
                    (
                        f"{label}:cdf:{cut}",
                        "count",
                        int(np.sum(z <= cut)),
                        float(norm.cdf(cut)),
                    )
                )

    for i in range(len(mean)):
        projection(f"tip:{labels[i]}", centered[:, i], covariance[i, i], shape=True)
    for i, j in itertools.combinations(range(len(mean)), 2):
        for sign in (-1, 1):
            projection(
                f"pair:{i},{j}:{sign}",
                centered[:, i] + sign * centered[:, j],
                covariance[i, i] + covariance[j, j] + 2 * sign * covariance[i, j],
            )
    eigenvalues, eigenvectors = np.linalg.eigh(covariance)
    active = eigenvalues > 1e-14
    z = centered @ eigenvectors[:, active] / np.sqrt(eigenvalues[active])
    for idx in range(z.shape[1]):
        projection(f"whitened:{idx}", z[:, idx], 1.0, shape=True)
    for i, j in itertools.combinations(range(z.shape[1]), 2):
        specs.append(
            (
                f"quadrant:{i},{j}",
                "count",
                int(np.sum((z[:, i] <= 0) & (z[:, j] <= 0))),
                0.25,
            )
        )
    if z.shape[1]:
        radius = np.sum(z * z, axis=1)
        for probability in (0.1, 0.5, 0.9):
            specs.append(
                (
                    f"radius:{probability}",
                    "count",
                    int(np.sum(radius <= chi2.ppf(probability, z.shape[1]))),
                    probability,
                )
            )
    for idx in np.flatnonzero(~active):
        deterministic.append(
            (
                f"null_direction:{idx}",
                float(np.max(np.abs(centered @ eigenvectors[:, idx]))),
            )
        )

    tail = FAMILY_ERROR / (2 * len(CASES) * max(1, len(specs)))
    checks = []
    for label, kind, value, target in specs:
        if kind == "mean":
            bound = norm.isf(tail) / np.sqrt(n)
            lower, upper = -bound, bound
        elif kind == "second":
            lower, upper = chi2.ppf(tail, n), chi2.isf(tail, n)
        else:
            lower, upper = binom.ppf(tail, n, target), binom.isf(tail, n, target)
        checks.append(
            dict(
                check=label,
                observed=value,
                lower=float(lower),
                upper=float(upper),
                passed=bool(lower <= value <= upper),
            )
        )
    tolerance = 2e-12 * (1 + float(np.max(np.abs(samples))))
    deterministic_checks = [
        dict(
            check=label,
            max_absolute_error=error,
            tolerance=tolerance,
            passed=error <= tolerance,
        )
        for label, error in deterministic
    ]
    return dict(
        case=name,
        configuration=CASES[name],
        tip_labels=labels,
        nreplicates=n,
        expected_mean=mean.tolist(),
        empirical_mean=samples.mean(axis=0).tolist(),
        expected_covariance=covariance.tolist(),
        empirical_centered_second_moment=(centered.T @ centered / n).tolist(),
        total_statistical_checks=len(checks),
        per_check_tail_probability=tail,
        checks=checks,
        deterministic_checks=deterministic_checks,
        passed=all(item["passed"] for item in checks + deterministic_checks),
    )


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Combine public sampling and independent scoring for regression tests."""
    start = time.perf_counter()
    result = score_case(name, sample_case(name, nreplicates, seed))
    result.update(seed=seed, seconds=time.perf_counter() - start)
    return result


def main():
    """Write standalone evidence using fixed independent case streams."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nreplicates", type=int, default=20_000)
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("results-pgls-analytic.json"),
    )
    args = parser.parse_args()
    if args.nreplicates < 2 or args.seed < 0:
        parser.error("nreplicates must be >= 2 and seed >= 0")
    results = []
    for name, stream in zip(CASES, np.random.SeedSequence(args.seed).spawn(len(CASES))):
        result = check_case(name, args.nreplicates, int(stream.generate_state(1)[0]))
        results.append(result)
        print(
            f"{name}: passed={result['passed']} ({result['seconds']:.1f}s)", flush=True
        )
    record = dict(
        study="Independent public PGLS simulation validation",
        base_seed=args.seed,
        family_error_probability_bound=FAMILY_ERROR,
        reference=(
            "Explicit formula expectations and shared ancestral paths, "
            "independent of production covariance kernels"
        ),
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            toytree=toytree.__version__,
        ),
        source_sha256={
            str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in SOURCE_PATHS
        },
        results=results,
        passed=all(result["passed"] for result in results),
    )
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

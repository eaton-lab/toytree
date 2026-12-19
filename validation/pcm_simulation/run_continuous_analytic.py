#!/usr/bin/env python
"""Validate public scalar simulation against independent Gaussian tree laws.

Reference branch variances integrate the defining diffusion functions using
quadrature, without calling simulation or fitting kernels. Affine propagation
of independent branch innovations gives the entire node mean/covariance law.
Exact Gaussian, chi-square, and binomial sampling bounds are specified before
simulation and corrected simultaneously across all cases and checks.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy.integrate import quad
from scipy.stats import binom, chi2, norm

import toytree

BASE_SEED = 20260915
FAMILY_ERROR = 1e-6
ASYMMETRIC = "((a:0.2,b:0.7)ancestor:0.35,c:1.1)root;"
POLYTOMY = "(zero:0,short:0.0001,medium:0.7,long:3)root;"
REGIMES = {"a": "fast", "b": "slow", "ancestor": "slow", "c": "quiet"}
CASES = {
    "bm_balanced": dict(
        newick="((a:0.4,b:0.4)left:0.6,(c:0.7,d:0.7)right:0.3)root;",
        model="BM",
        params=0.7,
        root_state=2.0,
    ),
    "bm_nonultrametric": dict(
        newick=ASYMMETRIC,
        model="BM",
        params=0.7,
        root_state=2.0,
    ),
    "bm_polytomy": dict(
        newick=POLYTOMY,
        model="BM",
        params=0.7,
        root_state=2.0,
    ),
    "ou_shifted": dict(
        newick=ASYMMETRIC,
        model="OU",
        params=[0.7, 1.2],
        root_state=5.0,
        optimum=2.0,
    ),
    "ou_polytomy": dict(
        newick=POLYTOMY,
        model="OU",
        params=[0.7, 4.0],
        root_state=2.0,
    ),
    "eb_decelerating": dict(
        newick=ASYMMETRIC,
        model="EB",
        params=[0.7, -0.8],
        root_state=2.0,
    ),
    "eb_accelerating": dict(
        newick=POLYTOMY,
        model="EB",
        params=[0.7, 0.4],
        root_state=2.0,
    ),
    "bm_regimes": dict(
        newick=ASYMMETRIC,
        model="BM",
        root_state=2.0,
        params={"slow": 0.2, "fast": 1.6, "quiet": 0.0},
        regimes=REGIMES,
    ),
    "ou_regimes": dict(
        newick=ASYMMETRIC,
        model="OU",
        root_state=5.0,
        params={"slow": [0.2, 0.8], "fast": [1.6, 0.0], "quiet": [0.0, 1.2]},
        optimum={"slow": 3.0, "fast": -1.0, "quiet": 2.0},
        regimes=REGIMES,
    ),
    "eb_regimes": dict(
        newick=ASYMMETRIC,
        model="EB",
        root_state=2.0,
        params={"slow": [0.2, -0.8], "fast": [1.6, 0.4], "quiet": [0.7, 0.0]},
        regimes=REGIMES,
    ),
}


def branch_law(case, node_name, start, duration):
    """Return a, b, v for X_child = a*X_parent + b + Normal(0, v).

    Integrals use absolute root time for EB and time since entry for OU.
    The model-specific parameter lookup here is separate from production code.
    """
    regime = case.get("regimes", {}).get(node_name)
    params = case["params"]
    if isinstance(params, dict):
        params = params[regime]
    model = case["model"]
    if model == "BM":
        return 1.0, 0.0, params * duration
    sigma2, parameter = params
    if model == "OU":
        optimum = case.get("optimum", case["root_state"])
        if isinstance(optimum, dict):
            optimum = optimum[regime]
        attenuation = math.exp(-parameter * duration)
        variance = quad(
            lambda s: sigma2 * math.exp(-2 * parameter * s),
            0,
            duration,
            epsabs=1e-13,
            epsrel=1e-13,
        )[0]
        return attenuation, optimum * (1 - attenuation), variance
    variance = quad(
        lambda s: sigma2 * math.exp(parameter * s),
        start,
        start + duration,
        epsabs=1e-13,
        epsrel=1e-13,
    )[0]
    return 1.0, 0.0, variance


def gaussian_reference(tree, case):
    """Build the joint law by propagating independent edge-noise loadings."""
    mean = np.zeros(tree.nnodes)
    loading = np.zeros((tree.nnodes, tree.nnodes - 1))
    elapsed = np.zeros(tree.nnodes)
    root = tree.treenode
    mean[root.idx] = case["root_state"]
    edges = []
    for node in root.traverse("preorder"):
        if node.up is None:
            continue
        parent = node.up.idx
        a, b, variance = branch_law(case, node.name, elapsed[parent], node.dist)
        mean[node.idx] = a * mean[parent] + b
        loading[node.idx] = a * loading[parent]
        loading[node.idx, len(edges)] = math.sqrt(variance)
        elapsed[node.idx] = elapsed[parent] + node.dist
        edges.append((node.idx, parent, a, b, variance))
    return mean, loading @ loading.T, edges


def score_samples(tree, case, samples):
    """Check joint Gaussian implications with predeclared simultaneous bounds.

    Projection second moments about the known mean have chi-square laws.
    Node sums/differences check cross-covariance as well as marginal variance.
    Standardized branch innovations must be independent standard normals;
    their quantiles, pairwise quadrants, and joint squared radius test shape.
    """
    n = len(samples)
    mean, covariance, edges = gaussian_reference(tree, case)
    centered = samples - mean
    specs = []
    deterministic = []

    def projection(label, values, variance, shape=False):
        if variance <= 1e-20:
            deterministic.append((label, float(np.max(np.abs(values)))))
            return
        z = values / math.sqrt(variance)
        specs.append((label + ":mean", "mean", float(z.mean()), 0.0))
        specs.append((label + ":second_moment", "second_moment", float(z @ z), 1.0))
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

    for idx in range(tree.nnodes):
        projection(f"node:{idx}", centered[:, idx], covariance[idx, idx])
    stochastic = np.flatnonzero(np.diag(covariance) > 1e-20)
    for i, j in itertools.combinations(stochastic, 2):
        for sign in (-1, 1):
            variance = covariance[i, i] + covariance[j, j] + sign * 2 * covariance[i, j]
            projection(
                f"nodes:{i},{j}:sign:{sign}",
                centered[:, i] + sign * centered[:, j],
                variance,
            )

    innovations = []
    for child, parent, a, b, variance in edges:
        residual = samples[:, child] - a * samples[:, parent] - b
        projection(f"edge:{parent}->{child}", residual, variance, shape=True)
        if variance > 1e-20:
            innovations.append(residual / math.sqrt(variance))
        if tree[child].dist == 0:
            # Zero edges must copy exactly, beyond any numerical tolerance.
            deterministic.append(
                (
                    f"zero_edge:{child}",
                    float(np.max(np.abs(samples[:, child] - samples[:, parent]))),
                )
            )
    deterministic.append(
        (
            "fixed_root",
            float(np.max(np.abs(samples[:, tree.treenode.idx] - case["root_state"]))),
        )
    )
    z = np.column_stack(innovations)
    for i, j in itertools.combinations(range(z.shape[1]), 2):
        specs.append(
            (
                f"innovation_quadrant:{i},{j}",
                "count",
                int(np.sum((z[:, i] <= 0) & (z[:, j] <= 0))),
                0.25,
            )
        )
    radius = np.sum(z * z, axis=1)
    for probability in (0.1, 0.5, 0.9):
        specs.append(
            (
                f"joint_radius:{probability}",
                "count",
                int(np.sum(radius <= chi2.ppf(probability, z.shape[1]))),
                probability,
            )
        )

    tail = FAMILY_ERROR / (2 * len(CASES) * len(specs))
    mean_bound = norm.isf(tail) / math.sqrt(n)
    second_bounds = chi2.ppf(tail, n), chi2.isf(tail, n)
    checks = []
    for label, kind, value, target in specs:
        if kind == "mean":
            lower, upper = -mean_bound, mean_bound
        elif kind == "second_moment":
            lower, upper = second_bounds
        else:
            lower, upper = binom.ppf(tail, n, target), binom.isf(tail, n, target)
        checks.append(
            dict(
                check=label,
                kind=kind,
                observed=value,
                lower=float(lower),
                upper=float(upper),
                passed=bool(lower <= value <= upper),
            )
        )
    # Affine deterministic OU arithmetic can differ at floating-point precision.
    tolerance = 2e-12 * (1 + float(np.max(np.abs(samples))))
    deterministic_checks = [
        dict(
            check=label,
            max_absolute_error=error,
            tolerance=0.0
            if label.startswith(("fixed_root", "zero_edge"))
            else tolerance,
            passed=error
            <= (0.0 if label.startswith(("fixed_root", "zero_edge")) else tolerance),
        )
        for label, error in deterministic
    ]
    empirical_covariance = centered.T @ centered / n
    standardizer = np.sqrt(np.outer(np.diag(covariance), np.diag(covariance)))
    mask = standardizer > 1e-20
    return dict(
        total_statistical_checks=len(checks),
        per_check_tail_probability=tail,
        expected_mean=mean.tolist(),
        empirical_mean=samples.mean(axis=0).tolist(),
        expected_covariance=covariance.tolist(),
        empirical_centered_second_moment=empirical_covariance.tolist(),
        max_standardized_covariance_error=float(
            np.max(
                np.abs(empirical_covariance[mask] - covariance[mask])
                / standardizer[mask]
            )
        ),
        checks=checks,
        deterministic_checks=deterministic_checks,
        passed=all(c["passed"] for c in checks + deterministic_checks),
    )


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Run repeated complete public-API simulations against a fixed reference."""
    start = time.perf_counter()
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    kwargs = {
        key: case[key]
        for key in ("model", "params", "root_state", "optimum")
        if key in case
    }
    if "regimes" in case:
        # Reversed name order deliberately tests labeled alignment, not positions.
        kwargs["regime"] = pd.Series(case["regimes"]).iloc[::-1]
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.nnodes))
    for replicate in range(nreplicates):
        values = tree.pcm.simulate_continuous_trait(**kwargs, seed=rng)
        if list(values.index) != list(range(tree.nnodes)):
            raise AssertionError("Public result did not preserve numeric node indices")
        samples[replicate] = values
    if not np.isfinite(samples).all():
        raise AssertionError("Public simulator returned nonfinite states")
    result = score_samples(tree, case, samples)
    result.update(
        case=name,
        configuration=case,
        node_names=tree.get_node_data("name").tolist(),
        nreplicates=nreplicates,
        seed=seed,
        seconds=time.perf_counter() - start,
    )
    return result


def main():
    """Write compact reproducible evidence; fail if any declared check fails."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nreplicates", type=int, default=20_000)
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("results-continuous-analytic.json"),
    )
    args = parser.parse_args()
    if args.nreplicates < 2 or args.seed < 0:
        parser.error("nreplicates must be at least two and seed must be nonnegative")
    streams = np.random.SeedSequence(args.seed).spawn(len(CASES))
    results = []
    for name, stream in zip(CASES, streams):
        result = check_case(name, args.nreplicates, int(stream.generate_state(1)[0]))
        results.append(result)
        print(
            f"{name}: passed={result['passed']} ({result['seconds']:.1f}s)", flush=True
        )
    root = Path(toytree.__file__).parent.parent
    sources = [
        Path(__file__),
        root / "toytree/pcm/src/simulation/sim_continuous.py",
        root / "toytree/pcm/src/_shared/continuous.py",
        root / "toytree/pcm/src/_shared/validation.py",
    ]
    record = dict(
        study="Independent validation of public scalar continuous simulation",
        base_seed=args.seed,
        family_error_probability_bound=FAMILY_ERROR,
        reference=(
            "Gaussian affine tree law; independent diffusion integrals; "
            "no production simulator/fitter probability kernels"
        ),
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            toytree=toytree.__version__,
        ),
        source_sha256={
            str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sources
        },
        results=results,
        passed=all(result["passed"] for result in results),
    )
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

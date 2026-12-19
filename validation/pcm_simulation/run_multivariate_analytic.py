#!/usr/bin/env python
"""Independent joint Gaussian validation of public multivariate simulation.

OU transition laws solve their defining matrix differential equations using
adaptive integration, independently of the simulator's augmented exponentials.
BM uses shared branch increments; EB integrates each time-dependent diffusion
entry. All-node, cross-trait projections and whitened edge innovations test the
complete simulation path with simultaneous predeclared sampling bounds.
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
from scipy.integrate import quad, solve_ivp
from scipy.stats import binom, chi2, norm

import toytree

BASE_SEED = 20260916
FAMILY_ERROR = 1e-6
ASYMMETRIC = "((a:0.2,b:0.7)ancestor:0.35,c:1.1)root;"
POLYTOMY = "(zero:0,short:0.0001,medium:0.7,long:3)root;"
R = [[1.0, 0.4], [0.4, 0.7]]
REGIMES = {"a": "fast", "b": "slow", "ancestor": "slow", "c": "quiet"}
CASES = {
    "bm_balanced": dict(
        newick="((a:0.4,b:0.4)left:0.6,(c:0.7,d:0.7)right:0.3)root;",
        model="BM",
        params=R,
    ),
    "bm_nonultrametric": dict(newick=ASYMMETRIC, model="BM", params=R),
    "bm_singular_polytomy": dict(
        newick=POLYTOMY, model="BM", params=[[1.0, 1.0], [1.0, 1.0]]
    ),
    "ou_diagonal": dict(
        newick=ASYMMETRIC,
        model="OU",
        params=[R, [[0.8, 0.0], [0.0, 1.5]]],
        optimum_states=[-1.0, 0.5],
    ),
    "ou_coupled_polytomy": dict(
        newick=POLYTOMY,
        model="OU",
        params=[R, [[1.2, -0.5], [0.3, 0.7]]],
        optimum_states=[-1.0, 0.5],
    ),
    "ou_neutral": dict(
        newick=ASYMMETRIC, model="OU", params=[R, [[0.0, 0.0], [0.0, 1.2]]]
    ),
    "eb_mixed": dict(newick=POLYTOMY, model="EB", params=[R, [-0.8, 0.4]]),
    "bm_regimes": dict(
        newick=ASYMMETRIC,
        model="BM",
        regimes=REGIMES,
        params={
            "slow": R,
            "fast": [[1.6, -0.3], [-0.3, 0.8]],
            "quiet": [[0.0, 0.0], [0.0, 0.0]],
        },
    ),
    "ou_regimes": dict(
        newick=ASYMMETRIC,
        model="OU",
        regimes=REGIMES,
        params={
            "slow": [R, [[0.8, 0.0], [0.0, 1.5]]],
            "fast": [R, [[0.0, 0.0], [0.0, 0.0]]],
            "quiet": [[[0.0, 0.0], [0.0, 0.0]], [[1.2, 0.0], [0.0, 0.7]]],
        },
        optimum_states={"slow": [0.0, 1.0], "fast": [-1.0, 0.0], "quiet": [2.0, -1.0]},
    ),
    "eb_regimes": dict(
        newick=ASYMMETRIC,
        model="EB",
        regimes=REGIMES,
        params={
            "slow": [R, [-0.8, -0.3]],
            "fast": [R, [0.4, -0.4]],
            "quiet": [R, [0.0, 0.0]],
        },
    ),
}
for _case in CASES.values():
    _case["root_states"] = [2.0, -0.5]


def branch_law(case, node_name, start, duration):
    """Return transition, shift, covariance from independent diffusion laws."""
    regime = case.get("regimes", {}).get(node_name)
    params = case["params"]
    if isinstance(params, dict):
        params = params[regime]
    d = len(case["root_states"])
    identity = np.eye(d)
    if case["model"] == "BM":
        return identity, np.zeros(d), np.asarray(params) * duration
    rate = np.asarray(params[0])
    if case["model"] == "EB":
        rates = np.asarray(params[1])
        covariance = np.array(
            [
                [
                    quad(
                        lambda t: rate[i, j] * np.exp((rates[i] + rates[j]) * t / 2),
                        start,
                        start + duration,
                        epsabs=1e-12,
                        epsrel=1e-12,
                    )[0]
                    for j in range(d)
                ]
                for i in range(d)
            ]
        )
        return identity, np.zeros(d), covariance
    attraction = np.asarray(params[1])
    optimum = case.get("optimum_states", case["root_states"])
    if isinstance(optimum, dict):
        optimum = optimum[regime]
    optimum = np.asarray(optimum)
    initial = np.concatenate((identity.ravel(), np.zeros(d), np.zeros(d * d)))

    def derivative(_, state):
        trans = state[: d * d].reshape(d, d)
        shift = state[d * d : d * d + d]
        cov = state[d * d + d :].reshape(d, d)
        return np.concatenate(
            (
                (-attraction @ trans).ravel(),
                attraction @ (optimum - shift),
                (rate - attraction @ cov - cov @ attraction.T).ravel(),
            )
        )

    if duration == 0:
        final = initial
    else:
        solution = solve_ivp(
            derivative, (0, duration), initial, method="DOP853", rtol=2e-13, atol=2e-14
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        final = solution.y[:, -1]
    return (
        final[: d * d].reshape(d, d),
        final[d * d : d * d + d],
        final[d * d + d :].reshape(d, d),
    )


def gaussian_reference(tree, case):
    """Propagate independent vector innovations into the full node/trait law."""
    d = len(case["root_states"])
    means = np.zeros((tree.nnodes, d))
    loading = np.zeros((tree.nnodes, d, (tree.nnodes - 1) * d))
    elapsed = np.zeros(tree.nnodes)
    means[tree.treenode.idx] = case["root_states"]
    edges = []
    for node in tree.treenode.traverse("preorder"):
        if node.up is None:
            continue
        parent = node.up.idx
        trans, shift, cov = branch_law(case, node.name, elapsed[parent], node.dist)
        means[node.idx] = trans @ means[parent] + shift
        loading[node.idx] = trans @ loading[parent]
        values, vectors = np.linalg.eigh(cov)
        if values.min() < -1e-12:
            raise AssertionError("Independent covariance is indefinite")
        loading[node.idx, :, len(edges) * d : (len(edges) + 1) * d] = vectors * np.sqrt(
            np.maximum(values, 0)
        )
        elapsed[node.idx] = elapsed[parent] + node.dist
        edges.append((node.idx, parent, trans, shift, cov))
    flat_loading = loading.reshape(tree.nnodes * d, -1)
    return means.ravel(), flat_loading @ flat_loading.T, edges


def score_samples(tree, case, samples):
    """Check joint Gaussian implications with predeclared simultaneous bounds.

    Projection second moments about the known mean have chi-square laws.
    Node sums/differences check cross-covariance as well as marginal variance.
    Standardized branch innovations must be independent standard normals;
    their quantiles, pairwise quadrants, and joint squared radius test shape.
    """
    n = len(samples)
    mean, covariance, edges = gaussian_reference(tree, case)
    samples = samples.reshape(n, -1)
    centered = samples - mean
    specs = []
    deterministic = []
    svd_null_checks = set()
    partial_singular_edges = any(
        np.linalg.eigvalsh(edge[-1]).min() < 1e-14
        and np.linalg.eigvalsh(edge[-1]).max() > 1e-14
        for edge in edges
    )

    def projection(label, values, variance, shape=False, svd_null=False):
        if variance <= 1e-14:
            deterministic.append((label, float(np.max(np.abs(values)))))
            if svd_null:
                svd_null_checks.add(label)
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

    for idx in range(len(mean)):
        projection(f"node:{idx}", centered[:, idx], covariance[idx, idx])
    stochastic = np.flatnonzero(np.diag(covariance) > 1e-20)
    for i, j in itertools.combinations(stochastic, 2):
        for sign in (-1, 1):
            variance = covariance[i, i] + covariance[j, j] + sign * 2 * covariance[i, j]
            projection(
                f"nodes:{i},{j}:sign:{sign}",
                centered[:, i] + sign * centered[:, j],
                variance,
                svd_null=partial_singular_edges,
            )

    innovations = []
    dimension = len(case["root_states"])
    node_samples = samples.reshape(n, tree.nnodes, dimension)
    for child, parent, transition, shift, variance in edges:
        residual = (
            node_samples[:, child] - node_samples[:, parent] @ transition.T - shift
        )
        eigenvalues, vectors = np.linalg.eigh(variance)
        for axis, eigenvalue in enumerate(eigenvalues):
            values = residual @ vectors[:, axis]
            projection(
                f"edge:{parent}->{child}:axis:{axis}",
                values,
                eigenvalue,
                shape=True,
                svd_null=bool(eigenvalues.max() > 1e-14),
            )
            if eigenvalue > 1e-14:
                innovations.append(values / math.sqrt(eigenvalue))
        if tree[child].dist == 0:
            deterministic.append(
                (
                    f"zero_edge:{child}",
                    float(
                        np.max(np.abs(node_samples[:, child] - node_samples[:, parent]))
                    ),
                )
            )
    deterministic.append(
        (
            "fixed_root",
            float(
                np.max(np.abs(node_samples[:, tree.treenode.idx] - case["root_states"]))
            ),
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
    # NumPy's multivariate-normal SVD can introduce O(sqrt(eps)) noise
    # in a null direction of a partially singular covariance. Only those
    # projected relations receive that bound. Purely deterministic affine
    # transitions retain a much tighter integration/roundoff tolerance.
    scale = 1 + float(np.max(np.abs(samples)))
    deterministic_checks = []
    for label, error in deterministic:
        if label.startswith(("fixed_root", "zero_edge")):
            tolerance = 0.0
        elif label in svd_null_checks:
            tolerance = 2e-8 * scale
        else:
            tolerance = 2e-12 * scale
        deterministic_checks.append(
            dict(
                check=label,
                max_absolute_error=error,
                tolerance=tolerance,
                svd_null_direction=label in svd_null_checks,
                passed=error <= tolerance,
            )
        )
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


def sample_case(name, nreplicates=3000, seed=BASE_SEED):
    """Draw complete public results; kept separate so cached arrays can be scored."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    kwargs = {
        key: case[key]
        for key in ("model", "params", "root_states", "optimum_states")
        if key in case
    }
    if "regimes" in case:
        kwargs["regime"] = pd.Series(case["regimes"]).iloc[::-1]
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.nnodes, len(case["root_states"])))
    names = ["z_size", "a_shape"]
    for replicate in range(nreplicates):
        values = tree.pcm.simulate_multivariate_continuous_trait(
            **kwargs, names=names, seed=rng
        )
        if (
            list(values.index) != list(range(tree.nnodes))
            or list(values.columns) != names
        ):
            raise AssertionError("Public result changed node or trait ordering")
        samples[replicate] = values
    if not np.isfinite(samples).all():
        raise AssertionError("Public simulator returned nonfinite states")
    return samples


def score_case(name, samples):
    """Score cached complete simulations without generating new observations."""
    return score_samples(toytree.tree(CASES[name]["newick"]), CASES[name], samples)


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Generate and score one reproducibly seeded complete-tree scenario."""
    start = time.perf_counter()
    samples = sample_case(name, nreplicates, seed)
    tree = toytree.tree(CASES[name]["newick"])
    result = score_samples(tree, CASES[name], samples)
    result.update(
        case=name,
        configuration=CASES[name],
        nreplicates=nreplicates,
        seed=seed,
        seconds=time.perf_counter() - start,
    )
    return result


def main():
    """Write compact provenance and predeclared confirmation results."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nreplicates", type=int, default=20_000)
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("results-multivariate-analytic.json"),
    )
    args = parser.parse_args()
    if args.nreplicates < 2 or args.seed < 0:
        parser.error("nreplicates must be at least two and seed must be nonnegative")
    results = []
    for name, stream in zip(CASES, np.random.SeedSequence(args.seed).spawn(len(CASES))):
        result = check_case(name, args.nreplicates, int(stream.generate_state(1)[0]))
        results.append(result)
        print(
            f"{name}: passed={result['passed']} ({result['seconds']:.1f}s)", flush=True
        )
    root = Path(toytree.__file__).parent.parent
    sources = [
        Path(__file__),
        root / "toytree/pcm/src/simulation/sim_continuous_mvn.py",
        root / "toytree/pcm/src/_shared/continuous.py",
        root / "toytree/pcm/src/_shared/validation.py",
    ]
    record = dict(
        study="Independent public multivariate Gaussian simulation validation",
        base_seed=args.seed,
        family_error_probability_bound=FAMILY_ERROR,
        reference=(
            "Independent OU differential equations and BM/EB diffusion "
            "integrals; full node-and-trait Gaussian law"
        ),
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            toytree=toytree.__version__,
        ),
        source_sha256={
            str(p.resolve().relative_to(root)): hashlib.sha256(
                p.read_bytes()
            ).hexdigest()
            for p in sources
        },
        results=results,
        passed=all(r["passed"] for r in results),
    )
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

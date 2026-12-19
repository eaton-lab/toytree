#!/usr/bin/env python
"""Independent public threshold-generator checks of joint liabilities/categories.

The reference uses shared ancestral branch lengths, Gaussian projection laws,
and one-dimensional conditional-normal quadrature. It never calls production
BM transitions, category assignment, covariance, or inference code.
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
import scipy
from scipy.integrate import quad
from scipy.stats import binom, chi2, norm

import toytree

BASE_SEED = 20260916
FAMILY_ERROR = 1e-6
QUADRATURE_ERROR = 2e-10
CASES = {
    "binary_balanced": dict(
        newick="((a:.4,b:.4)i:.6,(c:.7,d:.7)j:.3)root;",
        thresholds=[0.0],
        root_state=0.3,
        sigma2=0.8,
    ),
    "ordered_nonultrametric": dict(
        newick="((a:.3,b:.5)i:.7,c:1.0)root;",
        thresholds=[-0.4, 0.8],
        root_state=0.3,
        sigma2=0.8,
    ),
    "polytomy_zero_short": dict(
        newick="(a:0,b:.0001,c:.7,d:3)root;",
        thresholds=[0, 0.9],
        root_state=0.0,
        sigma2=1.0,
    ),
    "shifted_scaled": dict(
        newick="((a:.2,b:.7)i:.35,c:1.1)root;",
        thresholds=[-2, 0.5, 3],
        root_state=0.6,
        sigma2=2.25,
    ),
    "shared_zero_edge": dict(
        newick="((a:0,b:.4)i:.6,c:.8)root;",
        thresholds=[-0.5, 0, 0.5, 1],
        root_state=0.2,
        sigma2=0.7,
    ),
    "zero_diffusion": dict(
        newick="((a:.2,b:.7)i:.35,c:1.1)root;",
        thresholds=[-1, 0, 1],
        root_state=0.0,
        sigma2=0.0,
    ),
}
SOURCE_PATHS = [
    "toytree/pcm/src/simulation/sim_discrete_threshold.py",
    "toytree/pcm/src/simulation/sim_continuous.py",
    "toytree/pcm/src/_shared/continuous.py",
    "toytree/pcm/src/_shared/validation.py",
    "toytree/pcm/src/threshold/_threshold_model.py",
    "toytree/pcm/src/_shared/_inference_utils.py",
]


def gaussian_reference(tree, case):
    """Covariance equals diffusion times the length shared by two root paths."""
    paths = []
    for node in tree:
        edges = {}
        while node.up is not None:
            edges[node.idx] = float(node.dist)
            node = node.up
        paths.append(edges)
    covariance = np.array(
        [
            [
                case["sigma2"] * sum(length for idx, length in a.items() if idx in b)
                for b in paths
            ]
            for a in paths
        ]
    )
    return np.full(tree.nnodes, case["root_state"]), covariance


def interval_probability(lower, upper, mean, variance):
    """Probability for a half-open interval, including deterministic values."""
    if variance == 0:
        return float(lower <= mean < upper)
    sd = math.sqrt(variance)
    return float(norm.cdf((upper - mean) / sd) - norm.cdf((lower - mean) / sd))


def rectangle_probability(bounds_a, bounds_b, mean, vi, vj, covariance):
    """Integrate one conditional Gaussian; handle deterministic/perfect pairs.

    QUADRATURE_ERROR is included in probability bounds when scoring. An
    integration error estimate above its declared allowance raises immediately.
    """
    if vi == 0 or vj == 0:
        return interval_probability(*bounds_a, mean, vi) * interval_probability(
            *bounds_b, mean, vj
        )
    si, sj = math.sqrt(vi), math.sqrt(vj)
    rho = covariance / (si * sj)
    ai, bi = (np.asarray(bounds_a) - mean) / si
    aj, bj = (np.asarray(bounds_b) - mean) / sj
    if abs(rho) < 1e-15:
        return float((norm.cdf(bi) - norm.cdf(ai)) * (norm.cdf(bj) - norm.cdf(aj)))
    # Test exact covariance degeneracy before normalization: dividing by two
    # rounded square roots can make the computed correlation slightly > 1.
    if covariance * covariance == vi * vj:
        return float(max(0, norm.cdf(min(bi, bj)) - norm.cdf(max(ai, aj))))
    conditional_sd = math.sqrt(1 - rho * rho)
    # A near-perfect pair has a narrow conditional transition at each finite
    # category boundary. Explicit integration breakpoints prevent quadrature
    # from stepping across that transition and reporting a misleadingly small
    # error. Do not replace near-perfect correlation by exact degeneracy.
    breakpoints = [ai, bi]
    if rho > 0.95:
        for boundary in (aj, bj):
            if np.isfinite(boundary):
                center = boundary / rho
                width = 8 * conditional_sd / rho
                breakpoints.extend(
                    point
                    for point in (center - width, center, center + width)
                    if ai < point < bi
                )
    breakpoints = sorted(set(breakpoints))
    value, error = 0.0, 0.0
    for lower, upper in zip(breakpoints[:-1], breakpoints[1:]):
        piece, piece_error = quad(
            lambda z: norm.pdf(z)
            * (
                norm.cdf((bj - rho * z) / conditional_sd)
                - norm.cdf((aj - rho * z) / conditional_sd)
            ),
            lower,
            upper,
            epsabs=1e-13,
            epsrel=1e-12,
        )
        value += piece
        error += piece_error
    if error > QUADRATURE_ERROR / 10:
        raise ArithmeticError(f"Gaussian rectangle integration error {error}")
    return float(value)


def sample_case(name, nreplicates=3000, seed=BASE_SEED):
    """Return numeric [replicate, node, (category index, liability)] draws."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    # Nonalphabetic labels verify that API labels preserve supplied ordering.
    labels = [f"state-{idx}" for idx in range(len(case["thresholds"]), -1, -1)]
    lookup = {label: idx for idx, label in enumerate(labels)}
    rng = np.random.default_rng(seed)
    samples = np.empty((nreplicates, tree.nnodes, 2))
    kwargs = {key: value for key, value in case.items() if key != "newick"}
    for rep in range(nreplicates):
        frame = tree.pcm.simulate_discrete_threshold_trait(
            **kwargs,
            state_labels=labels,
            name="character",
            seed=rng,
        )
        if list(frame.index) != list(range(tree.nnodes)) or frame.attrs[
            "state_labels"
        ] != tuple(labels):
            raise AssertionError("Public output changed node/category order")
        samples[rep, :, 0] = frame.character.map(lookup)
        samples[rep, :, 1] = frame.character_liability
    return samples


def score_case(name, samples):
    """Score saved public draws without calling either public simulator."""
    case = CASES[name]
    tree = toytree.tree(case["newick"])
    samples = np.asarray(samples)
    if (
        samples.ndim != 3
        or samples.shape[1:] != (tree.nnodes, 2)
        or not np.isfinite(samples).all()
    ):
        raise ValueError("Expected finite [replicate,node,category/liability] samples")
    n = len(samples)
    mean, covariance = gaussian_reference(tree, case)
    states, liabilities = samples[:, :, 0], samples[:, :, 1]
    centered = liabilities - mean
    specs, exact = [], []

    def projection(label, values, variance):
        if variance <= 1e-20:
            exact.append(
                dict(check=label, passed=bool(np.max(np.abs(values)) <= 2e-12))
            )
        else:
            z = values / math.sqrt(variance)
            specs.extend(
                [
                    (label + ":mean", "mean", float(z.mean()), 0),
                    (label + ":second_moment", "second", float(z @ z), 0),
                ]
            )

    for idx in range(tree.nnodes):
        projection(f"node:{idx}", centered[:, idx], covariance[idx, idx])
    for i, j in itertools.combinations(range(tree.nnodes), 2):
        for sign in (-1, 1):
            projection(
                f"pair:{i},{j}:{sign}",
                centered[:, i] + sign * centered[:, j],
                covariance[i, i] + covariance[j, j] + 2 * sign * covariance[i, j],
            )

    innovations = []
    for node in tree[:-1]:
        residual = liabilities[:, node.idx] - liabilities[:, node.up.idx]
        variance = case["sigma2"] * node.dist
        if variance == 0:
            exact.append(
                dict(
                    check=f"deterministic_edge:{node.idx}",
                    passed=bool(np.all(residual == 0)),
                )
            )
        else:
            z = residual / math.sqrt(variance)
            innovations.append(z)
            for cut in (-2, -1, 0, 1, 2):
                specs.append(
                    (
                        f"innovation:{node.idx}:{cut}",
                        "count",
                        int(np.sum(z <= cut)),
                        float(norm.cdf(cut)),
                    )
                )
    if innovations:
        z = np.column_stack(innovations)
        for i, j in itertools.combinations(range(z.shape[1]), 2):
            specs.append(
                (
                    f"independent_edges:{i},{j}",
                    "count",
                    int(np.sum((z[:, i] <= 0) & (z[:, j] <= 0))),
                    0.25,
                )
            )
        for p in (0.1, 0.5, 0.9):
            specs.append(
                (
                    f"joint_radius:{p}",
                    "count",
                    int(np.sum(np.sum(z * z, axis=1) <= chi2.ppf(p, z.shape[1]))),
                    p,
                )
            )
    exact.append(
        dict(
            check="fixed_root",
            passed=bool(
                np.all(liabilities[:, tree.treenode.idx] == case["root_state"])
            ),
        )
    )

    bounds = [-np.inf, *case["thresholds"], np.inf]
    # Independent explicit comparisons, not the production category helper.
    expected_states = np.zeros_like(states)
    for cut in case["thresholds"]:
        expected_states += liabilities >= cut
    exact.append(
        dict(
            check="category_assignment_every_draw",
            passed=bool(np.array_equal(states, expected_states)),
        )
    )
    intervals = list(zip(bounds[:-1], bounds[1:]))
    for idx in range(tree.nnodes):
        for state, interval in enumerate(intervals):
            p = interval_probability(*interval, mean[idx], covariance[idx, idx])
            specs.append(
                (
                    f"category:{idx}:{state}",
                    "count",
                    int(np.sum(states[:, idx] == state)),
                    p,
                )
            )
    for i, j in itertools.combinations(range(tree.nnodes), 2):
        for si, bi in enumerate(intervals):
            for sj, bj in enumerate(intervals):
                p = rectangle_probability(
                    bi,
                    bj,
                    case["root_state"],
                    covariance[i, i],
                    covariance[j, j],
                    covariance[i, j],
                )
                specs.append(
                    (
                        f"joint_category:{i},{j}:{si},{sj}",
                        "count",
                        int(np.sum((states[:, i] == si) & (states[:, j] == sj))),
                        p,
                    )
                )

    tail = FAMILY_ERROR / (2 * len(CASES) * len(specs))
    checks = []
    for label, kind, value, probability in specs:
        if kind == "mean":
            upper = float(norm.isf(tail) / math.sqrt(n))
            lower = -upper
        elif kind == "second":
            lower, upper = float(chi2.ppf(tail, n)), float(chi2.isf(tail, n))
        else:
            # Widen for deterministic quadrature error, never for observed draws.
            lower = float(binom.ppf(tail, n, max(0.0, probability - QUADRATURE_ERROR)))
            upper = float(binom.isf(tail, n, min(1.0, probability + QUADRATURE_ERROR)))
        checks.append(
            dict(
                check=label,
                observed=value,
                lower=lower,
                upper=upper,
                passed=bool(lower <= value <= upper),
            )
        )
    return dict(
        case=name,
        configuration=case,
        nreplicates=n,
        total_statistical_checks=len(checks),
        expected_mean=mean.tolist(),
        empirical_mean=liabilities.mean(axis=0).tolist(),
        expected_covariance=covariance.tolist(),
        empirical_centered_second_moment=(centered.T @ centered / n).tolist(),
        quadrature_probability_allowance=QUADRATURE_ERROR,
        per_check_tail_probability=tail,
        checks=checks,
        deterministic_checks=exact,
        passed=all(c["passed"] for c in checks + exact),
    )


def check_case(name, nreplicates=3000, seed=BASE_SEED):
    """Sample and score one registered case, retaining its seed and runtime."""
    start = time.perf_counter()
    result = score_case(name, sample_case(name, nreplicates, seed))
    result.update(seed=seed, seconds=time.perf_counter() - start)
    return result


def main():
    """Write standalone confirmation evidence for the registered cases."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nreplicates", type=int, default=20000)
    parser.add_argument("--seed", type=int, default=BASE_SEED)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("results-threshold-analytic.json"),
    )
    args = parser.parse_args()
    if args.nreplicates < 2 or args.seed < 0:
        parser.error("nreplicates must be >=2 and seed nonnegative")
    results = []
    for name, stream in zip(CASES, np.random.SeedSequence(args.seed).spawn(len(CASES))):
        result = check_case(name, args.nreplicates, int(stream.generate_state(1)[0]))
        results.append(result)
        print(
            f"{name}: passed={result['passed']} ({result['seconds']:.1f}s)", flush=True
        )
    root = Path(__file__).resolve().parents[2]
    paths = [Path(__file__), *[root / p for p in SOURCE_PATHS]]
    record = dict(
        study="Independent public threshold simulation",
        base_seed=args.seed,
        family_error_probability_bound=FAMILY_ERROR,
        versions=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
            toytree=toytree.__version__,
        ),
        source_sha256={
            str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths
        },
        results=results,
        passed=all(r["passed"] for r in results),
    )
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    if not record["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()

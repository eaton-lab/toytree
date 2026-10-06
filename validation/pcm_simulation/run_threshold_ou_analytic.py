"""Full public OU threshold simulation against independent Gaussian targets.

Exact Normal/chi-square/binomial sampling bounds have family-wise error budget
1e-6 across 10000 predeclared comparisons. No fitter or production covariance,
transition or category-assignment helper constructs the reference law.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.stats import binom, chi2, norm

import toytree
from validation.pcm_inference.threshold_ou_study import clean, provenance, write_json

TAIL = 1e-6 / (2 * 10000)


def gaussian_law(tree, alpha, optima, codes, root, sigma2):
    """Propagate independent innovations into an all-node reference mean/covariance."""
    mean = np.zeros(tree.nnodes)
    cov = np.zeros((tree.nnodes, tree.nnodes))
    mean[-1] = root
    visited = [tree.nnodes - 1]
    for node in tree.traverse("preorder"):
        if node.up is None:
            continue
        i, p, t = node.idx, node.up.idx, node.dist
        attenuation = np.exp(-alpha * t)
        mean[i] = attenuation * mean[p] + (1 - attenuation) * optima[codes[i]]
        cov[i, visited] = attenuation * cov[p, visited]
        cov[visited, i] = cov[i, visited]
        innovation = t if alpha == 0 else -np.expm1(-2 * alpha * t) / (2 * alpha)
        cov[i, i] = attenuation**2 * cov[p, p] + sigma2 * innovation
        visited.append(i)
    return mean, cov


def pair_probability(mean, cov, lower, upper):
    """Integrate a conditional Normal, including deterministic coordinates."""
    if cov[0, 0] == 0:
        if not lower[0] <= mean[0] < upper[0]:
            return 0.0
        if cov[1, 1] == 0:
            return float(lower[1] <= mean[1] < upper[1])
        return norm.cdf((upper[1] - mean[1]) / np.sqrt(cov[1, 1])) - norm.cdf(
            (lower[1] - mean[1]) / np.sqrt(cov[1, 1])
        )
    sd = np.sqrt(cov[0, 0])
    beta = cov[0, 1] / sd
    residual = np.sqrt(max(0.0, cov[1, 1] - beta**2))
    lo = max(-12, (lower[0] - mean[0]) / sd)
    hi = min(12, (upper[0] - mean[0]) / sd)
    if hi <= lo:
        return 0.0

    def integrand(z):
        mu = mean[1] + beta * z
        prob = (
            float(lower[1] <= mu < upper[1])
            if residual == 0
            else norm.cdf((upper[1] - mu) / residual)
            - norm.cdf((lower[1] - mu) / residual)
        )
        return norm.pdf(z) * prob

    return float(quad(integrand, lo, hi, epsabs=1e-12, epsrel=1e-10)[0])


def run_case(task):
    """Exercise public return, in-place, tip-only and random-stream paths."""
    case, nsims = task
    tree = toytree.tree(
        [
            "((a:.2,b:.5):.3,(c:.7,d:.4):.2);",
            "(((a:.1,b:.2):.3,c:.6):.2,d:1.1);",
            "(a:.1,b:.4,c:.8,d:1.2);",
            "((a:0,b:.5):0,(c:.7,d:.4):.2);",
        ][case % 4]
    )
    alpha = [0.0, 1e-10, 0.8, 20.0][case % 4]
    sigma2 = 0.0 if case == 7 else 1.3
    units = 10.0 if case == 6 else 1.0
    for node in tree[:-1]:
        node._dist *= units
    tree._update()
    alpha /= units
    sigma2 /= units
    codes = np.arange(tree.nnodes) % 2 if case >= 4 else np.zeros(tree.nnodes, int)
    optima = [-0.4, 1.2]
    regime = pd.Series(codes) if case >= 4 else None
    optimum = dict(enumerate(optima)) if regime is not None else optima[0]
    cuts = np.array([-0.2, 0.8])
    mean, cov = gaussian_law(tree, alpha, optima, codes, 0.25, sigma2)
    latent = np.empty((nsims, tree.nnodes))
    states = np.empty((nsims, tree.nnodes), int)
    children = np.random.SeedSequence([20261002, case, 886]).spawn(nsims)
    settings = dict(
        thresholds=cuts,
        model="OU",
        alpha=alpha,
        optimum=optimum,
        regime=regime,
        root_state=0.25,
        sigma2=sigma2,
        name="trait",
    )
    for rep, seed in enumerate(children):
        seed_arg = (
            seed
            if rep % 3 == 0
            else np.random.default_rng(seed)
            if rep % 3 == 1
            else int(seed.generate_state(1)[0])
        )
        result = tree.pcm.simulate_discrete_threshold_trait(
            **settings, seed=seed_arg, inplace=(rep % 7 == 0)
        )
        latent[rep] = result.trait_liability
        states[rep] = result.trait
        if rep % 7 == 0:
            np.testing.assert_array_equal(tree.get_node_data("trait"), result.trait)
            assert tree.feature_metadata["trait"]["state_labels"] == (0, 1, 2)
        if rep < 3:
            full = tree.pcm.simulate_discrete_threshold_trait(**settings, seed=rep)
            tips = tree.pcm.simulate_discrete_threshold_trait(
                **settings, seed=rep, tips_only=True
            )
            pd.testing.assert_frame_equal(full.iloc[: tree.ntips], tips)
    checks = []
    bounds = np.r_[-np.inf, cuts, np.inf]
    projections = [np.eye(tree.nnodes)[i] for i in range(tree.nnodes)]
    projections += [
        np.eye(tree.nnodes)[i] + np.eye(tree.nnodes)[j]
        for i, j in [(0, 1), (0, 2), (0, tree.nnodes - 2)]
    ]
    for index, vector in enumerate(projections):
        draws, mu, variance = latent @ vector, mean @ vector, vector @ cov @ vector
        if variance == 0:
            passed = np.allclose(draws, mu, rtol=0, atol=1e-12)
            checks.append(dict(kind="deterministic", index=index, passed=passed))
        else:
            z = abs(draws.mean() - mu) / np.sqrt(variance / nsims)
            ratio = (nsims - 1) * draws.var(ddof=1) / variance
            checks.extend(
                [
                    dict(
                        kind="mean",
                        index=index,
                        statistic=z,
                        passed=z <= norm.isf(TAIL),
                    ),
                    dict(
                        kind="variance",
                        index=index,
                        statistic=ratio,
                        passed=chi2.ppf(TAIL, nsims - 1)
                        <= ratio
                        <= chi2.isf(TAIL, nsims - 1),
                    ),
                ]
            )
    for i, j in [(0, 1), (0, 2), (0, tree.nnodes - 2)]:
        for a in range(3):
            for b in range(3):
                prob = pair_probability(
                    mean[[i, j]],
                    cov[np.ix_([i, j], [i, j])],
                    [bounds[a], bounds[b]],
                    [bounds[a + 1], bounds[b + 1]],
                )
                count = int(np.sum((states[:, i] == a) & (states[:, j] == b)))
                checks.append(
                    dict(
                        kind="paired_category",
                        pair=[i, j],
                        states=[a, b],
                        count=count,
                        probability=prob,
                        passed=binom.ppf(TAIL, nsims, prob)
                        <= count
                        <= binom.isf(TAIL, nsims, prob),
                    )
                )
    for i in range(tree.nnodes):
        sd = np.sqrt(cov[i, i])
        probabilities = (
            np.diff(norm.cdf((bounds - mean[i]) / sd))
            if sd
            else np.eye(3)[np.digitize(mean[i], cuts)]
        )
        for state, probability in enumerate(probabilities):
            count = int(np.sum(states[:, i] == state))
            checks.append(
                dict(
                    kind="category",
                    node=i,
                    state=state,
                    count=count,
                    probability=probability,
                    passed=binom.ppf(TAIL, nsims, probability)
                    <= count
                    <= binom.isf(TAIL, nsims, probability),
                )
            )
    return clean(
        dict(
            case=case,
            nsims=nsims,
            alpha=alpha,
            sigma2=sigma2,
            newick=tree.write(),
            passed=all(c["passed"] for c in checks),
            checks=checks,
        )
    )


def main():
    """Run a fixed family of cases and retain every comparison in compact JSON."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nsims", type=int, default=20000)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(run_case, [(case, args.nsims) for case in range(8)]))
    report = dict(
        passed=all(r["passed"] for r in results),
        family_error_budget=1e-6,
        comparisons=sum(len(r["checks"]) for r in results),
        source=provenance(),
        cases=results,
    )
    write_json(args.output, report)
    print(f"passed={report['passed']}, comparisons={report['comparisons']}")
    if not report["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
